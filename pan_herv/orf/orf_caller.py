"""Family-agnostic DNA translation, 6-frame ORF calling, and reference-allele comparison.

Pure Python 3.9+ standard library implementation with optional external ``mafft``
wrapper for cluster-scale multiple sequence alignment.

Key scientific invariants carried forward from the HML-2 pangenome pipeline:
  * Each haplotype allele is compared against its locus's own GRCh38/CHM13 reference
    sequence rather than a single hardcoded family consensus.
  * Bidirectional evaluation detects both population loss-of-ORF
    (``Ref_Intact_Hap_Disrupted``) and reference-masked intact ORFs
    (``Ref_Disrupted_Hap_Restored`` via stop reversion or frameshift-restoring indels),
    as well as ``Novel_ORF_NonRef_Or_Expanded`` when the reference allele is a solo-LTR
    or empty pre-integration site.
  * ``COVERAGE_FLOOR_FOR_IDENTITY = 0.3``: nucleotide and amino-acid identities are
    reported as ``"NA"`` whenever homologous reference coverage falls below 30%.
  * ``Intact_FS_End`` recognizes C-terminal tail frameshifts occurring at or after
    95% of the reference protein length (with no earlier stop) as translation-competent.
"""
from __future__ import annotations

import argparse
import bisect
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from pan_herv.schema import (
    ORF_NOT_EVALUABLE,
    ORF_NOVEL_IN_NONREF_INSERTION,
    ORF_REF_DISRUPTED_HAP_DISRUPTED,
    ORF_REF_DISRUPTED_HAP_RESTORED,
    ORF_REF_INTACT_HAP_DISRUPTED,
    ORF_REF_INTACT_HAP_INTACT,
    atomic_write_tsv,
)

# --- Constants (carried forward from HML-2 orf_analysis.py) ---
COVERAGE_FLOOR_FOR_IDENTITY: float = 0.3
DEFAULT_MIN_AA_LEN: int = 100
DEFAULT_END_FRAMESHIFT_FRACTION: float = 0.95
DEFAULT_TRUNCATION_RATIO: float = 0.80

ORF_STATUS_INTACT = "Intact"
ORF_STATUS_INTACT_FS_END = "Intact_FS_End"
ORF_STATUS_TRUNCATED = "Truncated"
ORF_STATUS_DISRUPTED_STOP = "Disrupted_Stop"
ORF_STATUS_DISRUPTED_FRAMESHIFT = "Disrupted_Frameshift"
ORF_STATUS_ABSENT = "Absent"
ORF_STATUS_NOT_EVALUABLE = "Not_Evaluable"

VALID_ORF_STATUSES = frozenset({
    ORF_STATUS_INTACT,
    ORF_STATUS_INTACT_FS_END,
    ORF_STATUS_TRUNCATED,
    ORF_STATUS_DISRUPTED_STOP,
    ORF_STATUS_DISRUPTED_FRAMESHIFT,
    ORF_STATUS_ABSENT,
    ORF_STATUS_NOT_EVALUABLE,
})

# Translationally competent reading-frame verdicts.
TRANSLATION_COMPETENT_STATUSES = frozenset({
    ORF_STATUS_INTACT,
    ORF_STATUS_INTACT_FS_END,
})

STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})

CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_IUPAC_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn-",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn-",
)

_N_RUN_RE = re.compile(r"N+")


# --- Sequence I/O and basic DNA utilities ---

def clean_dna(seq: str, *, strip_gaps: bool = False) -> str:
    """Uppercase DNA sequence, converting RNA U->T and removing whitespace."""
    cleaned = re.sub(r"\s+", "", (seq or "").upper()).replace("U", "T")
    if strip_gaps:
        cleaned = cleaned.replace("-", "")
    return cleaned


def reverse_complement(seq: str) -> str:
    """Return the IUPAC-aware reverse complement of a DNA sequence."""
    return clean_dna(seq).translate(_IUPAC_COMPLEMENT)[::-1]


def max_n_run(seq: str) -> int:
    """Return the length of the longest contiguous run of N characters (0 if none)."""
    upper = (seq or "").upper()
    return max((len(match.group(0)) for match in _N_RUN_RE.finditer(upper)), default=0)


def translate_dna(
    seq: str,
    *,
    frame: int = 0,
    to_stop: bool = False,
    strip_gaps: bool = False,
) -> str:
    """Translate a DNA sequence using the standard genetic code (NCBI table 1).

    Incomplete trailing bases (<3 nt) are ignored. Codons containing ambiguous bases
    (such as N) translate to ``'X'``.
    """
    if frame not in (0, 1, 2):
        raise ValueError(f"frame must be 0, 1, or 2; got {frame}")
    dna = clean_dna(seq, strip_gaps=strip_gaps)
    if frame >= len(dna):
        return ""
    out: List[str] = []
    limit = len(dna) - ((len(dna) - frame) % 3)
    for pos in range(frame, limit, 3):
        codon = dna[pos : pos + 3]
        aa = CODON_TABLE.get(codon, "X")
        if to_stop and aa == "*":
            break
        out.append(aa)
    return "".join(out)


def read_fasta(path: Path | str) -> List[Tuple[str, str]]:
    """Read a FASTA file into ``[(header, sequence), ...]``."""
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    chunks: List[str] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            records.append((header, "".join(chunks)))
    return records


def write_fasta(
    path: Path | str,
    records: Iterable[Tuple[str, str]],
    line_width: int = 80,
) -> int:
    """Write ``(header, sequence)`` pairs to a FASTA file."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with out_path.open("w", encoding="utf-8") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            seq_str = str(seq)
            if line_width > 0:
                for idx in range(0, len(seq_str), line_width):
                    handle.write(seq_str[idx : idx + line_width] + "\n")
            else:
                handle.write(seq_str + "\n")
            count += 1
    return count


# --- 6-frame / 3-frame ORF calling ---

@dataclass(frozen=True)
class CalledORF:
    """An uninterrupted open reading frame detected on a DNA sequence."""
    orf_id: str
    strand: str               # "+" or "-"
    frame: int                # 0, 1, or 2 on the reading strand
    start_nt: int             # 0-based start on forward genomic sequence
    end_nt: int               # 0-based half-open end on forward genomic sequence (includes terminal stop if present)
    strand_start_nt: int      # 0-based start on reading strand
    strand_end_nt: int        # 0-based half-open end on reading strand
    aa_len: int               # coding amino acid length (excluding terminal '*')
    has_start_codon: bool
    has_stop_codon: bool
    mode: str                 # "met_to_stop" or "stop_to_stop"
    dna_seq: str              # coding DNA in reading orientation (includes terminal stop if present)
    protein_seq: str          # translated amino acid sequence (excluding terminal '*')


def find_orfs(
    seq: str,
    *,
    mode: str = "met_to_stop",
    min_aa_len: int = DEFAULT_MIN_AA_LEN,
    strands: Sequence[str] = ("+", "-"),
    allow_partial_end: bool = True,
    seq_id: str = "seq",
) -> List[CalledORF]:
    """Call uninterrupted ORFs across 6 frames (or strand-locked 3 frames).

    Parameters
    ----------
    seq:
        Input nucleotide sequence (gaps are stripped before calling).
    mode:
        ``"met_to_stop"`` requires an ``ATG`` initiation codon and reports the
        longest ATG-initiated ORF per stop-delimited segment.
        ``"stop_to_stop"`` reports uninterrupted coding segments between stop
        codons (useful for internal domains or frameshift-accessed reading frames
        such as retroviral ``pro``/``pol``).
    min_aa_len:
        Minimum amino acid length (excluding terminal stop). Defaults to 100 aa;
        pass a lower floor (e.g. 50-70 aa) for curated short ORFs such as HML-2
        ``np9`` (74 aa), ``rec`` (105 aa), or ``ERVH48-1`` Suppressyn (160 aa).
    strands:
        Strands to scan: ``("+", "-")`` for 6-frame, or ``("+",)`` / ``("-",)``
        for strand-locked 3-frame calling.
    allow_partial_end:
        If True, retain ORFs that reach the end of the sequence without hitting
        a stop codon (``has_stop_codon=False``).
    """
    if mode not in {"met_to_stop", "stop_to_stop"}:
        raise ValueError(f"Unsupported ORF calling mode: {mode}")
    if min_aa_len < 1:
        raise ValueError(f"min_aa_len must be >= 1; got {min_aa_len}")
    valid_strands = []
    for st in strands:
        if st not in {"+", "-"}:
            raise ValueError(f"Invalid strand in strands: {st}")
        if st not in valid_strands:
            valid_strands.append(st)

    fwd_dna = clean_dna(seq, strip_gaps=True)
    seq_len = len(fwd_dna)
    if seq_len < min_aa_len * 3:
        return []

    raw_hits: List[Tuple[str, int, int, int, int, int, bool, bool, str, str]] = []
    for strand in valid_strands:
        work_dna = fwd_dna if strand == "+" else reverse_complement(fwd_dna)
        for frame in (0, 1, 2):
            prot = translate_dna(work_dna, frame=frame)
            n_codons = len(prot)
            if n_codons < min_aa_len:
                continue

            # Split into stop-delimited segments.
            seg_start = 0
            idx = 0
            while idx <= n_codons:
                is_stop = idx < n_codons and prot[idx] == "*"
                is_end = idx == n_codons
                if not is_stop and not is_end:
                    idx += 1
                    continue

                seg_end = idx  # exclusive codon index before stop/end
                if is_end and not allow_partial_end:
                    seg_start = idx + 1
                    idx += 1
                    continue

                if mode == "met_to_stop":
                    m_rel = prot.find("M", seg_start, seg_end)
                    if m_rel != -1:
                        orf_codon_start = m_rel
                        aa_len = seg_end - orf_codon_start
                        if aa_len >= min_aa_len:
                            s_nt = frame + orf_codon_start * 3
                            e_nt = frame + (seg_end + (1 if is_stop else 0)) * 3
                            if strand == "+":
                                f_start, f_end = s_nt, e_nt
                            else:
                                f_start, f_end = seq_len - e_nt, seq_len - s_nt
                            raw_hits.append((
                                strand,
                                frame,
                                f_start,
                                f_end,
                                s_nt,
                                e_nt,
                                True,
                                is_stop,
                                work_dna[s_nt:e_nt],
                                prot[orf_codon_start:seg_end],
                            ))
                else:  # stop_to_stop
                    aa_len = seg_end - seg_start
                    if aa_len >= min_aa_len:
                        s_nt = frame + seg_start * 3
                        e_nt = frame + (seg_end + (1 if is_stop else 0)) * 3
                        if strand == "+":
                            f_start, f_end = s_nt, e_nt
                        else:
                            f_start, f_end = seq_len - e_nt, seq_len - s_nt
                        has_start = prot[seg_start] == "M" if aa_len > 0 else False
                        raw_hits.append((
                            strand,
                            frame,
                            f_start,
                            f_end,
                            s_nt,
                            e_nt,
                            has_start,
                            is_stop,
                            work_dna[s_nt:e_nt],
                            prot[seg_start:seg_end],
                        ))

                seg_start = idx + 1
                idx += 1

    # Deterministic sort: longest AA first, then forward coordinate, then strand/frame.
    raw_hits.sort(key=lambda item: (-len(item[9]), item[2], item[3], item[0], item[1]))
    called: List[CalledORF] = []
    for ordinal, item in enumerate(raw_hits, start=1):
        (
            strand,
            frame,
            f_start,
            f_end,
            s_nt,
            e_nt,
            has_start,
            has_stop,
            dna_slice,
            prot_slice,
        ) = item
        called.append(
            CalledORF(
                orf_id=f"{seq_id}_orf_{ordinal}",
                strand=strand,
                frame=frame,
                start_nt=f_start,
                end_nt=f_end,
                strand_start_nt=s_nt,
                strand_end_nt=e_nt,
                aa_len=len(prot_slice),
                has_start_codon=has_start,
                has_stop_codon=has_stop,
                mode=mode,
                dna_seq=dna_slice,
                protein_seq=prot_slice,
            )
        )
    return called


# --- Pure-Python pairwise alignment (exact/anchored affine-gap DP) + optional MAFFT ---

def _gotoh_global_align(
    seq_a: str,
    seq_b: str,
    *,
    match: int = 2,
    mismatch: int = -2,
    gap_open: int = -5,
    gap_extend: int = -1,
    free_lead_b: bool = False,
    free_trail_b: bool = False,
) -> Tuple[str, str]:
    """Exact Gotoh affine-gap alignment (gap length L costs gap_open + L*gap_extend).

    When ``free_lead_b`` / ``free_trail_b`` are True, leading/trailing overhangs in
    ``seq_b`` (gaps in ``seq_a``) incur zero penalty (semi-global query-in-subject).
    """
    n = len(seq_a)
    m = len(seq_b)
    if n == 0:
        return "-" * m, seq_b
    if m == 0:
        return seq_a, "-" * n
    if seq_a == seq_b and not free_lead_b and not free_trail_b:
        return seq_a, seq_b

    neg_inf = -10**9
    # States: 0 = M (diagonal), 1 = Ix (gap in B / consume A), 2 = Iy (gap in A / consume B)
    M = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    Ix = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    Iy = [[neg_inf] * (m + 1) for _ in range(n + 1)]

    bt_M = [bytearray(m + 1) for _ in range(n + 1)]
    bt_Ix = [bytearray(m + 1) for _ in range(n + 1)]
    bt_Iy = [bytearray(m + 1) for _ in range(n + 1)]

    M[0][0] = 0
    for i in range(1, n + 1):
        Ix[i][0] = gap_open + i * gap_extend
        bt_Ix[i][0] = 1 if i > 1 else 0
    for j in range(1, m + 1):
        Iy[0][j] = 0 if free_lead_b else (gap_open + j * gap_extend)
        bt_Iy[0][j] = 2 if j > 1 else 0

    for i in range(1, n + 1):
        ca = seq_a[i - 1]
        M_i = M[i]
        M_prev = M[i - 1]
        Ix_i = Ix[i]
        Ix_prev = Ix[i - 1]
        Iy_i = Iy[i]
        Iy_prev = Iy[i - 1]
        btM_i = bt_M[i]
        btIx_i = bt_Ix[i]
        btIy_i = bt_Iy[i]

        for j in range(1, m + 1):
            # Ix[i][j]: gap in seq_b (advance i)
            open_x = M_prev[j] + gap_open + gap_extend
            ext_x = Ix_prev[j] + gap_extend
            from_y_x = Iy_prev[j] + gap_open + gap_extend
            if ext_x >= open_x and ext_x >= from_y_x:
                Ix_i[j] = ext_x
                btIx_i[j] = 1
            elif open_x >= from_y_x:
                Ix_i[j] = open_x
                btIx_i[j] = 0
            else:
                Ix_i[j] = from_y_x
                btIx_i[j] = 2

            # Iy[i][j]: gap in seq_a (advance j)
            open_y = M_i[j - 1] + gap_open + gap_extend
            ext_y = Iy_i[j - 1] + gap_extend
            from_x_y = Ix_i[j - 1] + gap_open + gap_extend
            if ext_y >= open_y and ext_y >= from_x_y:
                Iy_i[j] = ext_y
                btIy_i[j] = 2
            elif open_y >= from_x_y:
                Iy_i[j] = open_y
                btIy_i[j] = 0
            else:
                Iy_i[j] = from_x_y
                btIy_i[j] = 1

            # M[i][j]: align seq_a[i-1] with seq_b[j-1]
            sub = match if ca == seq_b[j - 1] else mismatch
            pm = M_prev[j - 1]
            px = Ix_prev[j - 1]
            py = Iy_prev[j - 1]
            if pm >= px and pm >= py:
                M_i[j] = pm + sub
                btM_i[j] = 0
            elif px >= py:
                M_i[j] = px + sub
                btM_i[j] = 1
            else:
                M_i[j] = py + sub
                btM_i[j] = 2

    # Choose optimal terminal state (and column when trailing seq_b overhang is free)
    best_j = m
    state = 0
    best_val = M[n][m]
    if Ix[n][m] > best_val:
        state = 1
        best_val = Ix[n][m]
    if Iy[n][m] > best_val:
        state = 2
        best_val = Iy[n][m]
    if free_trail_b:
        for cand_j in range(m, -1, -1):
            for cand_st, val in ((0, M[n][cand_j]), (1, Ix[n][cand_j]), (2, Iy[n][cand_j])):
                if val > best_val:
                    best_val = val
                    best_j = cand_j
                    state = cand_st

    aln_a: List[str] = []
    aln_b: List[str] = []
    for k_trail in range(m, best_j, -1):
        aln_a.append("-")
        aln_b.append(seq_b[k_trail - 1])
    i, j = n, best_j
    while i > 0 or j > 0:
        if state == 0:
            prev_state = bt_M[i][j]
            aln_a.append(seq_a[i - 1])
            aln_b.append(seq_b[j - 1])
            i -= 1
            j -= 1
            state = prev_state
        elif state == 1:
            prev_state = bt_Ix[i][j]
            aln_a.append(seq_a[i - 1])
            aln_b.append("-")
            i -= 1
            state = prev_state
        else:
            prev_state = bt_Iy[i][j]
            aln_a.append("-")
            aln_b.append(seq_b[j - 1])
            j -= 1
            state = prev_state

    aln_a.reverse()
    aln_b.reverse()
    return "".join(aln_a), "".join(aln_b)


def _banded_global_align(
    seq_a: str,
    seq_b: str,
    *,
    band_width: int = 128,
    match: int = 2,
    mismatch: int = -2,
    gap_open: int = -5,
    gap_extend: int = -1,
) -> Tuple[str, str]:
    """Banded Gotoh global alignment around the main diagonal for long diverged chunks."""
    n = len(seq_a)
    m = len(seq_b)
    if n == 0:
        return "-" * m, seq_b
    if m == 0:
        return seq_a, "-" * n
    if seq_a == seq_b:
        return seq_a, seq_b

    w = max(band_width, abs(n - m) + 32)
    if n * m <= 250_000 or w >= max(n, m):
        return _gotoh_global_align(
            seq_a, seq_b, match=match, mismatch=mismatch,
            gap_open=gap_open, gap_extend=gap_extend,
        )

    neg_inf = -10**9
    # Store sparse rows indexed by offset from j_min
    M_rows: List[Tuple[int, List[int]]] = []
    Ix_rows: List[Tuple[int, List[int]]] = []
    Iy_rows: List[Tuple[int, List[int]]] = []
    btM_rows: List[Tuple[int, bytearray]] = []
    btIx_rows: List[Tuple[int, bytearray]] = []
    btIy_rows: List[Tuple[int, bytearray]] = []

    def _get(rows: List[Tuple[int, List[int]]], row_idx: int, col: int) -> int:
        j0, arr = rows[row_idx]
        off = col - j0
        if 0 <= off < len(arr):
            return arr[off]
        return neg_inf

    # Row 0
    j_max0 = min(m, w)
    M0 = [neg_inf] * (j_max0 + 1)
    Ix0 = [neg_inf] * (j_max0 + 1)
    Iy0 = [neg_inf] * (j_max0 + 1)
    btM0 = bytearray(j_max0 + 1)
    btIx0 = bytearray(j_max0 + 1)
    btIy0 = bytearray(j_max0 + 1)
    M0[0] = 0
    for j in range(1, j_max0 + 1):
        Iy0[j] = gap_open + j * gap_extend
        btIy0[j] = 2 if j > 1 else 0
    M_rows.append((0, M0))
    Ix_rows.append((0, Ix0))
    Iy_rows.append((0, Iy0))
    btM_rows.append((0, btM0))
    btIx_rows.append((0, btIx0))
    btIy_rows.append((0, btIy0))

    slope = m / float(n)
    for i in range(1, n + 1):
        center = int(round(i * slope))
        j_min = max(0, center - w)
        j_max = min(m, center + w)
        width = j_max - j_min + 1
        Mi = [neg_inf] * width
        Ixi = [neg_inf] * width
        Iyi = [neg_inf] * width
        btMi = bytearray(width)
        btIxi = bytearray(width)
        btIyi = bytearray(width)
        ca = seq_a[i - 1]

        prev_j0, prev_M = M_rows[i - 1]
        _, prev_Ix = Ix_rows[i - 1]
        _, prev_Iy = Iy_rows[i - 1]
        prev_len = len(prev_M)

        for j in range(j_min, j_max + 1):
            off = j - j_min
            if j == 0:
                Ixi[off] = gap_open + i * gap_extend
                btIxi[off] = 1 if i > 1 else 0
                continue

            # Ix (from i-1, j)
            p_off = j - prev_j0
            if 0 <= p_off < prev_len:
                open_x = prev_M[p_off] + gap_open + gap_extend
                ext_x = prev_Ix[p_off] + gap_extend
                from_y_x = prev_Iy[p_off] + gap_open + gap_extend
                if ext_x >= open_x and ext_x >= from_y_x:
                    Ixi[off] = ext_x
                    btIxi[off] = 1
                elif open_x >= from_y_x:
                    Ixi[off] = open_x
                    btIxi[off] = 0
                else:
                    Ixi[off] = from_y_x
                    btIxi[off] = 2

            # Iy (from i, j-1)
            if off > 0:
                open_y = Mi[off - 1] + gap_open + gap_extend
                ext_y = Iyi[off - 1] + gap_extend
                from_x_y = Ixi[off - 1] + gap_open + gap_extend
                if ext_y >= open_y and ext_y >= from_x_y:
                    Iyi[off] = ext_y
                    btIyi[off] = 2
                elif open_y >= from_x_y:
                    Iyi[off] = open_y
                    btIyi[off] = 0
                else:
                    Iyi[off] = from_x_y
                    btIyi[off] = 1

            # M (from i-1, j-1)
            pd_off = (j - 1) - prev_j0
            if 0 <= pd_off < prev_len:
                sub = match if ca == seq_b[j - 1] else mismatch
                pm = prev_M[pd_off]
                px = prev_Ix[pd_off]
                py = prev_Iy[pd_off]
                if pm >= px and pm >= py:
                    Mi[off] = pm + sub
                    btMi[off] = 0
                elif px >= py:
                    Mi[off] = px + sub
                    btMi[off] = 1
                else:
                    Mi[off] = py + sub
                    btMi[off] = 2

        M_rows.append((j_min, Mi))
        Ix_rows.append((j_min, Ixi))
        Iy_rows.append((j_min, Iyi))
        btM_rows.append((j_min, btMi))
        btIx_rows.append((j_min, btIxi))
        btIy_rows.append((j_min, btIyi))

    end_m = _get(M_rows, n, m)
    end_x = _get(Ix_rows, n, m)
    end_y = _get(Iy_rows, n, m)
    state = 0
    best_val = end_m
    if end_x > best_val:
        state = 1
        best_val = end_x
    if end_y > best_val:
        state = 2

    aln_a: List[str] = []
    aln_b: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            j0, bt_arr = btM_rows[i]
            prev_state = bt_arr[j - j0]
            aln_a.append(seq_a[i - 1])
            aln_b.append(seq_b[j - 1])
            i -= 1
            j -= 1
            state = prev_state
        elif state == 1:
            j0, bt_arr = btIx_rows[i]
            prev_state = bt_arr[j - j0]
            aln_a.append(seq_a[i - 1])
            aln_b.append("-")
            i -= 1
            state = prev_state
        else:
            j0, bt_arr = btIy_rows[i]
            prev_state = bt_arr[j - j0]
            aln_a.append("-")
            aln_b.append(seq_b[j - 1])
            j -= 1
            state = prev_state

    aln_a.reverse()
    aln_b.reverse()
    return "".join(aln_a), "".join(aln_b)


def _find_collinear_anchors(
    seq_a: str,
    seq_b: str,
    k: int = 15,
    step: int = 5,
) -> List[Tuple[int, int, int]]:
    """Find non-overlapping exact collinear anchor blocks ``[(a_pos, b_pos, length), ...]``."""
    if len(seq_a) < k or len(seq_b) < k:
        return []

    # Index k-mers in seq_b (ignore high-copy repeats > 4 occurrences)
    b_index: Dict[str, List[int]] = {}
    for pos in range(0, len(seq_b) - k + 1):
        kmer = seq_b[pos : pos + k]
        if "N" in kmer:
            continue
        bucket = b_index.get(kmer)
        if bucket is None:
            b_index[kmer] = [pos]
        elif len(bucket) <= 4:
            bucket.append(pos)

    hits: List[Tuple[int, int]] = []
    for a_pos in range(0, len(seq_a) - k + 1, step):
        kmer = seq_a[a_pos : a_pos + k]
        bucket = b_index.get(kmer)
        if bucket and len(bucket) <= 2:
            for b_pos in bucket:
                hits.append((a_pos, b_pos))

    if not hits:
        return []

    # Longest strictly increasing subsequence on b_pos (with a_pos already non-decreasing)
    # Filter duplicates and build LIS by b_pos.
    hits.sort(key=lambda x: (x[0], -x[1]))
    tails: List[int] = []
    tail_indices: List[int] = []
    prev_idx = [-1] * len(hits)

    for idx, (_, b_pos) in enumerate(hits):
        pos = bisect.bisect_left(tails, b_pos)
        if pos == len(tails):
            tails.append(b_pos)
            tail_indices.append(idx)
        else:
            tails[pos] = b_pos
            tail_indices[pos] = idx
        if pos > 0:
            prev_idx[idx] = tail_indices[pos - 1]

    chain: List[Tuple[int, int]] = []
    cur = tail_indices[-1]
    while cur != -1:
        chain.append(hits[cur])
        cur = prev_idx[cur]
    chain.reverse()

    # Merge contiguous/overlapping diagonal anchors and ensure strict non-overlap.
    merged: List[Tuple[int, int, int]] = []
    for a_pos, b_pos in chain:
        if not merged:
            merged.append((a_pos, b_pos, k))
            continue
        pa, pb, plen = merged[-1]
        if a_pos - pa == b_pos - pb and a_pos <= pa + plen:
            new_len = max(plen, (a_pos + k) - pa)
            merged[-1] = (pa, pb, new_len)
        elif a_pos >= pa + plen and b_pos >= pb + plen:
            merged.append((a_pos, b_pos, k))

    # Greedily extend anchors outward where characters match identically.
    extended: List[Tuple[int, int, int]] = []
    for idx, (a_pos, b_pos, length) in enumerate(merged):
        prev_a_end = extended[-1][0] + extended[-1][2] if extended else 0
        prev_b_end = extended[-1][1] + extended[-1][2] if extended else 0
        while a_pos > prev_a_end and b_pos > prev_b_end and seq_a[a_pos - 1] == seq_b[b_pos - 1]:
            a_pos -= 1
            b_pos -= 1
            length += 1
        next_a_start = merged[idx + 1][0] if idx + 1 < len(merged) else len(seq_a)
        next_b_start = merged[idx + 1][1] if idx + 1 < len(merged) else len(seq_b)
        while (
            a_pos + length < next_a_start
            and b_pos + length < next_b_start
            and seq_a[a_pos + length] == seq_b[b_pos + length]
        ):
            length += 1
        extended.append((a_pos, b_pos, length))
    return extended


def align_pairwise(
    ref_seq: str,
    hap_seq: str,
    *,
    band_width: int = 128,
    match: int = 2,
    mismatch: int = -2,
    gap_open: int = -5,
    gap_extend: int = -1,
) -> Tuple[str, str]:
    """Fast pure-Python anchor-accelerated affine-gap global pairwise alignment.

    Returns ``(gapped_ref, gapped_hap)`` of equal length.
    """
    a = clean_dna(ref_seq, strip_gaps=True)
    b = clean_dna(hap_seq, strip_gaps=True)
    if a == b:
        return a, b
    if not a:
        return "-" * len(b), b
    if not b:
        return a, "-" * len(a)

    # Fast path for short sequences: exact optimal Gotoh DP.
    if len(a) * len(b) <= 250_000:
        return _gotoh_global_align(
            a, b, match=match, mismatch=mismatch,
            gap_open=gap_open, gap_extend=gap_extend,
        )

    # Anchor-accelerated exact/banded alignment for long sequences.
    anchors = _find_collinear_anchors(a, b, k=15, step=5)
    if not anchors:
        return _banded_global_align(
            a, b, band_width=band_width, match=match, mismatch=mismatch,
            gap_open=gap_open, gap_extend=gap_extend,
        )

    parts_a: List[str] = []
    parts_b: List[str] = []
    cur_a = 0
    cur_b = 0
    for a_pos, b_pos, length in anchors:
        if a_pos > cur_a or b_pos > cur_b:
            sub_a, sub_b = _banded_global_align(
                a[cur_a:a_pos], b[cur_b:b_pos], band_width=band_width,
                match=match, mismatch=mismatch, gap_open=gap_open, gap_extend=gap_extend,
            )
            parts_a.append(sub_a)
            parts_b.append(sub_b)
        parts_a.append(a[a_pos : a_pos + length])
        parts_b.append(b[b_pos : b_pos + length])
        cur_a = a_pos + length
        cur_b = b_pos + length

    if cur_a < len(a) or cur_b < len(b):
        sub_a, sub_b = _banded_global_align(
            a[cur_a:], b[cur_b:], band_width=band_width,
            match=match, mismatch=mismatch, gap_open=gap_open, gap_extend=gap_extend,
        )
        parts_a.append(sub_a)
        parts_b.append(sub_b)

    return "".join(parts_a), "".join(parts_b)


def extract_homologous_region(
    query_seq: str,
    subject_seq: str,
    *,
    k: int = 12,
    pad_bp: int = 120,
) -> Optional[Tuple[int, int, str, float]]:
    """Locate the best homologous sub-interval of ``query_seq`` inside ``subject_seq``.

    Checks both ``+`` and ``-`` orientations of ``subject_seq`` using k-mer diagonal
    seeding. Returns ``(start_on_strand, end_on_strand, strand, approx_seed_cov)``
    where ``start_on_strand..end_on_strand`` indexes ``subject_seq`` if ``strand=="+"``
    or ``reverse_complement(subject_seq)`` if ``strand=="-"``, or ``None`` if no
    homologous region is supported.
    """
    q = clean_dna(query_seq, strip_gaps=True)
    s_fwd = clean_dna(subject_seq, strip_gaps=True)
    if len(q) < k or len(s_fwd) < k:
        return None

    q_len = len(q)
    step = max(1, min(6, q_len // 100 or 1))
    q_kmers: Dict[str, List[int]] = {}
    n_sampled = 0
    for qp in range(0, q_len - k + 1, step):
        km = q[qp : qp + k]
        if "N" in km:
            continue
        n_sampled += 1
        bucket = q_kmers.get(km)
        if bucket is None:
            q_kmers[km] = [qp]
        elif len(bucket) <= 4:
            bucket.append(qp)
    if n_sampled == 0:
        return None

    best_result: Optional[Tuple[int, int, str, float]] = None
    best_support = 0

    for strand, subj in (("+", s_fwd), ("-", reverse_complement(s_fwd))):
        diag_bins: Dict[int, List[Tuple[int, int]]] = {}
        bin_size = 64
        for sp in range(0, len(subj) - k + 1):
            km = subj[sp : sp + k]
            q_positions = q_kmers.get(km)
            if not q_positions:
                continue
            for qp in q_positions:
                diag = sp - qp
                b_key = diag // bin_size
                for neighbor in (b_key - 1, b_key, b_key + 1):
                    diag_bins.setdefault(neighbor, []).append((qp, sp))

        if not diag_bins:
            continue

        top_bin_hits = max(diag_bins.values(), key=len)
        unique_q = len({qp for qp, _ in top_bin_hits})
        if unique_q > best_support:
            best_support = unique_q
            offsets = sorted(sp - qp for qp, sp in top_bin_hits)
            median_offset = offsets[len(offsets) // 2]
            proj_start = max(0, median_offset - pad_bp)
            proj_end = min(len(subj), median_offset + q_len + pad_bp)
            approx_cov = unique_q / float(n_sampled)
            best_result = (proj_start, proj_end, strand, approx_cov)

    if best_result is None or best_support < 2:
        return None
    return best_result


def align_semiglobal_slice(
    query_seq: str,
    subject_seq: str,
    *,
    pad_bp: int = 120,
) -> Tuple[str, str, str, float]:
    """Align ``query_seq`` semi-globally against its best homologous window in ``subject_seq``.

    Returns ``(gapped_query, gapped_subject_slice, strand, query_coverage)``.
    Terminal overhangs on ``subject_seq`` outside ``query_seq`` are trimmed so the
    returned gapped strings strictly span ``query_seq``.
    """
    q = clean_dna(query_seq, strip_gaps=True)
    s = clean_dna(subject_seq, strip_gaps=True)
    if not q or not s:
        return q, "-" * len(q), "+", 0.0

    # If lengths are comparable and same orientation matches directly, try direct check too.
    region = extract_homologous_region(q, s, pad_bp=pad_bp)
    if region is None:
        return q, "-" * len(q), "+", 0.0

    r_start, r_end, strand, _ = region
    subj_oriented = s if strand == "+" else reverse_complement(s)
    window = subj_oriented[r_start:r_end]

    # True semi-global query-in-subject alignment (free leading/trailing overhangs in window)
    if len(q) * len(window) <= 350_000:
        gapped_q, gapped_w = _gotoh_global_align(
            q, window, free_lead_b=True, free_trail_b=True,
        )
    else:
        anchors = _find_collinear_anchors(q, window, k=15, step=5)
        if not anchors:
            gapped_q, gapped_w = _banded_global_align(q, window)
        else:
            parts_q: List[str] = []
            parts_w: List[str] = []
            first_a, first_b, _ = anchors[0]
            if first_a > 0:
                lead_b = window[max(0, first_b - first_a - 160) : first_b]
                if len(q[:first_a]) * len(lead_b) <= 350_000:
                    sq, sw = _gotoh_global_align(q[:first_a], lead_b, free_lead_b=True, free_trail_b=False)
                else:
                    sq, sw = _banded_global_align(q[:first_a], lead_b)
                parts_q.append(sq)
                parts_w.append(sw)
            cur_a, cur_b = first_a, first_b
            for a_pos, b_pos, length in anchors:
                if a_pos > cur_a or b_pos > cur_b:
                    sq, sw = _banded_global_align(q[cur_a:a_pos], window[cur_b:b_pos])
                    parts_q.append(sq)
                    parts_w.append(sw)
                parts_q.append(q[a_pos : a_pos + length])
                parts_w.append(window[b_pos : b_pos + length])
                cur_a = a_pos + length
                cur_b = b_pos + length
            if cur_a < len(q):
                rem_q = q[cur_a:]
                trail_b = window[cur_b : min(len(window), cur_b + len(rem_q) + 160)]
                if len(rem_q) * len(trail_b) <= 350_000:
                    sq, sw = _gotoh_global_align(rem_q, trail_b, free_lead_b=False, free_trail_b=True)
                else:
                    sq, sw = _banded_global_align(rem_q, trail_b)
                parts_q.append(sq)
                parts_w.append(sw)
            gapped_q = "".join(parts_q)
            gapped_w = "".join(parts_w)

    # Trim columns outside the span of query_seq (free terminal subject overhangs).
    first_q = 0
    while first_q < len(gapped_q) and gapped_q[first_q] == "-":
        first_q += 1
    last_q = len(gapped_q) - 1
    while last_q >= first_q and gapped_q[last_q] == "-":
        last_q -= 1

    if first_q > last_q:
        return q, "-" * len(q), strand, 0.0

    trimmed_q = gapped_q[first_q : last_q + 1]
    trimmed_w = gapped_w[first_q : last_q + 1]
    cov = calculate_reference_coverage(trimmed_q, trimmed_w)
    return trimmed_q, trimmed_w, strand, cov


def align_with_mafft(
    sequences: Sequence[Tuple[str, str]],
    *,
    mafft_bin: str = "mafft",
    threads: int = 1,
    extra_args: Sequence[str] = ("--auto", "--quiet"),
) -> List[Tuple[str, str]]:
    """Optional subprocess wrapper invoking external ``mafft`` on cluster nodes.

    Fails cleanly with an informative ``FileNotFoundError`` if ``mafft`` is unavailable.
    """
    resolved = shutil.which(mafft_bin)
    if resolved is None:
        raise FileNotFoundError(
            f"External aligner '{mafft_bin}' was not found on PATH. "
            "Install MAFFT on the cluster or use pure-Python align_pairwise()."
        )
    if len(sequences) < 2:
        return list(sequences)

    with tempfile.TemporaryDirectory(prefix="pan_herv_mafft_") as tmp_dir:
        in_fa = Path(tmp_dir) / "input.fa"
        write_fasta(in_fa, sequences)
        cmd = [resolved, "--thread", str(threads), *extra_args, str(in_fa)]
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"MAFFT exited with status {proc.returncode}: {proc.stderr.strip()}"
            )
        out_fa = Path(tmp_dir) / "aligned.fa"
        out_fa.write_text(proc.stdout, encoding="utf-8")
        return read_fasta(out_fa)


# --- Identity, coverage, frameshift, and ORF integrity evaluation ---

def calculate_reference_coverage(gapped_ref: str, gapped_hap: str) -> float:
    """Fraction of non-gap, non-N reference positions covered by non-gap, non-N sample bases.

    Directly reproduces HML-2 ``calculate_reference_coverage`` semantics so insertions
    relative to reference never inflate coverage past 1.0.
    """
    ref_positions = 0
    covered = 0
    for rc, sc in zip(gapped_ref.upper(), gapped_hap.upper()):
        if rc != "-" and rc != "N":
            ref_positions += 1
            if sc != "-" and sc != "N":
                covered += 1
    return (covered / ref_positions) if ref_positions > 0 else 0.0


def calculate_aligned_nt_identity(gapped_ref: str, gapped_hap: str) -> float:
    """Nucleotide identity across aligned non-gap, non-N column pairs."""
    compared = 0
    matches = 0
    for rc, sc in zip(gapped_ref.upper(), gapped_hap.upper()):
        if rc in "ACGT" and sc in "ACGT":
            compared += 1
            if rc == sc:
                matches += 1
    return (matches / compared) if compared > 0 else 0.0


def calculate_protein_identity(prot_a: str, prot_b: str) -> float:
    """Global sequence identity between two amino acid strings (excluding stop '*')."""
    a = re.sub(r"[^A-Za-z]", "", (prot_a or "").upper())
    b = re.sub(r"[^A-Za-z]", "", (prot_b or "").upper())
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    aln_a, aln_b = align_pairwise(a, b, match=2, mismatch=-1, gap_open=-4, gap_extend=-1)
    aligned_cols = 0
    matches = 0
    for ca, cb in zip(aln_a, aln_b):
        if ca == "-" and cb == "-":
            continue
        aligned_cols += 1
        if ca == cb and ca != "X":
            matches += 1
    return (matches / aligned_cols) if aligned_cols > 0 else 0.0


def detect_frameshift_indels(gapped_ref: str, gapped_hap: str) -> Tuple[List[int], int]:
    """Identify frameshift-causing non-3n indel blocks in ``gapped_hap`` relative to ``gapped_ref``.

    Uses delayed-debt net-shift tracking (from HML-2 ``construct_frame_corrected_protein``):
    returns ``(fs_codon_indices_0based, raw_non3n_indel_count)`` where
    ``fs_codon_indices_0based`` lists 0-based reference codon indices where the
    cumulative reading-frame shift enters a non-zero mod-3 state.
    """
    aln_r = gapped_ref.upper()
    aln_h = gapped_hap.upper()
    n = min(len(aln_r), len(aln_h))

    ref_base_idx = 0
    net_shift = 0
    fs_active = False
    fs_codons: List[int] = []
    non3n_events = 0

    i = 0
    while i < n:
        rc = aln_r[i]
        hc = aln_h[i]
        if rc == "-" and hc == "-":
            i += 1
            continue
        if rc == "-":
            block_ref_pos = ref_base_idx
            ins_len = 0
            while i < n and aln_r[i] == "-":
                if aln_h[i] != "-":
                    ins_len += 1
                i += 1
            if ins_len == 0:
                continue
            if ins_len % 3 != 0:
                non3n_events += 1
            net_shift += ins_len
            if net_shift % 3 != 0:
                if not fs_active:
                    fs_codons.append(block_ref_pos // 3)
                    fs_active = True
            else:
                fs_active = False
        elif hc == "-":
            block_ref_pos = ref_base_idx
            del_len = 0
            while i < n and aln_h[i] == "-":
                if aln_r[i] != "-":
                    del_len += 1
                    ref_base_idx += 1
                i += 1
            if del_len == 0:
                continue
            if del_len % 3 != 0:
                non3n_events += 1
            net_shift -= del_len
            if net_shift % 3 != 0:
                if not fs_active:
                    fs_codons.append(block_ref_pos // 3)
                    fs_active = True
            else:
                fs_active = False
        else:
            ref_base_idx += 1
            i += 1

    return fs_codons, non3n_events


def count_nonsynonymous_changes(gapped_ref: str, gapped_hap: str) -> int:
    """Count codon-level amino acid differences across homologous in-frame aligned codons."""
    aln_r = gapped_ref.upper()
    aln_h = gapped_hap.upper()
    ref_codon: List[str] = []
    hap_codon: List[str] = []
    nonsyn = 0

    for rc, hc in zip(aln_r, aln_h):
        if rc == "-" and hc == "-":
            continue
        if rc == "-" or hc == "-":
            # Reset partial codon across an indel boundary.
            if rc != "-":
                ref_codon.clear()
                hap_codon.clear()
            continue
        ref_codon.append(rc)
        hap_codon.append(hc)
        if len(ref_codon) == 3:
            c_ref = "".join(ref_codon)
            c_hap = "".join(hap_codon)
            ref_codon.clear()
            hap_codon.clear()
            if c_ref != c_hap:
                aa_r = CODON_TABLE.get(c_ref, "X")
                aa_h = CODON_TABLE.get(c_hap, "X")
                if aa_r != "X" and aa_h != "X" and aa_r != aa_h:
                    nonsyn += 1
    return nonsyn


@dataclass
class IntrinsicORFAssessment:
    """Intrinsic reading-frame assessment of a single feature DNA sequence."""
    status: str               # Intact | Disrupted_Stop | Disrupted_Frameshift | Truncated | Absent | Not_Evaluable
    uninterrupted_aa_len: int
    full_span_aa_len: int
    protein_to_stop: str
    full_translation: str
    has_start_codon: bool
    has_terminal_stop: bool
    premature_stop_count: int
    first_stop_aa: Optional[int]


def assess_intrinsic_orf(
    dna_seq: str,
    *,
    require_start_codon: bool = True,
    min_aa_len: int = 1,
) -> IntrinsicORFAssessment:
    """Assess whether a feature DNA sequence itself encodes an intact reading frame."""
    dna = clean_dna(dna_seq, strip_gaps=True)
    if not dna or len(dna) < 3:
        return IntrinsicORFAssessment(
            status=ORF_STATUS_ABSENT,
            uninterrupted_aa_len=0,
            full_span_aa_len=0,
            protein_to_stop="",
            full_translation="",
            has_start_codon=False,
            has_terminal_stop=False,
            premature_stop_count=0,
            first_stop_aa=None,
        )

    valid_bases = sum(1 for c in dna if c in "ACGT")
    if valid_bases == 0 or (valid_bases / len(dna)) < 0.5:
        return IntrinsicORFAssessment(
            status=ORF_STATUS_NOT_EVALUABLE,
            uninterrupted_aa_len=0,
            full_span_aa_len=len(dna) // 3,
            protein_to_stop="",
            full_translation="",
            has_start_codon=False,
            has_terminal_stop=False,
            premature_stop_count=0,
            first_stop_aa=None,
        )

    full_prot = translate_dna(dna, frame=0)
    n_codons = len(full_prot)
    has_start = dna[:3] == "ATG"
    ends_with_stop = (len(dna) % 3 == 0) and bool(full_prot) and full_prot.endswith("*")
    full_span_aa = n_codons - 1 if ends_with_stop else n_codons

    first_stop = full_prot.find("*")
    if first_stop == -1:
        prot_to_stop = full_prot
        premature_stops = 0
        has_terminal_stop = False
        first_stop_out: Optional[int] = None
    elif ends_with_stop and first_stop == n_codons - 1:
        prot_to_stop = full_prot[:-1]
        premature_stops = 0
        has_terminal_stop = True
        first_stop_out = None
    else:
        prot_to_stop = full_prot[:first_stop]
        # Count stops strictly before the natural terminal codon slot
        stop_region = full_prot[:-1] if ends_with_stop else full_prot
        premature_stops = stop_region.count("*")
        has_terminal_stop = ends_with_stop
        first_stop_out = first_stop

    # Determine intrinsic status
    if premature_stops > 0:
        status = ORF_STATUS_DISRUPTED_STOP
    elif len(dna) % 3 != 0 and not has_terminal_stop:
        status = ORF_STATUS_DISRUPTED_FRAMESHIFT
    elif require_start_codon and not has_start:
        status = ORF_STATUS_TRUNCATED
    elif len(prot_to_stop) < min_aa_len:
        status = ORF_STATUS_TRUNCATED
    else:
        status = ORF_STATUS_INTACT

    return IntrinsicORFAssessment(
        status=status,
        uninterrupted_aa_len=len(prot_to_stop),
        full_span_aa_len=full_span_aa,
        protein_to_stop=prot_to_stop,
        full_translation=full_prot,
        has_start_codon=has_start,
        has_terminal_stop=has_terminal_stop,
        premature_stop_count=premature_stops,
        first_stop_aa=first_stop_out,
    )


@dataclass
class ORFEvaluation:
    """Complete evaluation of one feature/ORF in a haplotype compared to its locus reference."""
    feature_name: str
    annotation_source: str         # curated_gene_model | hmmer_domain | six_frame_orf
    orf_status: str                # Intact | Intact_FS_End | Truncated | Disrupted_Stop | Disrupted_Frameshift | Absent | Not_Evaluable
    ref_comparison: str            # Ref_Intact_Hap_Intact | Ref_Intact_Hap_Disrupted | Ref_Disrupted_Hap_Restored | ...
    orf_aa_len: int
    ref_aa_len: int
    aa_len_ratio: str              # formatted float or "NA"
    nt_identity_vs_ref: str        # formatted float or "NA" (guarded by COVERAGE_FLOOR_FOR_IDENTITY)
    aa_identity_vs_ref: str        # formatted float or "NA" (guarded by COVERAGE_FLOOR_FOR_IDENTITY)
    nonsyn_count: int
    premature_stop_count: int
    frameshift_count: int
    ref_coverage: float
    max_n_run_bp: int = 0
    hap_protein: str = ""
    ref_protein: str = ""
    ref_status: str = ""
    notes: str = ""

    def to_orf_fields(self) -> Dict[str, object]:
        """Return field dictionary matching the ORF subset of ``ORF_RECORD_COLUMNS``."""
        return {
            "feature_name": self.feature_name,
            "annotation_source": self.annotation_source,
            "orf_status": self.orf_status,
            "ref_comparison": self.ref_comparison,
            "orf_aa_len": self.orf_aa_len,
            "ref_aa_len": self.ref_aa_len,
            "aa_len_ratio": self.aa_len_ratio,
            "nt_identity_vs_ref": self.nt_identity_vs_ref,
            "aa_identity_vs_ref": self.aa_identity_vs_ref,
            "nonsyn_count": self.nonsyn_count,
            "premature_stop_count": self.premature_stop_count,
            "frameshift_count": self.frameshift_count,
        }


def _fmt_float(val: Optional[float]) -> str:
    if val is None or math.isnan(val) or math.isinf(val):
        return "NA"
    return f"{val:.4f}"


def evaluate_feature_orf(
    hap_dna: str,
    ref_dna: str,
    *,
    feature_name: str = "orf_1",
    annotation_source: str = "six_frame_orf",
    require_start_codon: bool = True,
    ref_state: str = "provirus",
    min_aa_len: int = DEFAULT_MIN_AA_LEN,
    end_fs_fraction: float = DEFAULT_END_FRAMESHIFT_FRACTION,
    truncation_ratio: float = DEFAULT_TRUNCATION_RATIO,
    expected_ref_aa_len: Optional[int] = None,
) -> ORFEvaluation:
    """Evaluate a haplotype feature sequence against the locus's own reference sequence.

    Explicitly handles:
      * ``Ref_Intact_Hap_Intact`` (including ``Intact_FS_End`` >= 95% of ref protein),
      * ``Ref_Intact_Hap_Disrupted`` (stop gain, frameshift, truncation, or loss),
      * ``Ref_Disrupted_Hap_Restored`` (stop reversion OR frameshift-restoring indel
        in the haplotype when the reference allele is disrupted),
      * ``Ref_Disrupted_Hap_Disrupted``,
      * ``Novel_ORF_NonRef_Or_Expanded`` (reference is solo-LTR / empty site / absent
        while haplotype carries an intact ORF),
      * ``COVERAGE_FLOOR_FOR_IDENTITY = 0.3`` guard emitting ``"NA"`` for identities
        when homologous reference coverage is < 30%.
    """
    hap_clean = clean_dna(hap_dna, strip_gaps=True)
    ref_clean = clean_dna(ref_dna, strip_gaps=True)
    hap_n_run = max_n_run(hap_clean)

    # Case 1: Reference is non-coding / solo-LTR / empty site / absent.
    ref_is_noncoding = (
        ref_state in {"solo_ltr", "empty_site", "absent"}
        or len(ref_clean) < 3
    )
    if ref_is_noncoding:
        if not hap_clean or len(hap_clean) < 3:
            return ORFEvaluation(
                feature_name=feature_name,
                annotation_source=annotation_source,
                orf_status=ORF_STATUS_ABSENT,
                ref_comparison=ORF_NOT_EVALUABLE,
                orf_aa_len=0,
                ref_aa_len=0,
                aa_len_ratio="NA",
                nt_identity_vs_ref="NA",
                aa_identity_vs_ref="NA",
                nonsyn_count=0,
                premature_stop_count=0,
                frameshift_count=0,
                ref_coverage=0.0,
                max_n_run_bp=hap_n_run,
                ref_status=ORF_STATUS_ABSENT,
                notes=f"ref_state={ref_state}",
            )
        hap_intr = assess_intrinsic_orf(
            hap_clean,
            require_start_codon=require_start_codon,
            min_aa_len=min_aa_len,
        )
        if hap_intr.status in TRANSLATION_COMPETENT_STATUSES:
            comp = ORF_NOVEL_IN_NONREF_INSERTION
        elif hap_intr.status == ORF_STATUS_NOT_EVALUABLE:
            comp = ORF_NOT_EVALUABLE
        else:
            comp = ORF_REF_DISRUPTED_HAP_DISRUPTED
        return ORFEvaluation(
            feature_name=feature_name,
            annotation_source=annotation_source,
            orf_status=hap_intr.status,
            ref_comparison=comp,
            orf_aa_len=hap_intr.uninterrupted_aa_len,
            ref_aa_len=0,
            aa_len_ratio="NA",
            nt_identity_vs_ref="NA",
            aa_identity_vs_ref="NA",
            nonsyn_count=0,
            premature_stop_count=hap_intr.premature_stop_count,
            frameshift_count=1 if hap_intr.status == ORF_STATUS_DISRUPTED_FRAMESHIFT else 0,
            ref_coverage=0.0,
            max_n_run_bp=hap_n_run,
            hap_protein=hap_intr.protein_to_stop,
            ref_protein="",
            ref_status=ORF_STATUS_ABSENT,
            notes=f"noncoding_ref_state={ref_state}",
        )

    # Assess reference allele intrinsically.
    ref_intr = assess_intrinsic_orf(
        ref_clean,
        require_start_codon=require_start_codon,
        min_aa_len=1,
    )
    if ref_intr.status == ORF_STATUS_NOT_EVALUABLE:
        return ORFEvaluation(
            feature_name=feature_name,
            annotation_source=annotation_source,
            orf_status=ORF_STATUS_NOT_EVALUABLE,
            ref_comparison=ORF_NOT_EVALUABLE,
            orf_aa_len=0,
            ref_aa_len=0,
            aa_len_ratio="NA",
            nt_identity_vs_ref="NA",
            aa_identity_vs_ref="NA",
            nonsyn_count=0,
            premature_stop_count=0,
            frameshift_count=0,
            ref_coverage=0.0,
            max_n_run_bp=hap_n_run,
            ref_status=ref_intr.status,
            notes="reference_sequence_not_evaluable",
        )

    ref_is_intact = ref_intr.status in TRANSLATION_COMPETENT_STATUSES
    if expected_ref_aa_len is not None and ref_intr.uninterrupted_aa_len < expected_ref_aa_len * truncation_ratio:
        ref_is_intact = False

    # Empty or invalid haplotype checks.
    if not hap_clean or len(hap_clean) < 3:
        return ORFEvaluation(
            feature_name=feature_name,
            annotation_source=annotation_source,
            orf_status=ORF_STATUS_ABSENT,
            ref_comparison=(
                ORF_REF_INTACT_HAP_DISRUPTED if ref_is_intact else ORF_REF_DISRUPTED_HAP_DISRUPTED
            ),
            orf_aa_len=0,
            ref_aa_len=ref_intr.uninterrupted_aa_len,
            aa_len_ratio=_fmt_float(0.0 if ref_intr.uninterrupted_aa_len > 0 else None),
            nt_identity_vs_ref="NA",
            aa_identity_vs_ref="NA",
            nonsyn_count=0,
            premature_stop_count=0,
            frameshift_count=0,
            ref_coverage=0.0,
            max_n_run_bp=hap_n_run,
            ref_protein=ref_intr.protein_to_stop,
            ref_status=ref_intr.status,
            notes="haplotype_feature_absent",
        )

    valid_hap_bases = sum(1 for c in hap_clean if c in "ACGT")
    if valid_hap_bases == 0 or (valid_hap_bases / len(hap_clean)) < 0.5:
        return ORFEvaluation(
            feature_name=feature_name,
            annotation_source=annotation_source,
            orf_status=ORF_STATUS_NOT_EVALUABLE,
            ref_comparison=ORF_NOT_EVALUABLE,
            orf_aa_len=0,
            ref_aa_len=ref_intr.uninterrupted_aa_len,
            aa_len_ratio="NA",
            nt_identity_vs_ref="NA",
            aa_identity_vs_ref="NA",
            nonsyn_count=0,
            premature_stop_count=0,
            frameshift_count=0,
            ref_coverage=0.0,
            max_n_run_bp=hap_n_run,
            ref_protein=ref_intr.protein_to_stop,
            ref_status=ref_intr.status,
            notes="haplotype_excessive_ambiguous_bases",
        )

    # Pairwise alignment of haplotype feature against locus reference feature.
    gapped_ref, gapped_hap = align_pairwise(ref_clean, hap_clean)
    ref_cov = calculate_reference_coverage(gapped_ref, gapped_hap)
    hap_intr = assess_intrinsic_orf(
        hap_clean,
        require_start_codon=require_start_codon,
        min_aa_len=1,
    )

    # Guard identities below COVERAGE_FLOOR_FOR_IDENTITY (0.30).
    if ref_cov < COVERAGE_FLOOR_FOR_IDENTITY:
        nt_id_str = "NA"
        aa_id_str = "NA"
    else:
        nt_id_val = calculate_aligned_nt_identity(gapped_ref, gapped_hap)
        nt_id_str = _fmt_float(nt_id_val)
        # Compare proteins over full span or intact protein
        ref_prot_for_id = ref_intr.protein_to_stop or ref_intr.full_translation
        hap_prot_for_id = hap_intr.protein_to_stop or hap_intr.full_translation
        aa_id_str = _fmt_float(calculate_protein_identity(ref_prot_for_id, hap_prot_for_id))

    fs_codons, non3n_indels = detect_frameshift_indels(gapped_ref, gapped_hap)
    nonsyn = count_nonsynonymous_changes(gapped_ref, gapped_hap)

    # --- Branch A: Reference allele is DISRUPTED ---
    if not ref_is_intact:
        # Critical biology: do NOT misclassify a frameshift-restoring indel as a
        # defect in the haplotype! Evaluate whether the haplotype itself forms a
        # full-length intact reading frame across the homologous locus span.
        target_span_aa = max(
            expected_ref_aa_len or 0,
            ref_intr.full_span_aa_len,
            min_aa_len if expected_ref_aa_len is None and ref_intr.full_span_aa_len >= min_aa_len else 1,
        )
        hap_covers_span = (
            hap_intr.uninterrupted_aa_len >= target_span_aa * truncation_ratio
            and (hap_intr.uninterrupted_aa_len >= min_aa_len or target_span_aa < min_aa_len)
        )
        if hap_intr.status == ORF_STATUS_INTACT and hap_covers_span:
            orf_status = ORF_STATUS_INTACT
            ref_comparison = ORF_REF_DISRUPTED_HAP_RESTORED
            fs_count_out = 0
            premature_stops_out = 0
            if non3n_indels > 0:
                # Recompute AA identity by projecting reference onto haplotype's intact frame
                note = f"restored_by_frameshift_indel(non3n_vs_ref={non3n_indels})"
                if ref_cov >= COVERAGE_FLOOR_FOR_IDENTITY:
                    aa_id_str = _fmt_float(
                        calculate_protein_identity(ref_intr.full_translation, hap_intr.protein_to_stop)
                    )
            else:
                note = "restored_by_stop_or_start_reversion"
                if ref_cov >= COVERAGE_FLOOR_FOR_IDENTITY:
                    aa_id_str = _fmt_float(
                        calculate_protein_identity(ref_intr.full_translation, hap_intr.protein_to_stop)
                    )
        else:
            # Haplotype is also disrupted (or truncated/absent)
            if ref_cov < 0.05:
                orf_status = ORF_STATUS_ABSENT
            elif hap_intr.status == ORF_STATUS_DISRUPTED_FRAMESHIFT or (
                non3n_indels > 0 and hap_intr.premature_stop_count > 0
            ):
                orf_status = ORF_STATUS_DISRUPTED_FRAMESHIFT
            elif hap_intr.status == ORF_STATUS_DISRUPTED_STOP:
                orf_status = ORF_STATUS_DISRUPTED_STOP
            elif ref_cov < COVERAGE_FLOOR_FOR_IDENTITY or not hap_covers_span:
                orf_status = ORF_STATUS_TRUNCATED
            else:
                orf_status = hap_intr.status
            ref_comparison = ORF_REF_DISRUPTED_HAP_DISRUPTED
            fs_count_out = non3n_indels if orf_status == ORF_STATUS_DISRUPTED_FRAMESHIFT else (
                1 if hap_intr.status == ORF_STATUS_DISRUPTED_FRAMESHIFT else 0
            )
            premature_stops_out = hap_intr.premature_stop_count
            note = f"both_disrupted(ref={ref_intr.status},hap={hap_intr.status})"

        ratio_val = (
            (hap_intr.uninterrupted_aa_len / ref_intr.uninterrupted_aa_len)
            if ref_intr.uninterrupted_aa_len > 0
            else None
        )
        return ORFEvaluation(
            feature_name=feature_name,
            annotation_source=annotation_source,
            orf_status=orf_status,
            ref_comparison=ref_comparison,
            orf_aa_len=hap_intr.uninterrupted_aa_len,
            ref_aa_len=ref_intr.uninterrupted_aa_len,
            aa_len_ratio=_fmt_float(ratio_val),
            nt_identity_vs_ref=nt_id_str,
            aa_identity_vs_ref=aa_id_str,
            nonsyn_count=nonsyn,
            premature_stop_count=premature_stops_out,
            frameshift_count=fs_count_out,
            ref_coverage=ref_cov,
            max_n_run_bp=hap_n_run,
            hap_protein=hap_intr.protein_to_stop,
            ref_protein=ref_intr.protein_to_stop,
            ref_status=ref_intr.status,
            notes=note,
        )

    # --- Branch B: Reference allele IS INTACT ---
    ref_aa = ref_intr.uninterrupted_aa_len
    hap_aa = hap_intr.uninterrupted_aa_len
    ratio = (hap_aa / ref_aa) if ref_aa > 0 else 0.0
    end_fs_cutoff = ref_aa * end_fs_fraction

    first_fs = fs_codons[0] if fs_codons else None
    has_uncompensated_tail_fs = (len(hap_clean) % 3 != 0) and not hap_intr.has_terminal_stop
    if first_fs is None and has_uncompensated_tail_fs:
        first_fs = max(0, hap_aa - 1)

    first_stop = hap_intr.first_stop_aa
    premature_stops_out = hap_intr.premature_stop_count
    fs_count_out = non3n_indels if non3n_indels > 0 else (1 if has_uncompensated_tail_fs else 0)
    note = ""

    if ref_cov < 0.05:
        orf_status = ORF_STATUS_ABSENT
        note = "near_zero_ref_coverage"
    elif ref_cov < COVERAGE_FLOOR_FOR_IDENTITY:
        orf_status = ORF_STATUS_TRUNCATED
        note = f"low_ref_coverage={ref_cov:.3f}"
    elif first_fs is not None:
        # Check if a premature stop occurred strictly BEFORE the frameshift.
        if first_stop is not None and first_stop < first_fs:
            orf_status = ORF_STATUS_DISRUPTED_STOP
            note = f"premature_stop_at_aa_{first_stop}_before_fs_{first_fs}"
        elif first_fs >= end_fs_cutoff and (first_stop is None or first_stop >= first_fs) and ratio >= truncation_ratio:
            # Frameshift occurs only in the extreme C-terminal tail (>= 95% of reference intact).
            orf_status = ORF_STATUS_INTACT_FS_END
            note = f"end_frameshift_at_aa_{first_fs}_of_{ref_aa}"
        else:
            orf_status = ORF_STATUS_DISRUPTED_FRAMESHIFT
            note = f"frameshift_at_aa_{first_fs}_of_{ref_aa}"
    elif premature_stops_out > 0:
        orf_status = ORF_STATUS_DISRUPTED_STOP
        note = f"premature_stop_at_aa_{first_stop}_of_{ref_aa}"
    elif require_start_codon and not hap_intr.has_start_codon:
        orf_status = ORF_STATUS_TRUNCATED
        note = "start_codon_lost"
    elif ratio < truncation_ratio:
        orf_status = ORF_STATUS_TRUNCATED
        note = f"truncated_ratio={ratio:.3f}"
    else:
        orf_status = ORF_STATUS_INTACT
        note = "intact"

    if orf_status in TRANSLATION_COMPETENT_STATUSES:
        ref_comparison = ORF_REF_INTACT_HAP_INTACT
    elif orf_status == ORF_STATUS_NOT_EVALUABLE:
        ref_comparison = ORF_NOT_EVALUABLE
    else:
        ref_comparison = ORF_REF_INTACT_HAP_DISRUPTED

    return ORFEvaluation(
        feature_name=feature_name,
        annotation_source=annotation_source,
        orf_status=orf_status,
        ref_comparison=ref_comparison,
        orf_aa_len=hap_aa,
        ref_aa_len=ref_aa,
        aa_len_ratio=_fmt_float(ratio),
        nt_identity_vs_ref=nt_id_str,
        aa_identity_vs_ref=aa_id_str,
        nonsyn_count=nonsyn,
        premature_stop_count=premature_stops_out,
        frameshift_count=fs_count_out,
        ref_coverage=ref_cov,
        max_n_run_bp=hap_n_run,
        hap_protein=hap_intr.protein_to_stop,
        ref_protein=ref_intr.protein_to_stop,
        ref_status=ref_intr.status,
        notes=note,
    )


def evaluate_locus_orfs(
    hap_locus_seq: str,
    ref_locus_seq: str,
    *,
    mode: str = "met_to_stop",
    min_aa_len: int = DEFAULT_MIN_AA_LEN,
    strands: Sequence[str] = ("+", "-"),
    ref_state: str = "provirus",
    end_fs_fraction: float = DEFAULT_END_FRAMESHIFT_FRACTION,
    truncation_ratio: float = DEFAULT_TRUNCATION_RATIO,
    seq_id: str = "hap",
) -> List[ORFEvaluation]:
    """Family-agnostic bidirectional ORF evaluation for an unannotated locus.

    1. Forward projection: finds intact ORFs in ``ref_locus_seq`` and projects each
       onto ``hap_locus_seq`` (detects ``Ref_Intact_Hap_Intact`` and
       ``Ref_Intact_Hap_Disrupted``).
    2. Reverse projection: finds intact ORFs in ``hap_locus_seq`` not already matched
       by a forward-projected reference ORF, and projects each back onto
       ``ref_locus_seq``:
         * If homologous reference sequence exists (coverage >= 0.30) and is disrupted
           by a stop or frameshift -> ``Ref_Disrupted_Hap_Restored``!
         * If homologous reference sequence is absent (coverage < 0.30, e.g., solo-LTR
           or empty pre-integration site in GRCh38) -> ``Novel_ORF_NonRef_Or_Expanded``!
    """
    hap_clean = clean_dna(hap_locus_seq, strip_gaps=True)
    ref_clean = clean_dna(ref_locus_seq, strip_gaps=True)
    require_start = mode == "met_to_stop"

    evaluations: List[ORFEvaluation] = []
    # Track matched haplotype spans as (eval_idx, ref_aa_len, strand, start_nt, end_nt)
    matched_hap_intervals: List[Tuple[int, int, str, int, int]] = []

    # Step 1: Forward projection (Ref intact ORFs -> Hap)
    ref_orfs = (
        []
        if ref_state in {"solo_ltr", "empty_site", "absent"} or len(ref_clean) < min_aa_len * 3
        else find_orfs(ref_clean, mode=mode, min_aa_len=min_aa_len, strands=strands, seq_id="ref")
    )

    for idx, ref_orf in enumerate(ref_orfs, start=1):
        feat_name = f"orf_{idx}"
        if not hap_clean:
            evaluations.append(
                evaluate_feature_orf(
                    "",
                    ref_orf.dna_seq,
                    feature_name=feat_name,
                    annotation_source="six_frame_orf",
                    require_start_codon=require_start,
                    min_aa_len=min_aa_len,
                    end_fs_fraction=end_fs_fraction,
                    truncation_ratio=truncation_ratio,
                )
            )
            continue

        gapped_ref, gapped_hap, hit_strand, cov = align_semiglobal_slice(ref_orf.dna_seq, hap_clean)
        hap_slice = gapped_hap.replace("-", "")
        ev = evaluate_feature_orf(
            hap_slice,
            ref_orf.dna_seq,
            feature_name=feat_name,
            annotation_source="six_frame_orf",
            require_start_codon=require_start,
            min_aa_len=min_aa_len,
            end_fs_fraction=end_fs_fraction,
            truncation_ratio=truncation_ratio,
        )
        eval_idx = len(evaluations)
        evaluations.append(ev)

        # Record matched haplotype coordinates to deduplicate or upgrade in Step 2.
        if cov >= COVERAGE_FLOOR_FOR_IDENTITY:
            region = extract_homologous_region(ref_orf.dna_seq, hap_clean, pad_bp=0)
            if region is not None:
                rs, re_, st, _ = region
                if st == "+":
                    matched_hap_intervals.append((eval_idx, ref_orf.aa_len, "+", rs, re_))
                else:
                    matched_hap_intervals.append(
                        (eval_idx, ref_orf.aa_len, "-", len(hap_clean) - re_, len(hap_clean) - rs)
                    )

    # Step 2: Reverse projection (Hap intact ORFs -> Ref)
    hap_orfs = (
        find_orfs(hap_clean, mode=mode, min_aa_len=min_aa_len, strands=strands, seq_id=seq_id)
        if len(hap_clean) >= min_aa_len * 3
        else []
    )
    next_idx = len(evaluations) + 1
    for hap_orf in hap_orfs:
        # Check overlap against forward-projected reference ORFs.
        # If the haplotype ORF is substantially longer than an overlapping reference ORF
        # (e.g. reference had a premature stop >= min_aa_len that the haplotype reverted),
        # upgrade that forward match by projecting the full haplotype ORF back onto ref.
        overlapping_matches: List[Tuple[int, int]] = []
        for m_eval_idx, m_ref_aa, m_strand, m_start, m_end in matched_hap_intervals:
            ov = min(hap_orf.end_nt, m_end) - max(hap_orf.start_nt, m_start)
            min_span = max(1, min(hap_orf.end_nt - hap_orf.start_nt, m_end - m_start))
            if ov > 0 and (ov / min_span) >= 0.5:
                overlapping_matches.append((m_eval_idx, m_ref_aa))

        replace_idx: Optional[int] = None
        if overlapping_matches:
            max_matched_ref_aa = max(aa for _, aa in overlapping_matches)
            if hap_orf.aa_len >= max_matched_ref_aa * 1.10 and hap_orf.aa_len - max_matched_ref_aa >= 10:
                replace_idx = overlapping_matches[0][0]
            else:
                continue

        feat_name = evaluations[replace_idx].feature_name if replace_idx is not None else f"orf_{next_idx}"
        if replace_idx is None:
            next_idx += 1

        if ref_state in {"solo_ltr", "empty_site", "absent"} or len(ref_clean) < 3:
            ev = evaluate_feature_orf(
                hap_orf.dna_seq,
                "",
                feature_name=feat_name,
                annotation_source="six_frame_orf",
                require_start_codon=require_start,
                ref_state=ref_state,
                min_aa_len=min_aa_len,
                end_fs_fraction=end_fs_fraction,
                truncation_ratio=truncation_ratio,
            )
            if replace_idx is not None:
                evaluations[replace_idx] = ev
            else:
                evaluations.append(ev)
            continue

        # Project full hap ORF onto ref_clean
        _, gapped_ref_slice, _, ref_cov_of_hap = align_semiglobal_slice(hap_orf.dna_seq, ref_clean)
        ref_slice = gapped_ref_slice.replace("-", "")
        if ref_cov_of_hap < COVERAGE_FLOOR_FOR_IDENTITY or len(ref_slice) < 3:
            # Homologous coding region does not exist in reference (e.g., solo-LTR -> provirus!)
            ev = evaluate_feature_orf(
                hap_orf.dna_seq,
                "",
                feature_name=feat_name,
                annotation_source="six_frame_orf",
                require_start_codon=require_start,
                ref_state="solo_ltr" if len(ref_clean) > 0 else "empty_site",
                min_aa_len=min_aa_len,
                end_fs_fraction=end_fs_fraction,
                truncation_ratio=truncation_ratio,
            )
        else:
            ev = evaluate_feature_orf(
                hap_orf.dna_seq,
                ref_slice,
                feature_name=feat_name,
                annotation_source="six_frame_orf",
                require_start_codon=require_start,
                ref_state=ref_state,
                min_aa_len=min_aa_len,
                end_fs_fraction=end_fs_fraction,
                truncation_ratio=truncation_ratio,
            )
        if replace_idx is not None:
            evaluations[replace_idx] = ev
        else:
            evaluations.append(ev)

    return evaluations


# --- CLI entrypoint ---

def _split_locus_and_id(rec_id: str, fallback_locus_id: str = "") -> Tuple[str, str]:
    """Parse ``locus_id|id_full`` FASTA headers emitted by ``assembly_extract.py``."""
    if "|" in rec_id:
        loc, ident = rec_id.split("|", 1)
        return loc.strip(), ident.strip()
    return fallback_locus_id.strip(), rec_id.strip()


def _infer_locus_id_from_path(path: Path | str) -> str:
    name = Path(path).name
    for suffix in (".orf.tsv", ".haplotypes.fa", ".haplotypes.fasta", ".tsv", ".fa", ".fasta"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(path).stem


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Family-agnostic 6-frame ORF caller and reference-allele comparator.",
    )
    parser.add_argument("--hap-fasta", required=True, help="Haplotype FASTA file.")
    parser.add_argument("--ref-fasta", help="Locus reference FASTA file (first record used as reference).")
    parser.add_argument("--output-tsv", required=True, help="Output TSV path.")
    parser.add_argument(
        "--output-faa",
        help="Optional translated ORF protein FASTA path (defaults to replacing .tsv with .faa when ORFs exist).",
    )
    parser.add_argument("--locus-id", default="", help="Optional locus_id tag when FASTA headers omit locus_id|id_full.")
    parser.add_argument("--mode", choices=["met_to_stop", "stop_to_stop"], default="met_to_stop")
    parser.add_argument("--min-aa-len", type=int, default=DEFAULT_MIN_AA_LEN)
    parser.add_argument("--strand", choices=["both", "+", "-"], default="both")
    parser.add_argument("--ref-state", default="provirus")
    parser.add_argument("--feature-mode", action="store_true",
                        help="Treat FASTA records as pre-sliced homologous feature sequences.")
    parser.add_argument(
        "--rescue-frameshift-orfs",
        action="store_true",
        help=(
            "When mode=met_to_stop, also extract stop-to-stop reading frames lacking an "
            "N-terminal ATG (e.g. -1 frameshifted retroviral pro/pol/PEG10-RF2 or spliced exons) "
            "for downstream HMMER domain confirmation."
        ),
    )
    return parser


def evaluate_frameshift_rescue_orfs(
    hap_locus_seq: str,
    ref_locus_seq: str,
    primary_evals: Sequence[ORFEvaluation],
    *,
    min_aa_len: int = DEFAULT_MIN_AA_LEN,
    min_upstream_extension_aa: int = 40,
    strands: Sequence[str] = ("+", "-"),
    ref_state: str = "provirus",
    end_fs_fraction: float = DEFAULT_END_FRAMESHIFT_FRACTION,
    truncation_ratio: float = DEFAULT_TRUNCATION_RATIO,
    seq_id: str = "hap",
) -> List[ORFEvaluation]:
    """Extract non-ATG stop-to-stop reading frames for -1 frameshifted/spliced retroviral genes.

    Captures stop-to-stop ORFs >= ``min_aa_len`` that either lack an internal Met or
    extend at least ``min_upstream_extension_aa`` upstream of their first Met (e.g.
    retroviral ``pro``/``pol``, ``PEG10`` RF2, or spliced ``env``/``rec`` exons).
    Downstream HMMER domain filtering retains only biologically confirmed domains.
    """
    hap_clean = clean_dna(hap_locus_seq, strip_gaps=True)
    ref_clean = clean_dna(ref_locus_seq, strip_gaps=True)
    if len(hap_clean) < min_aa_len * 3:
        return []

    existing_prots = {ev.hap_protein for ev in primary_evals if ev.hap_protein}
    s2s_orfs = find_orfs(
        hap_clean,
        mode="stop_to_stop",
        min_aa_len=min_aa_len,
        strands=strands,
        seq_id=seq_id,
    )
    rescued: List[ORFEvaluation] = []
    idx = 0
    for orf in s2s_orfs:
        prot = orf.protein_seq
        if not prot or prot in existing_prots:
            continue
        first_m = prot.find("M")
        # Keep only if no Met at all OR >= min_upstream_extension_aa codons precede first Met
        if first_m != -1 and first_m < min_upstream_extension_aa:
            continue
        idx += 1
        feat_name = f"fs_orf_{idx}"
        if ref_state in {"solo_ltr", "empty_site", "absent"} or len(ref_clean) < 3:
            ev = evaluate_feature_orf(
                orf.dna_seq,
                "",
                feature_name=feat_name,
                annotation_source="stop_to_stop_frameshift_rescue",
                require_start_codon=False,
                ref_state=ref_state,
                min_aa_len=min_aa_len,
                end_fs_fraction=end_fs_fraction,
                truncation_ratio=truncation_ratio,
            )
        else:
            _, gapped_ref_slice, _, ref_cov_of_hap = align_semiglobal_slice(orf.dna_seq, ref_clean)
            ref_slice = gapped_ref_slice.replace("-", "")
            if ref_cov_of_hap < COVERAGE_FLOOR_FOR_IDENTITY or len(ref_slice) < 3:
                ev = evaluate_feature_orf(
                    orf.dna_seq,
                    "",
                    feature_name=feat_name,
                    annotation_source="stop_to_stop_frameshift_rescue",
                    require_start_codon=False,
                    ref_state="solo_ltr" if len(ref_clean) > 0 else "empty_site",
                    min_aa_len=min_aa_len,
                    end_fs_fraction=end_fs_fraction,
                    truncation_ratio=truncation_ratio,
                )
            else:
                ev = evaluate_feature_orf(
                    orf.dna_seq,
                    ref_slice,
                    feature_name=feat_name,
                    annotation_source="stop_to_stop_frameshift_rescue",
                    require_start_codon=False,
                    ref_state=ref_state,
                    min_aa_len=min_aa_len,
                    end_fs_fraction=end_fs_fraction,
                    truncation_ratio=truncation_ratio,
                )
        rescued.append(ev)
    return rescued


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    strands = ("+", "-") if args.strand == "both" else (args.strand,)
    hap_records = read_fasta(args.hap_fasta)
    ref_seq = ""
    if args.ref_fasta:
        ref_records = read_fasta(args.ref_fasta)
        if not ref_records:
            raise ValueError(f"Reference FASTA contains no records: {args.ref_fasta}")
        ref_seq = ref_records[0][1]

    fallback_locus = args.locus_id or _infer_locus_id_from_path(args.output_tsv)
    rows: List[Dict[str, object]] = []
    protein_records: List[Tuple[str, str]] = []

    if args.ref_fasta:
        eval_cache: Dict[str, List[ORFEvaluation]] = {}
        for header, seq in hap_records:
            rec_id = header.split()[0]
            loc_id, id_full = _split_locus_and_id(rec_id, fallback_locus)
            seq_key = seq.upper()
            evals = eval_cache.get(seq_key)
            if evals is None:
                if args.feature_mode:
                    evals = [
                        evaluate_feature_orf(
                            seq,
                            ref_seq,
                            feature_name="feature_1",
                            require_start_codon=(args.mode == "met_to_stop"),
                            ref_state=args.ref_state,
                            min_aa_len=args.min_aa_len,
                        )
                    ]
                else:
                    evals = evaluate_locus_orfs(
                        seq,
                        ref_seq,
                        mode=args.mode,
                        min_aa_len=args.min_aa_len,
                        strands=strands,
                        ref_state=args.ref_state,
                        seq_id=rec_id,
                    )
                    if args.rescue_frameshift_orfs and args.mode == "met_to_stop":
                        evals = list(evals) + evaluate_frameshift_rescue_orfs(
                            seq,
                            ref_seq,
                            evals,
                            min_aa_len=args.min_aa_len,
                            strands=strands,
                            ref_state=args.ref_state,
                            seq_id=rec_id,
                        )
                eval_cache[seq_key] = evals
            for ev in evals:
                row = {
                    "locus_id": loc_id,
                    "id_full": id_full,
                    "seq_id": rec_id,
                    **ev.to_orf_fields(),
                    "ref_coverage": f"{ev.ref_coverage:.4f}",
                    "max_n_run_bp": ev.max_n_run_bp,
                    "notes": ev.notes,
                }
                rows.append(row)
                if ev.hap_protein:
                    protein_records.append((f"{rec_id}__{ev.feature_name}", ev.hap_protein))
        fieldnames = (
            "locus_id", "id_full", "seq_id", "feature_name", "annotation_source", "orf_status",
            "ref_comparison", "orf_aa_len", "ref_aa_len", "aa_len_ratio", "nt_identity_vs_ref",
            "aa_identity_vs_ref", "nonsyn_count", "premature_stop_count",
            "frameshift_count", "ref_coverage", "max_n_run_bp", "notes",
        )
    else:
        orf_cache: Dict[str, Tuple[int, List[CalledORF]]] = {}
        for header, seq in hap_records:
            rec_id = header.split()[0]
            loc_id, id_full = _split_locus_and_id(rec_id, fallback_locus)
            seq_key = seq.upper()
            cached = orf_cache.get(seq_key)
            if cached is None:
                n_run = max_n_run(seq)
                found = find_orfs(seq, mode=args.mode, min_aa_len=args.min_aa_len, strands=strands, seq_id=rec_id)
                fs_found: List[CalledORF] = []
                if args.rescue_frameshift_orfs and args.mode == "met_to_stop":
                    prim_prots = {o.protein_seq for o in found}
                    for s2s in find_orfs(seq, mode="stop_to_stop", min_aa_len=args.min_aa_len, strands=strands, seq_id=rec_id):
                        if s2s.protein_seq in prim_prots:
                            continue
                        fm = s2s.protein_seq.find("M")
                        if fm == -1 or fm >= 40:
                            fs_found.append(s2s)
                orf_cache[seq_key] = (n_run, found, fs_found)
            else:
                n_run, found, fs_found = cached
            for idx, orf in enumerate(found, start=1):
                feat_name = f"orf_{idx}"
                this_orf_id = f"{rec_id}_orf_{idx}"
                protein_key = f"{rec_id}__{feat_name}"
                rows.append({
                    "locus_id": loc_id,
                    "id_full": id_full,
                    "seq_id": rec_id,
                    "orf_id": this_orf_id,
                    "feature_name": feat_name,
                    "annotation_source": "six_frame_orf",
                    "orf_status": ORF_STATUS_INTACT,
                    "ref_comparison": (
                        ORF_NOVEL_IN_NONREF_INSERTION
                        if args.ref_state in {"empty_site", "solo_ltr"}
                        else ORF_NOT_EVALUABLE
                    ),
                    "orf_aa_len": orf.aa_len,
                    "ref_aa_len": 0,
                    "aa_len_ratio": "NA",
                    "nt_identity_vs_ref": "NA",
                    "aa_identity_vs_ref": "NA",
                    "nonsyn_count": 0,
                    "premature_stop_count": 0,
                    "frameshift_count": 0,
                    "ref_coverage": "0.0000",
                    "max_n_run_bp": n_run,
                    "strand": orf.strand,
                    "frame": orf.frame,
                    "start_nt": orf.start_nt,
                    "end_nt": orf.end_nt,
                    "aa_len": orf.aa_len,
                    "has_start_codon": str(orf.has_start_codon).lower(),
                    "has_stop_codon": str(orf.has_stop_codon).lower(),
                    "mode": orf.mode,
                    "notes": f"de_novo_no_ref_fasta;orf_id={this_orf_id}",
                })
                if orf.protein_seq:
                    protein_records.append((protein_key, orf.protein_seq))
            for fs_idx, orf in enumerate(fs_found, start=1):
                feat_name = f"fs_orf_{fs_idx}"
                this_orf_id = f"{rec_id}_fs_orf_{fs_idx}"
                protein_key = f"{rec_id}__{feat_name}"
                rows.append({
                    "locus_id": loc_id,
                    "id_full": id_full,
                    "seq_id": rec_id,
                    "orf_id": this_orf_id,
                    "feature_name": feat_name,
                    "annotation_source": "stop_to_stop_frameshift_rescue",
                    "orf_status": ORF_STATUS_INTACT,
                    "ref_comparison": (
                        ORF_NOVEL_IN_NONREF_INSERTION
                        if args.ref_state in {"empty_site", "solo_ltr"}
                        else ORF_NOT_EVALUABLE
                    ),
                    "orf_aa_len": orf.aa_len,
                    "ref_aa_len": 0,
                    "aa_len_ratio": "NA",
                    "nt_identity_vs_ref": "NA",
                    "aa_identity_vs_ref": "NA",
                    "nonsyn_count": 0,
                    "premature_stop_count": 0,
                    "frameshift_count": 0,
                    "ref_coverage": "0.0000",
                    "max_n_run_bp": n_run,
                    "strand": orf.strand,
                    "frame": orf.frame,
                    "start_nt": orf.start_nt,
                    "end_nt": orf.end_nt,
                    "aa_len": orf.aa_len,
                    "has_start_codon": str(orf.has_start_codon).lower(),
                    "has_stop_codon": str(orf.has_stop_codon).lower(),
                    "mode": orf.mode,
                    "notes": f"de_novo_fs_rescue;orf_id={this_orf_id}",
                })
                if orf.protein_seq:
                    protein_records.append((protein_key, orf.protein_seq))
        fieldnames = (
            "locus_id", "id_full", "seq_id", "orf_id", "feature_name", "annotation_source",
            "orf_status", "ref_comparison", "orf_aa_len", "ref_aa_len", "aa_len_ratio",
            "nt_identity_vs_ref", "aa_identity_vs_ref", "nonsyn_count", "premature_stop_count",
            "frameshift_count", "ref_coverage", "max_n_run_bp", "strand", "frame",
            "start_nt", "end_nt", "aa_len", "has_start_codon", "has_stop_codon", "mode", "notes",
        )

    atomic_write_tsv(args.output_tsv, rows, fieldnames)
    if protein_records:
        out_tsv_path = Path(args.output_tsv)
        faa_path = (
            Path(args.output_faa)
            if args.output_faa
            else out_tsv_path.with_suffix(".faa")
        )
        write_fasta(faa_path, protein_records)
    return 0


if __name__ == "__main__":
    sys.exit(main())
