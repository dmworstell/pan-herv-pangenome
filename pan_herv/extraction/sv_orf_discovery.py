"""Unbiased coding-retroelement SV discovery from HPRC SV VCFs, MEI catalogs, and PAFs.

Complements RepeatMasker-based discovery by discovering protein-coding retroelements
hidden in non-reference insertions or reference solo-LTR expansions across all
retroelement families—HERVs (Class I/II/III), *Metaviridae*, LINE-1 (``ORF1p`` +
``ORF2p`` Endonuclease/RT), and other coding retrotransposons—without requiring
per-assembly full-genome RepeatMasker runs.

Three composable discovery modes feed directly into ``cluster_and_classify_discoveries``:
  1. **HPRC MEI BED ingestion** (``parse_hprc_mei_bed``): ingests categorized HPRC
     Release 2 mobile-element insertion calls (e.g. WashU LIME-Aid
     ``all.final.INDEL.unique.gt.combined.{hg38,chm13}.bed``) covering polymorphic
     HERV ``ERV-LTR`` / ``LTR-ERV-LTR`` proviruses and full-length / ORF2-capable
     ``L1HS`` / ``L1PA2`` insertions with phased per-haplotype carrier genotypes.
  2. **SV VCF sequence-first ORF + HMM discovery** (``extract_vcf_insertion_alleles``):
     scans decomposed pangenome SV VCFs (e.g. HPRC Minigraph-Cactus ``.wave.vcf.gz``
     or PAV/Dipcall VCFs) for insertion alleles ``>= min_ins_bp``, deduplicates alleles,
     translates 6-frame ORFs, annotates against retroelement Pfam HMMs (``hmmscan`` or
     precomputed ``--domtblout``), and classifies taxonomic class directly from domain
     constellations + reference RepeatMasker overlap.
  3. **PAF CIGAR & split-alignment ORF + HMM discovery** (``extract_paf_insertions``):
     scans assembly-to-reference PAF alignments for ``>= min_ins_bp`` insertions, slices
     inserted assembly sequence via indexed ``FastaReader``, translates 6-frame ORFs,
     and classifies via retroelement Pfam HMMs.

Pure Python 3.9+ standard library implementation (optional external ``hmmscan``).
"""
from __future__ import annotations

import argparse
import logging
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union

from pan_herv.extraction.assembly_extract import PafHit, parse_paf_lines
from pan_herv.extraction.discovery import (
    CandidateDiscovery,
    ClusteredDiscovery,
    cluster_and_classify_discoveries,
    write_discovery_outputs,
)
from pan_herv.extraction.flank_anchors import FastaReader
from pan_herv.extraction.repeat_mask import (
    RepeatIndex,
    classify_element_class,
    infer_class_family_from_name,
    infer_family_subfamily,
    is_erv_or_ltr_retroelement,
    is_ltr_component,
    normalize_strand,
    open_text_maybe_gzip,
)
from pan_herv.orf.domain_annotator import (
    DEFAULT_MAX_IEVALUE,
    DomainHit,
    classify_domain,
    parse_domtblout,
    resolve_overlapping_hits,
    run_hmmer_scan,
)
from pan_herv.orf.orf_caller import CalledORF, find_orfs, write_fasta
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_RETRO,
    LocusRecord,
    atomic_write_tsv,
    load_locus_catalog,
    read_tsv,
)

LOG = logging.getLogger(__name__)

_CIGAR_TOKEN_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_DNA_ONLY_RE = re.compile(r"^[ACGTNacgtn]+$")
_SAFE_TOKEN_RE = re.compile(r"[^A-Za-z0-9_]+")

# Pfam profiles whose presence specifically identifies LINE-1 coding capacity.
LINE1_DIAGNOSTIC_PROFILES: Set[str] = {
    "Transposase_22",
    "Exo_endo_phos",
    "Exo_endo_phos_2",
    "Exo_endo_phos_3",
    "Exo_endo_phos2",
}

# Pfam profiles specific to Retroviridae (HERV) proteins.
HERV_DIAGNOSTIC_PROFILES: Set[str] = {
    "Gag_p10",
    "Gag_p12",
    "Gag_p17",
    "Gag_p24",
    "Gag_p30",
    "Gag_MA",
    "Retro_M",
    "TLV_gag",
    "Gag_spuma_N",
    "Gag_spuma_C",
    "Gag_FV_central",
    "Spuma_A9PTase",
    "dUTPase",
    "TLV_coat",
    "Herv_env",
    "HERV-K_env_2",
    "Foamy_virus_ENV",
    "Env_gp70",
    "Syncytin",
    "GP41",
    "HML2_Rec",
    "HERV-K_REC",
    "HML2_Np9",
    "HML6_Rec",
}

# Pfam profiles specific to Ty3/gypsy Metaviridae retrotransposons.
METAVIRIDAE_DIAGNOSTIC_PROFILES: Set[str] = {
    "Retrotrans_gag",
    "PNMA",
    "ARC_capsid",
    "Arc",
    "Arc_capsid_dom",
    "Arc_C",
    "Arc_MA",
    "Gypsy",
}

# Retroviral / LTR-retrotransposon Pol/Pro domains absent from non-LTR LINE-1.
LTR_RETROID_POL_PRO_PROFILES: Set[str] = {
    "rve",
    "Integrase_DNA",
    "Integrase_Zn",
    "Integrase_H2C2",
    "IN_DBD_C",
    "RVP",
    "RVP_2",
    "Peptidase_A2",
    "Peptidase_A17",
    "Peptidase_A2_2",
    "RNase_H",
}

# Conserved 8-mer motifs across human LINE-1 ORF2p (UniProt O00370, aa 500-1200:
# RT domain including catalytic FADD active site + C-terminal Cys-rich domain).
# Used to accurately identify common 5'-truncated LINE-1 insertions that lost
# ORF1p (Transposase_22) and Endonuclease (Exo_endo_phos), leaving only RVT_1.
LINE1_ORF2_RT_CTERM_MOTIFS: Tuple[str, ...] = (
    "KEGILPNS",
    "QVGFIPGM",
    "IDGMYLKI",
    "SLFADDMI",
    "ASKRIKYL",
    "LPMTFFTE",
    "TEPSEIMP",
    "KTIKTLEE",
    "TYSSDKGL",
    "YHLTPVRM",
    "KDYKSCCY",
)

# Non-autonomous MaLR families (THE1/MLT1/MST) never encode retroviral Gag/Pro/Pol/Env.
_NON_AUTONOMOUS_MALR_PREFIXES: Tuple[str, ...] = ("MLT1", "THE1", "MST")


def _count_line1_orf2_motifs(orfs: Iterable[CalledORF]) -> int:
    """Count distinct conserved human LINE-1 ORF2p RT/C-term motifs across candidate ORFs."""
    matched: Set[str] = set()
    for orf in orfs:
        pseq = (orf.protein_seq or "").upper()
        if not pseq:
            continue
        for motif in LINE1_ORF2_RT_CTERM_MOTIFS:
            if motif in pseq:
                matched.add(motif)
    return len(matched)


def _has_line1_poly_a_tail(seq: str, min_run: int = 12, window: int = 80) -> bool:
    """Detect a 3' poly(A) or 5' poly(T) tract near insertion termini characteristic of L1 TPRT."""
    s = (seq or "").upper()
    if len(s) < min_run:
        return False
    tail = s[-window:]
    head = s[:window]
    return ("A" * min_run) in tail or ("T" * min_run) in head


def _is_non_autonomous_malr(rep_name: str, rep_family: str) -> bool:
    fam_up = (rep_family or "").upper()
    name_up = (rep_name or "").upper()
    if "MALR" in fam_up:
        return True
    return name_up.startswith(_NON_AUTONOMOUS_MALR_PREFIXES)


SV_ORF_REPORT_COLUMNS: Tuple[str, ...] = (
    "ins_id",
    "source_mode",
    "ref_chrom",
    "ref_start",
    "ref_end",
    "ins_len",
    "n_carrying_haps",
    "inferred_element_class",
    "inferred_retroviral_class",
    "inferred_family",
    "inferred_subfamily",
    "inferred_strand",
    "n_orfs_with_hits",
    "max_orf_aa",
    "features_detected",
    "domains_detected",
    "best_ievalue",
    "ref_solo_ltr_context",
    "carrying_haplotypes",
    "notes",
)


@dataclass(frozen=True)
class SVInsertionRecord:
    """One candidate structural insertion allele (>= min_ins_bp) with sequence."""

    ins_id: str
    source_mode: str                  # paf_cigar_ins | paf_split_ins | vcf_alt_ins
    ref_chrom: str
    ref_start: int                    # 0-based reference insertion coordinate
    ref_end: int
    ins_len: int
    seq: str                          # inserted DNA (optionally with flanking pad)
    carrying_haplotypes: Tuple[str, ...]
    asm_contig: str = ""
    asm_start: int = 0
    asm_end: int = 0
    asm_strand: str = "+"
    vcf_info_hint: str = ""


@dataclass(frozen=True)
class AnnotatedSVInsertion:
    """An SV insertion confirmed to encode >= 1 retroelement HMM domain."""

    record: SVInsertionRecord
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str
    inferred_strand: str
    ltr_names: Tuple[str, ...]
    n_orfs_with_hits: int
    max_orf_aa: int
    features_detected: Tuple[str, ...]
    domains_detected: Tuple[str, ...]
    best_ievalue: float
    ref_solo_ltr_context: str
    notes: str = ""

    def to_report_row(self) -> Dict[str, object]:
        return {
            "ins_id": self.record.ins_id,
            "source_mode": self.record.source_mode,
            "ref_chrom": self.record.ref_chrom,
            "ref_start": self.record.ref_start,
            "ref_end": self.record.ref_end,
            "ins_len": self.record.ins_len,
            "n_carrying_haps": len(self.record.carrying_haplotypes),
            "inferred_element_class": self.element_class,
            "inferred_retroviral_class": self.retroviral_class,
            "inferred_family": self.family,
            "inferred_subfamily": self.subfamily,
            "inferred_strand": self.inferred_strand,
            "n_orfs_with_hits": self.n_orfs_with_hits,
            "max_orf_aa": self.max_orf_aa,
            "features_detected": ";".join(self.features_detected),
            "domains_detected": ";".join(self.domains_detected),
            "best_ievalue": f"{self.best_ievalue:.3e}",
            "ref_solo_ltr_context": self.ref_solo_ltr_context,
            "carrying_haplotypes": ";".join(self.record.carrying_haplotypes),
            "notes": self.notes,
        }


# --- Mode 1: Official HPRC Release 2 MEI BED ingestion (WashU LIME-Aid) ---

def _parse_hprc_gt_list(gt_field: str) -> List[str]:
    """Parse ``HG01123:1|0,HG01884:1|1,...`` into haplotype IDs ``HG01123#hap1``."""
    haps: List[str] = []
    if not gt_field or gt_field == ".":
        return haps
    for token in gt_field.split(","):
        tok = token.strip()
        if not tok or ":" not in tok:
            continue
        sample, gt = tok.split(":", 1)
        sample = sample.strip()
        alleles = re.split(r"[|/]", gt.strip())
        for idx, al in enumerate(alleles, 1):
            if al.isdigit() and int(al) > 0:
                haps.append(f"{sample}#hap{idx}")
    return haps


def _classify_mei_label(
    mei_name: str,
    mei_status: str,
) -> Optional[Tuple[str, str, str, str, bool]]:
    """Map an HPRC MEI label (e.g. ``HERVK-int``, ``L1HS``) to taxonomy.

    Returns ``(element_class, retroviral_class, family, subfamily, is_line1)``
    or ``None`` for non-coding SINE/Alu/SVA/soloLTR entries.
    """
    raw = (mei_name or "").strip()
    upper = raw.upper()
    st_upper = (mei_status or "").strip().upper()

    # Non-coding SINEs, SVAs, and solo-LTR-only insertions without internal body.
    if upper.startswith(("ALU", "SVA", "FRAM", "FLAM", "MIR")):
        return None
    if st_upper == "SOLOLTR":
        return None

    # LINE-1 subfamilies (L1HS, L1PA2, L1PA3, L1MA2, LINE1, etc.)
    if upper.startswith("L1") or upper.startswith("LINE1") or upper == "LINE-1":
        return (ELEMENT_CLASS_LINE1, "NonLTR_LINE1", "LINE-1", raw, True)

    # Other coding LINE families (L2, CR1, RTE)
    if upper.startswith(("L2", "CR1", "RTE")):
        return (ELEMENT_CLASS_OTHER_RETRO, "Other_Retrotransposon", upper, raw, False)

    # HERV / ERV proviral insertions (ERV-LTR, LTR-ERV-LTR, HERV*-int, Harlequin, etc.)
    if "ERV" in st_upper or "HERV" in upper or "ERV" in upper or "HARLEQUIN" in upper or "PRIMA" in upper:
        rc, rf = infer_class_family_from_name(raw)
        fam, subfam, rclass = infer_family_subfamily(raw, rf or "ERV")
        return (ELEMENT_CLASS_HERV, rclass, fam, subfam or raw, False)

    return None


def parse_hprc_mei_bed(
    mei_bed_path: Path | str,
    *,
    include_herv: bool = True,
    include_line1: bool = True,
    min_herv_ins_bp: int = 1000,
    min_line1_ins_bp: int = 4000,
    include_dels: bool = False,
) -> List[CandidateDiscovery]:
    """Parse a WashU HPRCv2 LIME-Aid combined MEI BED into ``CandidateDiscovery`` records.

    Expected 9-column tab-delimited format (headerless or with ``#`` header):
    ``chrom  start  end  mei_type  svlen  strand  svtype  sample_gts  intact_status``
    """
    candidates: List[CandidateDiscovery] = []
    with open_text_maybe_gzip(mei_bed_path) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if not line or line.startswith("#") or line.startswith("chrom\t"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            chrom = cols[0].strip()
            try:
                start = int(cols[1])
                end = int(cols[2])
                svlen = abs(int(cols[4]))
            except ValueError:
                continue
            mei_name = cols[3].strip()
            strand = normalize_strand(cols[5].strip())
            svtype = cols[6].strip().upper()
            gt_field = cols[7].strip()
            mei_status = cols[8].strip()

            if svtype != "INS" and not (include_dels and svtype == "DEL"):
                continue

            classified = _classify_mei_label(mei_name, mei_status)
            if classified is None:
                continue
            eclass, rclass, family, subfamily, is_l1 = classified

            if is_l1:
                if not include_line1 or svlen < min_line1_ins_bp:
                    continue
            elif eclass == ELEMENT_CLASS_HERV:
                if not include_herv or svlen < min_herv_ins_bp:
                    continue
            else:
                if svlen < min_herv_ins_bp:
                    continue

            carrying_haps = _parse_hprc_gt_list(gt_field)
            if not carrying_haps:
                carrying_haps = ["HPRC_MEI_cohort"]

            has_internal = (
                (eclass == ELEMENT_CLASS_HERV and ("ERV" in mei_status.upper() or "-int" in mei_name.lower()))
                or is_l1
            )
            int_names = (mei_name,) if has_internal else ()
            note_str = f"hprc_mei={mei_name};svlen={svlen}bp;svtype={svtype};status={mei_status}"

            for hap_id in carrying_haps:
                candidates.append(
                    CandidateDiscovery(
                        haplotype_id=hap_id,
                        discovery_mode="hprc_mei_bed",
                        ref_chrom=chrom,
                        ref_start=start,
                        ref_end=end,
                        ref_strand=strand,
                        asm_contig="",
                        asm_start=0,
                        asm_end=0,
                        asm_span=svlen,
                        span_delta=svlen,
                        element_class=eclass,
                        retroviral_class=rclass,
                        family=family,
                        subfamily=subfamily,
                        ltr_names=(),
                        int_names=int_names,
                        has_internal=has_internal,
                        nested_tes=(),
                        is_processed_pseudogene=False,
                        notes=note_str,
                    )
                )
    return candidates


# --- Mode 2: Decomposed SV VCF sequence extraction (e.g. HPRC Minigraph-Cactus wave VCF) ---

def extract_vcf_insertion_alleles(
    vcf_path: Path | str,
    *,
    min_ins_bp: int = 1000,
    max_ins_bp: int = 50000,
    default_haplotype_id: str = "vcf_cohort",
) -> List[SVInsertionRecord]:
    """Extract explicit DNA insertion alleles (>= ``min_ins_bp``) from an SV VCF."""
    records: List[SVInsertionRecord] = []
    sample_names: List[str] = []
    idx = 0

    with open_text_maybe_gzip(vcf_path) as handle:
        for raw_line in handle:
            if not raw_line or raw_line.startswith("##"):
                continue
            line = raw_line.rstrip("\r\n")
            if line.startswith("#CHROM"):
                hdr = line.split("\t")
                if len(hdr) > 9:
                    sample_names = hdr[9:]
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                continue

            chrom = cols[0]
            try:
                pos_0 = max(0, int(cols[1]) - 1)
            except ValueError:
                continue
            ref_allele = cols[3]
            ref_len = len(ref_allele)
            alt_alleles = cols[4].split(",")
            info_str = cols[7]

            # Identify qualifying ALT allele indices (1-based in GT field).
            qual_alts: List[Tuple[int, str, int]] = []
            for alt_i, alt_seq in enumerate(alt_alleles, 1):
                if alt_seq.startswith("<") or alt_seq == "*" or alt_seq == ".":
                    continue
                delta = len(alt_seq) - ref_len
                if delta < min_ins_bp or delta > max_ins_bp:
                    continue
                if not _DNA_ONLY_RE.match(alt_seq):
                    continue
                qual_alts.append((alt_i, alt_seq.upper(), delta))

            if not qual_alts:
                continue

            # Map each qualifying allele index to its carrying haplotypes.
            carriers_by_alt: Dict[int, List[str]] = {alt_i: [] for alt_i, _, _ in qual_alts}
            if len(cols) > 9 and sample_names:
                fmt_keys = cols[8].split(":")
                gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else 0
                for s_name, s_val in zip(sample_names, cols[9:]):
                    parts = s_val.split(":")
                    gt = parts[gt_idx] if gt_idx < len(parts) else "."
                    if gt in {".", "./.", ".|.", "0", "0/0", "0|0"}:
                        continue
                    alleles = re.split(r"[|/]", gt)
                    for hap_i, al in enumerate(alleles, 1):
                        if al.isdigit():
                            ai = int(al)
                            if ai in carriers_by_alt:
                                carriers_by_alt[ai].append(f"{s_name}#hap{hap_i}")

            for alt_i, alt_seq, delta in qual_alts:
                carriers = carriers_by_alt.get(alt_i, [])
                if not carriers:
                    carriers = [default_haplotype_id]
                idx += 1
                chrom_clean = _SAFE_TOKEN_RE.sub("_", chrom).strip("_")
                ins_id = f"VCFINS_{chrom_clean}_{pos_0}_a{alt_i}_{delta}bp_{idx}"
                records.append(
                    SVInsertionRecord(
                        ins_id=ins_id,
                        source_mode="vcf_alt_ins",
                        ref_chrom=chrom,
                        ref_start=pos_0,
                        ref_end=pos_0 + ref_len,
                        ins_len=delta,
                        seq=alt_seq,
                        carrying_haplotypes=tuple(sorted(set(carriers))),
                        vcf_info_hint=info_str[:180],
                    )
                )
    return records


# --- Mode 3: Assembly-to-reference PAF CIGAR + split-alignment insertion extraction ---

def extract_paf_insertions(
    haplotype_id: str,
    paf_hits: Iterable[PafHit],
    assembly_fasta: Union[FastaReader, Path, str],
    *,
    min_ins_bp: int = 1000,
    max_ins_bp: int = 50000,
    min_mapq: int = 20,
    flank_pad: int = 300,
    max_split_ref_gap: int = 500,
    include_secondary: bool = False,
) -> List[SVInsertionRecord]:
    """Extract >= ``min_ins_bp`` inserted sequences from assembly-to-reference PAF hits.

    Detects both in-CIGAR ``I`` operations and collinear split-alignment assembly gaps
    (capturing 8–15 kb proviral insertions even if minimap2 splits the alignment).
    """
    reader = assembly_fasta if isinstance(assembly_fasta, FastaReader) else FastaReader(assembly_fasta)
    owns_reader = not isinstance(assembly_fasta, FastaReader)
    records: List[SVInsertionRecord] = []
    seen_spans: Set[Tuple[str, int, int]] = set()
    primary_by_contig: Dict[str, List[PafHit]] = defaultdict(list)
    idx = 0

    try:
        for hit in paf_hits:
            if hit.mapq < min_mapq:
                continue
            if hit.is_secondary and not include_secondary:
                continue
            primary_by_contig[hit.qname].append(hit)
            if not hit.cigar:
                continue

            contig = hit.qname
            ref_chrom = hit.ctg
            t = hit.ts
            q = hit.qs if hit.strand == "+" else hit.qe

            for length_s, op in _CIGAR_TOKEN_RE.findall(hit.cigar):
                length = int(length_s)
                if op in {"M", "=", "X"}:
                    t += length
                    q = (q + length) if hit.strand == "+" else (q - length)
                elif op in {"D", "N"}:
                    t += length
                elif op == "I":
                    ins_s = q if hit.strand == "+" else (q - length)
                    ins_e = (q + length) if hit.strand == "+" else q
                    q = (q + length) if hit.strand == "+" else (q - length)
                    if length < min_ins_bp or length > max_ins_bp:
                        continue
                    if not reader.has_chrom(contig):
                        continue
                    ctg_len = reader.get_length(contig)
                    slice_s = max(0, ins_s - flank_pad)
                    slice_e = min(ctg_len, ins_e + flank_pad)
                    seq = reader.fetch(contig, slice_s, slice_e).upper()
                    if len(seq) < min_ins_bp:
                        continue
                    idx += 1
                    chrom_clean = _SAFE_TOKEN_RE.sub("_", ref_chrom).strip("_")
                    hap_clean = _SAFE_TOKEN_RE.sub("_", haplotype_id).strip("_")
                    ins_id = f"PAFINS_{hap_clean}_{chrom_clean}_{t}_{length}bp_{idx}"
                    seen_spans.add((contig, ins_s, ins_e))
                    records.append(
                        SVInsertionRecord(
                            ins_id=ins_id,
                            source_mode="paf_cigar_ins",
                            ref_chrom=ref_chrom,
                            ref_start=t,
                            ref_end=t,
                            ins_len=length,
                            seq=seq,
                            carrying_haplotypes=(haplotype_id,),
                            asm_contig=contig,
                            asm_start=ins_s,
                            asm_end=ins_e,
                            asm_strand=hit.strand,
                        )
                    )

        # Also inspect collinear split-alignment gaps on the same contig/chrom/strand.
        for contig, hits in primary_by_contig.items():
            if len(hits) < 2 or not reader.has_chrom(contig):
                continue
            hits_sorted = sorted(hits, key=lambda h: (h.qs, h.qe))
            ctg_len = reader.get_length(contig)
            for left, right in zip(hits_sorted, hits_sorted[1:]):
                if left.ctg != right.ctg or left.strand != right.strand:
                    continue
                asm_gap = right.qs - left.qe
                if asm_gap < min_ins_bp or asm_gap > max_ins_bp:
                    continue
                if left.strand == "+":
                    ref_gap = abs(right.ts - left.te)
                    ref_pos = (left.te + right.ts) // 2
                else:
                    ref_gap = abs(left.ts - right.te)
                    ref_pos = (right.te + left.ts) // 2
                if ref_gap > max_split_ref_gap:
                    continue
                ins_s, ins_e = left.qe, right.qs
                if any(
                    sc == contig and min(se, ins_e) > max(ss, ins_s)
                    for sc, ss, se in seen_spans
                ):
                    continue
                slice_s = max(0, ins_s - flank_pad)
                slice_e = min(ctg_len, ins_e + flank_pad)
                seq = reader.fetch(contig, slice_s, slice_e).upper()
                if len(seq) < min_ins_bp:
                    continue
                idx += 1
                chrom_clean = _SAFE_TOKEN_RE.sub("_", left.ctg).strip("_")
                hap_clean = _SAFE_TOKEN_RE.sub("_", haplotype_id).strip("_")
                ins_id = f"PAFSPLIT_{hap_clean}_{chrom_clean}_{ref_pos}_{asm_gap}bp_{idx}"
                seen_spans.add((contig, ins_s, ins_e))
                records.append(
                    SVInsertionRecord(
                        ins_id=ins_id,
                        source_mode="paf_split_ins",
                        ref_chrom=left.ctg,
                        ref_start=ref_pos,
                        ref_end=ref_pos,
                        ins_len=asm_gap,
                        seq=seq,
                        carrying_haplotypes=(haplotype_id,),
                        asm_contig=contig,
                        asm_start=ins_s,
                        asm_end=ins_e,
                        asm_strand=left.strand,
                    )
                )
    finally:
        if owns_reader:
            reader.close()

    return records


# --- 6-frame ORF translation + Pfam HMM taxonomic classification ---

def translate_insertion_orfs(
    insertions: Sequence[SVInsertionRecord],
    *,
    min_orf_aa: int = 100,
    orf_mode: str = "met_to_stop",
) -> Tuple[List[CalledORF], Dict[str, Tuple[SVInsertionRecord, CalledORF]]]:
    """Call 6-frame ORFs across all SV insertion sequences.

    Returns ``(called_orfs_for_hmmer, orf_id_to_context_map)``.
    """
    all_orfs: List[CalledORF] = []
    orf_index: Dict[str, Tuple[SVInsertionRecord, CalledORF]] = {}

    for rec in insertions:
        called = find_orfs(
            rec.seq,
            mode=orf_mode,
            min_aa_len=min_orf_aa,
            seq_id=rec.ins_id,
        )
        for orf in called:
            all_orfs.append(orf)
            orf_index[orf.orf_id] = (rec, orf)

    return all_orfs, orf_index


def _flip_strand(strand_a: str, strand_b: str) -> str:
    if strand_a not in {"+", "-"}:
        return "."
    if strand_b == "-":
        return "-" if strand_a == "+" else "+"
    return strand_a


def infer_taxonomy_from_domains(
    ins: SVInsertionRecord,
    hits_with_orfs: Sequence[Tuple[DomainHit, CalledORF]],
    ref_repeat_index: Optional[RepeatIndex] = None,
    *,
    ref_slop: int = 500,
) -> Optional[AnnotatedSVInsertion]:
    """Infer retroelement taxonomy and strand from resolved HMMER domain hits."""
    curated_pairs: List[Tuple[DomainHit, CalledORF, str, str, str]] = []
    for hit, orf in hits_with_orfs:
        mapping = classify_domain(hit.profile_name, hit.profile_accession)
        if mapping is None:
            continue
        curated_pairs.append((hit, orf, mapping.profile_name, mapping.feature_name, mapping.taxonomic_hint))

    if not curated_pairs:
        return None

    profile_names = {p for _, _, p, _, _ in curated_pairs}
    features = sorted({feat for _, _, _, feat, _ in curated_pairs})
    domains = sorted(profile_names)
    best_ievalue = min(hit.i_evalue for hit, _, _, _, _ in curated_pairs)
    orf_ids = {orf.orf_id for _, orf, _, _, _ in curated_pairs}
    max_orf_aa = max(orf.aa_len for _, orf, _, _, _ in curated_pairs)

    # Strand weighted by total bit score of domain hits on each ORF strand.
    strand_scores: Counter = Counter()
    for hit, orf, _, _, _ in curated_pairs:
        strand_scores[orf.strand] += max(1.0, hit.domain_score)
    dom_orf_strand = strand_scores.most_common(1)[0][0] if strand_scores else "+"
    inferred_strand = _flip_strand(dom_orf_strand, ins.asm_strand)

    # Check overlapping reference RepeatMasker solo-LTR context (if available).
    ref_ltr_hits = []
    ref_ltr_context = ""
    ref_ltr_names: Tuple[str, ...] = ()
    if ref_repeat_index is not None:
        raw_ref = ref_repeat_index.overlaps(
            ins.ref_chrom,
            max(0, ins.ref_start - ref_slop),
            ins.ref_end + ref_slop,
            predicate=is_erv_or_ltr_retroelement,
        )
        ref_ltr_hits = [r for r in raw_ref if is_ltr_component(r)]
        if ref_ltr_hits:
            ref_ltr_names = tuple(sorted({r.rep_name for r in ref_ltr_hits}))
            ref_ltr_context = ";".join(
                sorted({f"{r.rep_name}({r.length}bp)" for r in ref_ltr_hits})
            )

    has_l1_diag = bool(profile_names & LINE1_DIAGNOSTIC_PROFILES)
    has_herv_diag = bool(profile_names & HERV_DIAGNOSTIC_PROFILES)
    has_meta_diag = bool(profile_names & METAVIRIDAE_DIAGNOSTIC_PROFILES)
    has_ltr_pol_pro = bool(profile_names & LTR_RETROID_POL_PRO_PROFILES)
    has_any_rt = any(p.startswith("RVT_") or p == "zf-RVT" for p in profile_names)

    # Check for common 5'-truncated LINE-1 insertions (lost ORF1p & Exo_endo_phos, leaving RVT_1 only).
    hit_orfs = [orf for _, orf, _, _, _ in curated_pairs]
    n_l1_motifs = _count_line1_orf2_motifs(hit_orfs) if (has_any_rt and not has_herv_diag and not has_ltr_pol_pro and not has_meta_diag) else 0
    is_5p_trunc_l1 = (
        not has_l1_diag
        and not has_herv_diag
        and not has_ltr_pol_pro
        and not has_meta_diag
        and has_any_rt
        and n_l1_motifs >= 2
    )

    extra_notes: List[str] = [f"domains={','.join(domains)}", f"max_orf_aa={max_orf_aa}"]

    if (has_l1_diag or is_5p_trunc_l1) and not has_herv_diag and not has_ltr_pol_pro:
        element_class = ELEMENT_CLASS_LINE1
        retroviral_class = "NonLTR_LINE1"
        family = "LINE-1"
        subfamily = "L1_ORF_candidate"
        has_orf1 = "Transposase_22" in profile_names
        has_en = bool(profile_names & {"Exo_endo_phos", "Exo_endo_phos_2", "Exo_endo_phos_3", "Exo_endo_phos2"})
        has_rt = has_any_rt
        if has_orf1 and (has_en or has_rt):
            subfamily = "L1HS_ORF1_ORF2_candidate"
        elif is_5p_trunc_l1:
            subfamily = "L1_5prime_truncated_ORF2"
            has_polya = _has_line1_poly_a_tail(ins.seq)
            extra_notes.append(f"l1_5prime_truncated=true;l1_motifs={n_l1_motifs};polyA={int(has_polya)}")
        elif has_en or has_rt:
            subfamily = "L1_ORF2_candidate"
        elif has_orf1:
            subfamily = "L1_ORF1_candidate"
        extra_notes.append(f"l1_coding=orf1:{int(has_orf1)},en:{int(has_en)},rt:{int(has_rt)}")
    elif has_meta_diag and not has_herv_diag:
        element_class = ELEMENT_CLASS_METAVIRIDAE
        retroviral_class = "Ty3_Gypsy_Metaviridae"
        family = "Metaviridae"
        subfamily = "Ty3_Gypsy_candidate"
    elif has_herv_diag or has_ltr_pol_pro:
        # Require true retroviral/LTR-element coding domains (Gag/Pro/RNaseH/Integrase/Env/Rec);
        # never promote an RVT_1-only insertion into HERV solely via an adjacent ancient solo-LTR.
        element_class = ELEMENT_CLASS_HERV
        autonomous_ltrs = [r for r in ref_ltr_hits if not _is_non_autonomous_malr(r.rep_name, r.rep_family)]
        if autonomous_ltrs:
            primary_ltr = max(autonomous_ltrs, key=lambda r: r.length)
            fam, subfam, rclass = infer_family_subfamily(primary_ltr.rep_name, primary_ltr.rep_family)
            family = fam
            subfamily = subfam or primary_ltr.rep_name
            retroviral_class = rclass
        else:
            retroviral_class = "HERV_Unclassified"
            family = "HERV_ORF_Discovery"
            subfamily = "HERV_HMM_candidate"
            if "HERV-K_REC" in profile_names or "HERV-K_env_2" in profile_names or "dUTPase" in profile_names:
                retroviral_class = "Class_II"
                family = "HERV-K"
                subfamily = "HERV-K_candidate"
            elif "Foamy_virus_ENV" in profile_names or "Spuma_A9PTase" in profile_names or "Gag_spuma_N" in profile_names:
                retroviral_class = "Class_III"
                family = "HERV-L"
                subfamily = "HERV-L_candidate"
    else:
        # Shared RT-only domain without L1 ORF2p signature or retroviral Gag/Pro/RNaseH/IN/Env.
        element_class = ELEMENT_CLASS_OTHER_RETRO
        retroviral_class = "Other_Retrotransposon"
        family = "RT_Coding_Retroelement"
        subfamily = "RVT_candidate"

    return AnnotatedSVInsertion(
        record=ins,
        element_class=element_class,
        retroviral_class=retroviral_class,
        family=family,
        subfamily=subfamily,
        inferred_strand=inferred_strand,
        ltr_names=ref_ltr_names if element_class == ELEMENT_CLASS_HERV else (),
        n_orfs_with_hits=len(orf_ids),
        max_orf_aa=max_orf_aa,
        features_detected=tuple(features),
        domains_detected=tuple(domains),
        best_ievalue=best_ievalue,
        ref_solo_ltr_context=ref_ltr_context,
        notes=";".join(extra_notes),
    )


def annotate_sv_insertions(
    insertions: Sequence[SVInsertionRecord],
    *,
    hmm_db: Optional[Path | str] = None,
    domtblout_path: Optional[Path | str] = None,
    precomputed_hits: Optional[Sequence[DomainHit]] = None,
    ref_repeat_index: Optional[RepeatIndex] = None,
    min_orf_aa: int = 100,
    max_ievalue: float = DEFAULT_MAX_IEVALUE,
    cpus: int = 4,
    out_orf_fasta: Optional[Path | str] = None,
) -> List[AnnotatedSVInsertion]:
    """Translate SV insertion sequences, run or load HMMER domain hits, and classify."""
    if not insertions:
        return []

    all_orfs, orf_index = translate_insertion_orfs(insertions, min_orf_aa=min_orf_aa)
    if out_orf_fasta is not None:
        write_fasta(out_orf_fasta, [(o.orf_id, o.protein_seq) for o in all_orfs])

    if not all_orfs:
        return []

    if precomputed_hits is not None:
        resolved_by_orf = resolve_overlapping_hits(
            [h for h in precomputed_hits if h.i_evalue <= max_ievalue]
        )
    elif domtblout_path is not None:
        raw_hits = parse_domtblout(domtblout_path, program="auto", max_ievalue=max_ievalue)
        resolved_by_orf = resolve_overlapping_hits(raw_hits)
    elif hmm_db is not None:
        # Deduplicate identical translated protein sequences before HMMER scanning (massive speedup
        # on cohort-wide SV VCFs with repeated tandem/MEI alleles), then fan hits back out.
        seq_to_orf_ids: Dict[str, List[str]] = defaultdict(list)
        unique_orfs: List[CalledORF] = []
        rep_to_seq: Dict[str, str] = {}
        for orf in all_orfs:
            if orf.protein_seq not in seq_to_orf_ids:
                unique_orfs.append(orf)
                rep_to_seq[orf.orf_id] = orf.protein_seq
            seq_to_orf_ids[orf.protein_seq].append(orf.orf_id)
        hmmer_prog = "hmmsearch" if len(unique_orfs) > 200 else "hmmscan"
        LOG.info(
            "Running %s on %d unique ORFs (deduplicated from %d total ORFs across %d insertions).",
            hmmer_prog,
            len(unique_orfs),
            len(all_orfs),
            len(insertions),
        )
        rep_hits = run_hmmer_scan(
            unique_orfs,
            hmm_db,
            program=hmmer_prog,
            threads=cpus,
            max_ievalue=max_ievalue,
        )
        resolved_by_orf = {}
        for rep_id, hits in rep_hits.items():
            pseq = rep_to_seq.get(rep_id)
            if pseq is None:
                resolved_by_orf[rep_id] = hits
                continue
            for oid in seq_to_orf_ids[pseq]:
                if oid == rep_id:
                    resolved_by_orf[oid] = hits
                else:
                    resolved_by_orf[oid] = [
                        DomainHit(
                            orf_id=oid,
                            profile_name=h.profile_name,
                            profile_accession=h.profile_accession,
                            orf_len=h.orf_len,
                            profile_len=h.profile_len,
                            full_evalue=h.full_evalue,
                            full_score=h.full_score,
                            domain_num=h.domain_num,
                            domain_total=h.domain_total,
                            c_evalue=h.c_evalue,
                            i_evalue=h.i_evalue,
                            domain_score=h.domain_score,
                            hmm_from=h.hmm_from,
                            hmm_to=h.hmm_to,
                            ali_from=h.ali_from,
                            ali_to=h.ali_to,
                            env_from=h.env_from,
                            env_to=h.env_to,
                            accuracy=h.accuracy,
                            description=h.description,
                            feature_name=h.feature_name,
                            supergroup=h.supergroup,
                            taxonomic_hint=h.taxonomic_hint,
                        )
                        for h in hits
                    ]
    else:
        raise ValueError("Provide one of hmm_db, domtblout_path, or precomputed_hits.")

    hits_by_ins: Dict[str, List[Tuple[DomainHit, CalledORF]]] = defaultdict(list)
    ins_by_id: Dict[str, SVInsertionRecord] = {rec.ins_id: rec for rec in insertions}
    for orf_id, orf_hits in resolved_by_orf.items():
        ctx = orf_index.get(orf_id)
        if ctx is None:
            continue
        rec, orf = ctx
        for hit in orf_hits:
            hits_by_ins[rec.ins_id].append((hit, orf))

    annotated: List[AnnotatedSVInsertion] = []
    for ins_id, hit_pairs in hits_by_ins.items():
        rec = ins_by_id[ins_id]
        ann = infer_taxonomy_from_domains(rec, hit_pairs, ref_repeat_index=ref_repeat_index)
        if ann is not None:
            annotated.append(ann)

    annotated.sort(key=lambda a: (a.record.ref_chrom, a.record.ref_start, a.record.ins_id))
    return annotated


def annotated_insertions_to_candidates(
    annotated: Sequence[AnnotatedSVInsertion],
) -> List[CandidateDiscovery]:
    """Convert HMM-annotated SV insertions into ``CandidateDiscovery`` records."""
    candidates: List[CandidateDiscovery] = []
    for ann in annotated:
        rec = ann.record
        for hap_id in rec.carrying_haplotypes:
            candidates.append(
                CandidateDiscovery(
                    haplotype_id=hap_id,
                    discovery_mode=f"sv_orf_hmm:{rec.source_mode}",
                    ref_chrom=rec.ref_chrom,
                    ref_start=rec.ref_start,
                    ref_end=rec.ref_end,
                    ref_strand=ann.inferred_strand,
                    asm_contig=rec.asm_contig,
                    asm_start=rec.asm_start,
                    asm_end=rec.asm_end,
                    asm_span=rec.ins_len,
                    span_delta=rec.ins_len,
                    element_class=ann.element_class,
                    retroviral_class=ann.retroviral_class,
                    family=ann.family,
                    subfamily=ann.subfamily,
                    ltr_names=ann.ltr_names,
                    int_names=ann.domains_detected,
                    has_internal=True,
                    nested_tes=(),
                    is_processed_pseudogene=False,
                    notes=ann.notes,
                )
            )
    return candidates


# --- CLI entrypoint ---

def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=(
            "Discover protein-coding retroelements (HERV, Metaviridae, LINE-1 ORF1p/ORF2p, "
            "Other Retrotransposons) from HPRC MEI BEDs, SV VCFs, or assembly PAFs + Pfam HMMs."
        )
    )
    p.add_argument("--ref-rmsk", required=True, help="Reference RepeatMasker file (.out, UCSC rmsk, or BED; plain/gz).")
    p.add_argument("--ref-rmsk-format", default="auto", choices=("auto", "rmsk_out", "ucsc", "bed"))
    p.add_argument("--ref-build", default="GRCh38", help="Reference genome build (GRCh38 or CHM13).")
    p.add_argument("--catalog", default=None, help="Existing seed loci_catalog.tsv to cross-check against.")

    # Source inputs (one or more may be combined)
    p.add_argument("--hprc-mei-bed", default=None, help="WashU HPRCv2 LIME-Aid combined MEI BED file.")
    p.add_argument("--sv-vcf", default=None, help="Decomposed SV VCF (.vcf or .vcf.gz) with explicit ALT sequences.")
    p.add_argument("--paf", default=None, help="Single-haplotype assembly-to-reference PAF (requires --assembly-fasta).")
    p.add_argument("--assembly-fasta", default=None, help="Assembly FASTA (with .fai) for --paf mode.")
    p.add_argument("--haplotype-id", default="hap1", help="Haplotype ID for single --paf mode.")
    p.add_argument(
        "--haplotypes-tsv",
        default=None,
        help="Multi-haplotype TSV with columns: haplotype_id, assembly_fasta, paf.",
    )

    # HMM / ORF options
    p.add_argument("--hmm-db", default=None, help="Pressed Pfam retroelement HMM database for hmmscan.")
    p.add_argument("--domtblout", default=None, help="Precomputed hmmscan --domtblout (skips running hmmscan).")
    p.add_argument("--out-orf-fasta", default=None, help="Optional path to write translated SV insertion ORFs.")
    p.add_argument("--min-ins-bp", type=int, default=1000, help="Minimum SV insertion length in bp (default: 1000).")
    p.add_argument("--max-ins-bp", type=int, default=50000, help="Maximum SV insertion length in bp (default: 50000).")
    p.add_argument("--min-line1-ins-bp", type=int, default=4000, help="Minimum LINE-1 MEI length in bp (default: 4000).")
    p.add_argument("--min-orf-aa", type=int, default=100, help="Minimum 6-frame ORF length in aa (default: 100).")
    p.add_argument("--max-ievalue", type=float, default=DEFAULT_MAX_IEVALUE, help="HMMER i-Evalue cutoff (default: 1e-5).")
    p.add_argument("--min-mapq", type=int, default=20, help="Minimum PAF MAPQ (default: 20).")
    p.add_argument("--cpus", type=int, default=4, help="CPUs for hmmscan (default: 4).")
    p.add_argument("--min-support-haps", type=int, default=1, help="Minimum supporting haplotypes for promotion.")
    p.add_argument("--cluster-slop", type=int, default=500, help="Clustering distance on ref coords (bp).")

    # Outputs
    p.add_argument("--out-sv-orfs", default=None, help="Optional per-insertion HMM-annotated SV ORF report TSV.")
    p.add_argument("--out-audit", required=True, help="Output clustered discovery audit TSV.")
    p.add_argument("--out-promoted", required=True, help="Output promotion-ready LocusRecord catalog TSV.")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_arg_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")

    ref_index = RepeatIndex.from_file(args.ref_rmsk, fmt=args.ref_rmsk_format)
    catalog: List[LocusRecord] = load_locus_catalog(args.catalog) if args.catalog else []

    candidates: List[CandidateDiscovery] = []
    sv_insertions: List[SVInsertionRecord] = []

    if args.hprc_mei_bed:
        mei_cands = parse_hprc_mei_bed(
            args.hprc_mei_bed,
            min_herv_ins_bp=args.min_ins_bp,
            min_line1_ins_bp=args.min_line1_ins_bp,
        )
        LOG.info("Loaded %d candidate haplotype observations from HPRC MEI BED.", len(mei_cands))
        candidates.extend(mei_cands)

    if args.sv_vcf:
        vcf_ins = extract_vcf_insertion_alleles(
            args.sv_vcf,
            min_ins_bp=args.min_ins_bp,
            max_ins_bp=args.max_ins_bp,
        )
        LOG.info("Extracted %d qualifying SV insertion alleles from VCF.", len(vcf_ins))
        sv_insertions.extend(vcf_ins)

    if args.paf:
        if not args.assembly_fasta:
            raise ValueError("--paf requires --assembly-fasta")
        with open_text_maybe_gzip(args.paf) as fh:
            hits = parse_paf_lines(fh)
        paf_ins = extract_paf_insertions(
            args.haplotype_id,
            hits,
            args.assembly_fasta,
            min_ins_bp=args.min_ins_bp,
            max_ins_bp=args.max_ins_bp,
            min_mapq=args.min_mapq,
        )
        LOG.info("Extracted %d qualifying PAF insertions from %s.", len(paf_ins), args.haplotype_id)
        sv_insertions.extend(paf_ins)

    if args.haplotypes_tsv:
        for row in read_tsv(args.haplotypes_tsv):
            hap_id = (row.get("haplotype_id") or "").strip()
            paf_p = (row.get("paf") or "").strip()
            fa_p = (row.get("assembly_fasta") or "").strip()
            if not hap_id or not paf_p or not fa_p:
                continue
            with open_text_maybe_gzip(paf_p) as fh:
                hits = parse_paf_lines(fh)
            sv_insertions.extend(
                extract_paf_insertions(
                    hap_id,
                    hits,
                    fa_p,
                    min_ins_bp=args.min_ins_bp,
                    max_ins_bp=args.max_ins_bp,
                    min_mapq=args.min_mapq,
                )
            )

    annotated: List[AnnotatedSVInsertion] = []
    if sv_insertions:
        annotated = annotate_sv_insertions(
            sv_insertions,
            hmm_db=args.hmm_db,
            domtblout_path=args.domtblout,
            ref_repeat_index=ref_index,
            min_orf_aa=args.min_orf_aa,
            max_ievalue=args.max_ievalue,
            cpus=args.cpus,
            out_orf_fasta=args.out_orf_fasta,
        )
        LOG.info("Annotated %d coding-retroelement SV insertions via Pfam HMM.", len(annotated))
        candidates.extend(annotated_insertions_to_candidates(annotated))

    if args.out_sv_orfs:
        atomic_write_tsv(
            args.out_sv_orfs,
            [a.to_report_row() for a in annotated],
            SV_ORF_REPORT_COLUMNS,
        )

    clusters: List[ClusteredDiscovery] = cluster_and_classify_discoveries(
        candidates,
        ref_index,
        catalog=catalog,
        ref_build=args.ref_build,
        cluster_slop=args.cluster_slop,
    )
    n_audit, n_promoted = write_discovery_outputs(
        clusters,
        args.out_audit,
        args.out_promoted,
        min_support_haps=args.min_support_haps,
    )
    by_cls = Counter(c.classification for c in clusters)
    by_tax = Counter(c.element_class for c in clusters)
    print(
        f"SV-ORF discovery complete: {n_audit} clustered loci -> {args.out_audit}, "
        f"{n_promoted} promoted -> {args.out_promoted} | "
        f"classes={dict(by_cls)} | taxonomy={dict(by_tax)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
