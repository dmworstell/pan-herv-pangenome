"""RepeatMasker-aware flank anchor generation and pure-Python FASTA access.

Refactors the HML-2 ``clean_anchor()`` algorithm to replace ``type2_KCON.fa``
homology screening with a generalized ``RepeatIndex`` (RepeatMasker ``.out``,
UCSC ``rmsk.txt.gz``, or BED). Builds ONE batched multi-FASTA containing 5'
and 3' flank anchors across configurable flank tiers (e.g. 5000, 12000, 25000 bp)
plus an anchor metadata TSV so an entire catalog can be mapped against each
haplotype assembly in a single minimap2 pass.
"""
from __future__ import annotations

import argparse
import gzip
import logging
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

from pan_herv.extraction.repeat_mask import (
    RepeatIndex,
    build_target_mask_predicate,
)
from pan_herv.schema import (
    LocusRecord,
    atomic_write_tsv,
    load_locus_catalog,
)

try:  # Optional acceleration; pure-Python .fai / in-memory reader is always available.
    import pysam as _pysam  # type: ignore
except ImportError:  # pragma: no cover
    _pysam = None

LOG = logging.getLogger(__name__)

_REVCOMP_TABLE = str.maketrans(
    "ACGTURYKMSWBDHVNacgturykmswbdhvn",
    "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn",
)

ANCHOR_METADATA_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "flank_tier",
    "a5_start",
    "a5_end",
    "a3_start",
    "a3_end",
    "ref_gap",
    "chrom",
    "ref_build",
    "expected_strand",
    "a5_name",
    "a3_name",
    "locus_start",
    "locus_end",
    "ref_state",
    "anchor_status",
)


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence (IUPAC-aware)."""
    return seq.translate(_REVCOMP_TABLE)[::-1]


def make_anchor_name(locus_id: str, flank_tier: int, side: str) -> str:
    """Construct a whitespace-free FASTA query name for a locus anchor."""
    clean_id = locus_id.strip().replace(" ", "_")
    return f"{clean_id}|tier={int(flank_tier)}|side={side}"


def parse_anchor_name(qname: str) -> Tuple[str, int, str]:
    """Parse ``make_anchor_name`` back into ``(locus_id, flank_tier, side)``."""
    parts = qname.rsplit("|", 2)
    if len(parts) != 3 or not parts[1].startswith("tier=") or not parts[2].startswith("side="):
        raise ValueError(f"Unrecognized anchor name format: {qname!r}")
    locus_id = parts[0]
    tier = int(parts[1].split("=", 1)[1])
    side = parts[2].split("=", 1)[1]
    return (locus_id, tier, side)


@dataclass(frozen=True)
class _FaiEntry:
    name: str
    length: int
    offset: int
    line_bases: int
    line_width: int


def write_fai(fasta_path: Path | str, fai_path: Optional[Path | str] = None) -> Path:
    """Create a standard 5-column samtools-compatible ``.fai`` index in pure Python."""
    fa = Path(fasta_path)
    out_fai = Path(fai_path) if fai_path is not None else Path(str(fa) + ".fai")
    entries: List[_FaiEntry] = []

    with fa.open("rb") as handle:
        name: Optional[str] = None
        offset = 0
        seq_len = 0
        line_bases: Optional[int] = None
        line_width: Optional[int] = None
        last_short_seen = False

        while True:
            raw = handle.readline()
            if not raw:
                break
            if raw.startswith(b">"):
                if name is not None:
                    entries.append(
                        _FaiEntry(
                            name=name,
                            length=seq_len,
                            offset=offset,
                            line_bases=line_bases or seq_len or 1,
                            line_width=line_width or (line_bases or seq_len or 1) + 1,
                        )
                    )
                header = raw[1:].decode("utf-8", errors="replace").strip()
                name = header.split()[0] if header else ""
                offset = handle.tell()
                seq_len = 0
                line_bases = None
                line_width = None
                last_short_seen = False
            elif name is not None:
                stripped = raw.rstrip(b"\r\n")
                if not stripped:
                    continue
                if last_short_seen:
                    raise ValueError(
                        f"Non-uniform FASTA line lengths in {fa} for record {name!r}; "
                        "cannot generate valid .fai index"
                    )
                cur_bases = len(stripped)
                cur_width = len(raw)
                if line_bases is None:
                    line_bases = cur_bases
                    line_width = cur_width
                elif cur_bases < line_bases:
                    last_short_seen = True
                elif cur_bases != line_bases or cur_width != line_width:
                    raise ValueError(
                        f"Inconsistent FASTA line lengths in {fa} for record {name!r}"
                    )
                seq_len += cur_bases

        if name is not None:
            entries.append(
                _FaiEntry(
                    name=name,
                    length=seq_len,
                    offset=offset,
                    line_bases=line_bases or seq_len or 1,
                    line_width=line_width or (line_bases or seq_len or 1) + 1,
                )
            )

    out_fai.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{out_fai.name}.", suffix=".tmp", dir=str(out_fai.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            for e in entries:
                fh.write(f"{e.name}\t{e.length}\t{e.offset}\t{e.line_bases}\t{e.line_width}\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, out_fai)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise
    return out_fai


class FastaReader:
    """Pure-Python FASTA reader with ``.fai`` random access, in-memory fallback, and optional pysam.

    Access order:
      1. If ``use_pysam=True`` and ``pysam`` is installed and an index exists (or can be used),
         uses ``pysam.FastaFile``.
      2. If an uncompressed FASTA has a companion ``.fai`` file, uses pure-Python byte-offset
         random access (zero full-genome memory footprint).
      3. Otherwise loads sequences (plain or gzipped) into memory.
    """

    def __init__(self, path: Path | str, *, use_pysam: bool = True) -> None:
        self.path = Path(path)
        self._pysam_fa = None
        self._fai: Dict[str, _FaiEntry] = {}
        self._fh = None
        self._seqs: Dict[str, str] = {}
        self._order: List[str] = []
        self._mode = "memory"

        is_gzip = self._is_gzip_file(self.path)
        fai_path = Path(str(self.path) + ".fai")

        if use_pysam and _pysam is not None and (fai_path.exists() or not is_gzip):
            try:
                self._pysam_fa = _pysam.FastaFile(str(self.path))
                self._order = list(self._pysam_fa.references)
                self._mode = "pysam"
                return
            except Exception as exc:  # pragma: no cover
                LOG.debug("pysam.FastaFile fallback to pure Python for %s: %s", self.path, exc)
                self._pysam_fa = None

        if not is_gzip and fai_path.exists():
            self._load_fai(fai_path)
            self._fh = self.path.open("rb")
            self._mode = "fai"
            return

        self._load_in_memory(is_gzip)
        self._mode = "memory"

    @staticmethod
    def _is_gzip_file(path: Path) -> bool:
        with path.open("rb") as fh:
            return fh.read(2) == b"\x1f\x8b"

    def _load_fai(self, fai_path: Path) -> None:
        with fai_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                cols = line.split("\t")
                if len(cols) < 5:
                    continue
                entry = _FaiEntry(
                    name=cols[0],
                    length=int(cols[1]),
                    offset=int(cols[2]),
                    line_bases=int(cols[3]),
                    line_width=int(cols[4]),
                )
                self._fai[entry.name] = entry
                self._order.append(entry.name)

    def _load_in_memory(self, is_gzip: bool) -> None:
        opener = gzip.open if is_gzip else open
        name: Optional[str] = None
        chunks: List[str] = []
        with opener(self.path, "rt", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if name is not None:
                        self._seqs[name] = "".join(chunks)
                    header = line[1:].strip()
                    name = header.split()[0] if header else ""
                    self._order.append(name)
                    chunks = []
                else:
                    chunks.append(line)
            if name is not None:
                self._seqs[name] = "".join(chunks)

    @property
    def mode(self) -> str:
        return self._mode

    @property
    def references(self) -> List[str]:
        return list(self._order)

    def has_chrom(self, chrom: str) -> bool:
        if self._mode == "pysam":
            return chrom in set(self._order)
        if self._mode == "fai":
            return chrom in self._fai
        return chrom in self._seqs

    def get_length(self, chrom: str) -> int:
        if self._mode == "pysam":
            return int(self._pysam_fa.get_reference_length(chrom))
        if self._mode == "fai":
            return self._fai[chrom].length
        return len(self._seqs[chrom])

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Fetch 0-based half-open slice ``[start, end)`` from ``chrom``."""
        length = self.get_length(chrom)
        s = max(0, int(start))
        e = min(length, int(end))
        if e <= s:
            return ""
        if self._mode == "pysam":
            return str(self._pysam_fa.fetch(chrom, s, e))
        if self._mode == "fai":
            entry = self._fai[chrom]
            byte_start = (
                entry.offset
                + (s // entry.line_bases) * entry.line_width
                + (s % entry.line_bases)
            )
            last_idx = e - 1
            byte_end = (
                entry.offset
                + (last_idx // entry.line_bases) * entry.line_width
                + (last_idx % entry.line_bases)
                + 1
            )
            assert self._fh is not None
            self._fh.seek(byte_start)
            raw = self._fh.read(byte_end - byte_start)
            return raw.replace(b"\r", b"").replace(b"\n", b"").decode("ascii", errors="replace")
        return self._seqs[chrom][s:e]

    def close(self) -> None:
        if self._pysam_fa is not None:
            self._pysam_fa.close()
            self._pysam_fa = None
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    def __enter__(self) -> FastaReader:
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close()


def clean_anchor(
    repeat_index: Optional[RepeatIndex],
    chrom: str,
    inner_edge: int,
    side: str,
    flank_len: int,
    chrom_len: int,
    *,
    target_rep_names: Optional[Iterable[str]] = None,
    target_family: Optional[str] = None,
    max_walk: int = 40000,
    min_gap_anchor: int = 3500,
    buffer_bp: int = 200,
    min_repeat_len: int = 200,
    mask_all_ltr_erv: bool = True,
) -> Tuple[int, int]:
    """Return ``(start, end)`` for a RepeatMasker-screened unique flank anchor.

    Replaces HML-2's ``kcon_ref`` minimap2 screen with O(log N) RepeatIndex
    queries, walking outward past target-family repeats and ERV/LTR blocks while
    respecting ``min_gap_anchor`` (default 3500 bp) so separate adjacent elements
    are anchored between rather than swallowed.
    """
    if side not in {"5p", "3p"}:
        raise ValueError(f"side must be '5p' or '3p', got {side!r}")
    if chrom_len <= 0 or flank_len <= 0:
        return (0, 0)
    clamped = max(0, min(chrom_len, inner_edge))
    if repeat_index is None:
        if side == "5p":
            return (max(0, clamped - flank_len), clamped)
        return (clamped, min(chrom_len, clamped + flank_len))

    predicate = build_target_mask_predicate(
        target_rep_names=target_rep_names,
        target_family=target_family,
        mask_all_ltr_erv=mask_all_ltr_erv,
    )
    return repeat_index.find_non_repeat_anchor(
        chrom=chrom,
        inner_edge=clamped,
        side=side,
        flank_len=flank_len,
        chrom_len=chrom_len,
        predicate=predicate,
        max_walk=max_walk,
        min_gap_anchor=min_gap_anchor,
        buffer_bp=buffer_bp,
        min_repeat_len=min_repeat_len,
    )


def _atomic_write_fasta(path: Path | str, records: Iterable[Tuple[str, str]], wrap: int = 80) -> int:
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{out_path.name}.",
        suffix=".tmp",
        dir=str(out_path.parent),
    )
    count = 0
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            for header, seq in records:
                fh.write(f">{header}\n")
                if wrap > 0:
                    for idx in range(0, len(seq), wrap):
                        fh.write(seq[idx : idx + wrap] + "\n")
                else:
                    fh.write(seq + "\n")
                count += 1
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, out_path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise
    return count


def _target_rep_names_for_locus(locus: LocusRecord) -> List[str]:
    names: List[str] = []
    for field_val in (locus.ltr_rmsk_names, locus.int_rmsk_names):
        if field_val:
            names.extend(tok.strip() for tok in field_val.split(";") if tok.strip())
    return names


def build_batch_anchors(
    loci: Union[Path, str, Sequence[LocusRecord]],
    ref_fasta: Union[Path, str, FastaReader],
    repeat_index: Optional[RepeatIndex],
    out_fasta: Path | str,
    out_meta: Path | str,
    *,
    flank_tiers: Sequence[int] = (5000, 12000, 25000),
    inner_buffer: int = 500,
    min_gap_anchor: int = 3500,
    max_walk: int = 40000,
    buffer_bp: int = 200,
    min_repeat_len: int = 200,
    mask_all_ltr_erv: bool = True,
    ref_build_filter: Optional[str] = None,
    use_pysam: bool = True,
) -> Tuple[int, int]:
    """Generate one batched anchor multi-FASTA and anchor metadata TSV for all loci.

    Returns ``(num_fasta_records, num_meta_rows)``.
    """
    catalog = (
        load_locus_catalog(loci)
        if isinstance(loci, (Path, str))
        else list(loci)
    )
    if ref_build_filter:
        catalog = [rec for rec in catalog if rec.ref_build == ref_build_filter]

    tiers = sorted({int(t) for t in flank_tiers if int(t) > 0})
    if not tiers:
        raise ValueError("flank_tiers must contain at least one positive integer")

    own_reader = not isinstance(ref_fasta, FastaReader)
    reader = FastaReader(ref_fasta, use_pysam=use_pysam) if own_reader else ref_fasta

    fasta_records: List[Tuple[str, str]] = []
    meta_rows: List[Dict[str, object]] = []

    try:
        for locus in catalog:
            locus.validate()
            if not reader.has_chrom(locus.chrom):
                LOG.warning(
                    "Locus %s chrom %s not found in reference FASTA",
                    locus.locus_id,
                    locus.chrom,
                )
                for tier in tiers:
                    meta_rows.append(
                        {
                            "locus_id": locus.locus_id,
                            "flank_tier": tier,
                            "a5_start": 0,
                            "a5_end": 0,
                            "a3_start": 0,
                            "a3_end": 0,
                            "ref_gap": 0,
                            "chrom": locus.chrom,
                            "ref_build": locus.ref_build,
                            "expected_strand": locus.strand,
                            "a5_name": make_anchor_name(locus.locus_id, tier, "5p"),
                            "a3_name": make_anchor_name(locus.locus_id, tier, "3p"),
                            "locus_start": locus.start,
                            "locus_end": locus.end,
                            "ref_state": locus.ref_state,
                            "anchor_status": "FAIL_chrom_not_in_ref",
                        }
                    )
                continue

            chrom_len = reader.get_length(locus.chrom)
            target_names = _target_rep_names_for_locus(locus)
            inner_5p = max(0, locus.start - inner_buffer)
            inner_3p = min(chrom_len, locus.end + inner_buffer)

            for tier in tiers:
                a5s, a5e = clean_anchor(
                    repeat_index,
                    locus.chrom,
                    inner_5p,
                    "5p",
                    tier,
                    chrom_len,
                    target_rep_names=target_names,
                    target_family=locus.family or locus.subfamily,
                    max_walk=max_walk,
                    min_gap_anchor=min_gap_anchor,
                    buffer_bp=buffer_bp,
                    min_repeat_len=min_repeat_len,
                    mask_all_ltr_erv=mask_all_ltr_erv,
                )
                a3s, a3e = clean_anchor(
                    repeat_index,
                    locus.chrom,
                    inner_3p,
                    "3p",
                    tier,
                    chrom_len,
                    target_rep_names=target_names,
                    target_family=locus.family or locus.subfamily,
                    max_walk=max_walk,
                    min_gap_anchor=min_gap_anchor,
                    buffer_bp=buffer_bp,
                    min_repeat_len=min_repeat_len,
                    mask_all_ltr_erv=mask_all_ltr_erv,
                )
                ref_gap = a3s - a5e
                a5_name = make_anchor_name(locus.locus_id, tier, "5p")
                a3_name = make_anchor_name(locus.locus_id, tier, "3p")

                seq5 = reader.fetch(locus.chrom, a5s, a5e) if a5e > a5s else ""
                seq3 = reader.fetch(locus.chrom, a3s, a3e) if a3e > a3s else ""

                if seq5 and seq3:
                    anchor_status = "OK"
                    fasta_records.append(
                        (f"{a5_name} {locus.chrom}:{a5s}-{a5e}", seq5)
                    )
                    fasta_records.append(
                        (f"{a3_name} {locus.chrom}:{a3s}-{a3e}", seq3)
                    )
                else:
                    anchor_status = "FAIL_empty_anchor"
                    if seq5:
                        fasta_records.append(
                            (f"{a5_name} {locus.chrom}:{a5s}-{a5e}", seq5)
                        )
                    if seq3:
                        fasta_records.append(
                            (f"{a3_name} {locus.chrom}:{a3s}-{a3e}", seq3)
                        )

                meta_rows.append(
                    {
                        "locus_id": locus.locus_id,
                        "flank_tier": tier,
                        "a5_start": a5s,
                        "a5_end": a5e,
                        "a3_start": a3s,
                        "a3_end": a3e,
                        "ref_gap": ref_gap,
                        "chrom": locus.chrom,
                        "ref_build": locus.ref_build,
                        "expected_strand": locus.strand,
                        "a5_name": a5_name,
                        "a3_name": a3_name,
                        "locus_start": locus.start,
                        "locus_end": locus.end,
                        "ref_state": locus.ref_state,
                        "anchor_status": anchor_status,
                    }
                )
    finally:
        if own_reader:
            reader.close()

    n_fasta = _atomic_write_fasta(out_fasta, fasta_records)
    n_meta = atomic_write_tsv(out_meta, meta_rows, ANCHOR_METADATA_COLUMNS)
    return (n_fasta, n_meta)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point to build batched flank anchors for a locus catalog."""
    ap = argparse.ArgumentParser(
        description="Generate a single batched multi-FASTA of RepeatMasker-screened 5'/3' flank anchors."
    )
    ap.add_argument("--catalog", required=True, help="Path to loci_catalog.tsv")
    ap.add_argument("--ref", required=True, help="Reference genome FASTA (optionally with .fai)")
    ap.add_argument(
        "--rmsk",
        default="",
        help="Optional RepeatMasker .out/.out.gz, UCSC rmsk.txt.gz, or BED for repeat-free anchor walking",
    )
    ap.add_argument(
        "--rmsk-format",
        default="auto",
        choices=("auto", "rmsk_out", "ucsc_rmsk", "bed"),
        help="RepeatMasker file format (default: auto)",
    )
    ap.add_argument("--out-fasta", required=True, help="Output batched anchor multi-FASTA")
    ap.add_argument("--out-meta", required=True, help="Output anchor metadata TSV")
    ap.add_argument("--flanks", default="5000,12000,25000", help="Comma-separated flank tiers in bp")
    ap.add_argument("--inner", type=int, default=500, help="Inner hold-off buffer in bp (default: 500)")
    ap.add_argument(
        "--min-gap-anchor",
        type=int,
        default=3500,
        help="Minimum unique gap to anchor between adjacent elements (default: 3500)",
    )
    ap.add_argument("--max-walk", type=int, default=40000, help="Maximum outward anchor walk in bp")
    ap.add_argument("--ref-build", default="", help="Optional ref_build filter (GRCh38 or CHM13)")
    args = ap.parse_args(argv)

    flank_tiers = [int(tok.strip()) for tok in args.flanks.split(",") if tok.strip()]
    catalog = load_locus_catalog(args.catalog)
    if args.ref_build:
        catalog = [r for r in catalog if r.ref_build == args.ref_build]
    needed_chroms = {r.chrom for r in catalog}

    repeat_index = (
        RepeatIndex.from_file(args.rmsk, fmt=args.rmsk_format, chroms=needed_chroms)
        if args.rmsk
        else None
    )
    n_fa, n_meta = build_batch_anchors(
        loci=catalog,
        ref_fasta=args.ref,
        repeat_index=repeat_index,
        out_fasta=args.out_fasta,
        out_meta=args.out_meta,
        flank_tiers=flank_tiers,
        inner_buffer=args.inner,
        min_gap_anchor=args.min_gap_anchor,
        max_walk=args.max_walk,
    )
    print(f"Wrote {n_fa} anchor FASTA records to {args.out_fasta} and {n_meta} metadata rows to {args.out_meta}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
