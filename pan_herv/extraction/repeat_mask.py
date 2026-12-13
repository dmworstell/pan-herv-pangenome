"""RepeatMasker / UCSC rmsk / BED parsing, taxonomy helpers, and bisect indexing.

Supports pure-Python, gzip-transparent parsing of:
  * Standard 15-column RepeatMasker ``.out`` / ``.out.gz`` alignment files
    (converts 1-based inclusive coordinates to 0-based half-open and normalizes
    strand ``C`` -> ``-``).
  * UCSC ``rmsk.txt`` / ``rmsk.txt.gz`` tables (already 0-based half-open).
  * BED4 / BED6+ interval files (already 0-based half-open).

Provides an exact O(log N + k) bisect-backed ``RepeatIndex`` using parallel
``starts`` and ``prefix_max_end`` arrays (Python 3.9 compatible) plus RepeatMasker
classification helpers separating LTR components, ERV internals, HERVs
(Retroviridae), Metaviridae (Ty3/gypsy), and nested mobile elements (LINE/L1,
SINE/Alu, Retroposon/SVA).
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import logging
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterable, Iterator, List, Optional, Sequence, Set, TextIO, Tuple

from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_LTR,
    atomic_write_tsv,
)

LOG = logging.getLogger(__name__)

# Patterns for identifying LTR vs ERV-internal repeat names (Dfam / Repbase).
_INTERNAL_SUFFIX_RE = re.compile(r"(-int|_int|I-int|_I-int|_I|-I)$", re.IGNORECASE)
_INTERNAL_HERV_I_RE = re.compile(r"^(HERV|ERV)[A-Z0-9_-]*I$", re.IGNORECASE)
_EXPLICIT_LTR_SUBSTR_RE = re.compile(r"(_LTR|-LTR)", re.IGNORECASE)
_LTR_PREFIX_RE = re.compile(r"^(LTR|MLT|THE1|MST|MER|ORSL|HAKOLTR)", re.IGNORECASE)
_INTERNAL_PREFIX_RE = re.compile(
    r"^(HERV|ERV|HUERS|HARLEQUIN|PRIMA|PABL|HRES|LOR1I|HAKOERV|GYPSY|TY3|METAVIR|DIRS|COPIA)",
    re.IGNORECASE,
)

# Known RepeatMasker families under LTR class.
_HERV_FAMILIES = frozenset({
    "ERV1",
    "ERVK",
    "ERVL",
    "ERVL-MALR",
    "ERV",
    "ENDOGENOUS_RETROVIRUS",
})
_METAVIRIDAE_FAMILIES = frozenset({
    "GYPSY",
    "TY3",
    "TY3-GYPSY",
    "METAVIRIDAE",
    "METAVIRUS",
})
_OTHER_LTR_FAMILIES = frozenset({
    "LTR",
    "COPIA",
    "PAO",
    "BEL",
    "DIRS",
    "NGARO",
    "BHIKHARI",
    "ERV4",
})

# High-value HERV / LTR-retrotransposon family mappings from RepeatMasker names.
_SUBFAMILY_RULES: Tuple[Tuple[re.Pattern, str, str, str], ...] = (
    # (regex on rep_name, family, subfamily, retroviral_class)
    (re.compile(r"^(LTR5_Hs|LTR5A|LTR5B|LTR5|HERVK-int|HERVK)$", re.IGNORECASE), "HERV-K", "HML-2", "Class_II"),
    (re.compile(r"^(HERVK14(-int)?|HERVK14B3|LTR14A|LTR14B|LTR14AB1-int|LTR14D)$", re.IGNORECASE), "HERV-K", "HML-1", "Class_II"),
    (re.compile(r"^(HERVK9(-int)?|HERVK9B|MER9(a[123]|B)?)$", re.IGNORECASE), "HERV-K", "HML-3", "Class_II"),
    (re.compile(r"^(HERVK13(-int)?|LTR13(_v|A)?)$", re.IGNORECASE), "HERV-K", "HML-4", "Class_II"),
    (re.compile(r"^(HERVK22(-int)?|LTR22([ABCE]|B[12]|C[02])?)$", re.IGNORECASE), "HERV-K", "HML-5", "Class_II"),
    (re.compile(r"^(HERVK3(-int)?|LTR3([AB]|B_v)?)$", re.IGNORECASE), "HERV-K", "HML-6", "Class_II"),
    (re.compile(r"^(HERVK11D(-int)?|MER11D)$", re.IGNORECASE), "HERV-K", "HML-7", "Class_II"),
    (re.compile(r"^(HERVK11(-int)?|MER11[ABC])$", re.IGNORECASE), "HERV-K", "HML-8", "Class_II"),
    (re.compile(r"^(HERVK14C(-int)?|LTR14C)$", re.IGNORECASE), "HERV-K", "HML-9", "Class_II"),
    (re.compile(r"^(HERVKC4(-int)?|HERVK14_C4|LTR14)$", re.IGNORECASE), "HERV-K", "HML-10", "Class_II"),
    (re.compile(r"^(hakoERV-int|hakoLTR)$", re.IGNORECASE), "HERV-K", "HakoERV", "Class_II"),
    (re.compile(r"^(LTR5|HERVK)", re.IGNORECASE), "HERV-K", "HERVK", "Class_II"),
    (re.compile(r"^(LTR17|HERV17|HERVW|ERVW)", re.IGNORECASE), "HERV-W", "HERVW", "Class_I"),
    (re.compile(r"^(LTR7|HERVH)", re.IGNORECASE), "HERV-H", "HERVH", "Class_I"),
    (re.compile(r"^(LTR2|HERVE)", re.IGNORECASE), "HERV-E", "HERVE", "Class_I"),
    (re.compile(r"^(LTR12|HERV9)", re.IGNORECASE), "HERV-9", "HERV9", "Class_I"),
    (re.compile(r"^(HERV-?Fc|ERVFc)", re.IGNORECASE), "HERV-Fc", "HERV-Fc", "Class_I"),
    (re.compile(r"^(HERV3|ERV3|HERV-R)", re.IGNORECASE), "HERV-R", "HERV3", "Class_I"),
    (re.compile(r"^(MER41|MER52|MER4|MER61|MER65|MER66|MER70|MER83|MER101|HARLEQUIN|PRIMA|PABL|HUERS)", re.IGNORECASE), "HERV-ClassI", "MER_ERV1", "Class_I"),
    (re.compile(r"^(HERVL|ERVL|MLT2)", re.IGNORECASE), "HERV-L", "HERVL", "Class_III"),
    (re.compile(r"^(MLT1|THE1|MST)", re.IGNORECASE), "MaLR", "ERVL-MaLR", "Class_III"),
    (re.compile(r"^(GYPSY|TY3|METAVIR|PNMA|PEG10|RTL|SIRH|ARC)", re.IGNORECASE), "Gypsy_Metaviridae", "Ty3_Gypsy", "Ty3_Gypsy_Metaviridae"),
)

_HERVW_INTERNAL_RE = re.compile(r"^(HERV17-int|HERVW(-int)?|ERVW(-int)?)$", re.IGNORECASE)
_HERVW_LTR_RE = re.compile(r"^(LTR17|HERV17.*LTR|HERVW.*LTR)", re.IGNORECASE)

REPEAT_TSV_COLUMNS: Tuple[str, ...] = (
    "chrom",
    "start",
    "end",
    "strand",
    "rep_name",
    "rep_class",
    "rep_family",
    "component_type",
    "element_class",
    "nested_te_class",
    "sw_score",
    "div_pct",
    "rmsk_id",
)


@dataclass(frozen=True)
class RepeatRecord:
    """Single 0-based half-open repeat annotation."""

    chrom: str
    start: int
    end: int
    strand: str
    rep_name: str
    rep_class: str
    rep_family: str
    sw_score: int = 0
    div_pct: float = 0.0
    rmsk_id: str = ""

    @property
    def length(self) -> int:
        return max(0, self.end - self.start)


def normalize_strand(raw: str) -> str:
    """Normalize RepeatMasker / BED strand strings ('C' -> '-')."""
    s = (raw or "").strip()
    if s in {"+", "-"}:
        return s
    if s.upper() == "C":
        return "-"
    return "."


def _strip_qmark(value: str) -> str:
    return (value or "").strip().rstrip("?")


def open_text_maybe_gzip(path: Path | str) -> TextIO:
    """Open a plain-text or gzip-compressed file transparently."""
    p = Path(path)
    with p.open("rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, mode="rt", encoding="utf-8", errors="replace")
    return p.open(mode="r", encoding="utf-8", errors="replace")


def _split_class_family(raw_class_family: str) -> Tuple[str, str]:
    raw = (raw_class_family or "").strip()
    if not raw:
        return ("", "")
    if "/" in raw:
        rep_class, rep_family = raw.split("/", 1)
        return (rep_class.strip(), rep_family.strip())
    return (raw, raw)


def infer_class_family_from_name(rep_name: str) -> Tuple[str, str]:
    """Infer RepeatMasker (rep_class, rep_family) from rep_name when BED lacks them."""
    name = (rep_name or "").strip()
    upper = name.upper()
    if not upper:
        return ("Unknown", "Unknown")
    if upper.startswith(("ALU", "MIR", "FLAM", "FRAM")):
        return ("SINE", "Alu" if upper.startswith(("ALU", "FLAM", "FRAM")) else "MIR")
    if upper.startswith(("L1", "HAL1")):
        return ("LINE", "L1")
    if upper.startswith(("L2", "CR1", "RTE")):
        return ("LINE", upper[:2] if upper.startswith("L2") else "CR1")
    if upper.startswith("SVA"):
        return ("Retroposon", "SVA")
    if upper.startswith(("GYPSY", "TY3", "METAVIR", "PNMA", "PEG10", "RTL", "SIRH")):
        return ("LTR", "Gypsy")
    if upper.startswith(("LTR5", "HERVK", "LTR3", "LTR13", "LTR14", "LTR22", "MER9", "MER11", "HAKOERV", "HAKOLTR")):
        return ("LTR", "ERVK")
    if upper.startswith(("HERVL", "ERVL", "MLT2")):
        return ("LTR", "ERVL")
    if upper.startswith(("MLT1", "THE1", "MST")):
        return ("LTR", "ERVL-MaLR")
    if upper.startswith(("LTR", "HERV", "ERV", "MER4", "MER41", "MER52", "MER61", "MER65", "MER66", "MER70", "MER83", "MER101", "HARLEQUIN", "PRIMA", "PABL", "HUERS")):
        return ("LTR", "ERV1")
    if upper.startswith(("MER", "CHARLIE", "TIGGER", "MARINER", "HAT")):
        return ("DNA", "DNA")
    return ("Unknown", "Unknown")


def classify_element_class(rec: RepeatRecord) -> Optional[str]:
    """Classify a repeat as HERV_Retroviridae, LTR_Retrotransposon_Metaviridae, Other_LTR_Retroelement, or None."""
    rclass = _strip_qmark(rec.rep_class).upper()
    rfam = _strip_qmark(rec.rep_family).upper()
    rname = (rec.rep_name or "").strip().upper()

    if rfam in _METAVIRIDAE_FAMILIES or rname.startswith(("GYPSY", "TY3", "METAVIR")):
        return ELEMENT_CLASS_METAVIRIDAE
    if rfam in _HERV_FAMILIES or rfam.startswith("ERV"):
        return ELEMENT_CLASS_HERV
    if rclass == "LTR":
        if rfam in _OTHER_LTR_FAMILIES or rfam:
            return ELEMENT_CLASS_OTHER_LTR
        return ELEMENT_CLASS_OTHER_LTR
    if rclass in {"UNKNOWN", "UNSPECIFIED"} or not rclass:
        inferred_class, inferred_fam = infer_class_family_from_name(rec.rep_name)
        if inferred_class == "LTR":
            if inferred_fam.upper() in _METAVIRIDAE_FAMILIES:
                return ELEMENT_CLASS_METAVIRIDAE
            if inferred_fam.upper() in _HERV_FAMILIES:
                return ELEMENT_CLASS_HERV
            return ELEMENT_CLASS_OTHER_LTR
    return None


def is_erv_or_ltr_retroelement(rec: RepeatRecord) -> bool:
    """Return True if the record belongs to HERVs or LTR retrotransposons."""
    return classify_element_class(rec) is not None


def is_erv_internal(rec: RepeatRecord) -> bool:
    """Return True if the record is an ERV / LTR-retrotransposon internal body."""
    if not is_erv_or_ltr_retroelement(rec):
        return False
    name = (rec.rep_name or "").strip()
    if not name:
        return False
    if _INTERNAL_SUFFIX_RE.search(name):
        return True
    if _EXPLICIT_LTR_SUBSTR_RE.search(name):
        return False
    if _LTR_PREFIX_RE.match(name):
        return False
    if _INTERNAL_HERV_I_RE.match(name):
        return True
    if _INTERNAL_PREFIX_RE.match(name):
        return True
    return False


def is_ltr_component(rec: RepeatRecord) -> bool:
    """Return True if the record is an LTR (solo or flanking terminal repeat)."""
    if not is_erv_or_ltr_retroelement(rec):
        return False
    return not is_erv_internal(rec)


def classify_component_type(rec: RepeatRecord) -> str:
    """Return 'internal', 'ltr', or 'other'."""
    if not is_erv_or_ltr_retroelement(rec):
        return "other"
    return "internal" if is_erv_internal(rec) else "ltr"


def classify_nested_te(rec: RepeatRecord) -> Optional[str]:
    """Classify non-LTR mobile elements commonly nested inside ERVs (LINE/L1, SINE/Alu, Retroposon/SVA, etc.)."""
    rclass = _strip_qmark(rec.rep_class)
    rfam = _strip_qmark(rec.rep_family)
    rclass_u = rclass.upper()
    rfam_u = rfam.upper()
    rname_u = (rec.rep_name or "").strip().upper()

    if rclass_u == "LINE" or rfam_u == "L1" or rname_u.startswith(("L1", "HAL1")):
        fam = "L1" if (rfam_u == "L1" or rname_u.startswith(("L1", "HAL1"))) else (rfam or "LINE")
        return f"LINE/{fam}"
    if rclass_u == "SINE" or rfam_u == "ALU" or rname_u.startswith(("ALU", "FLAM", "FRAM")):
        fam = "Alu" if (rfam_u == "ALU" or rname_u.startswith(("ALU", "FLAM", "FRAM"))) else (rfam or "SINE")
        return f"SINE/{fam}"
    if rclass_u == "RETROPOSON" or rfam_u == "SVA" or rname_u.startswith("SVA"):
        fam = "SVA" if (rfam_u == "SVA" or rname_u.startswith("SVA")) else (rfam or "Retroposon")
        return f"Retroposon/{fam}"
    if rclass_u == "DNA":
        return f"DNA/{rfam or 'DNA'}"
    return None


def is_nested_mobile_element(rec: RepeatRecord) -> bool:
    """Return True if record is a LINE, SINE, Retroposon/SVA, or DNA transposon."""
    return classify_nested_te(rec) is not None


def is_hervw_internal(rec: RepeatRecord) -> bool:
    """Return True if record is a HERV-W internal sequence (e.g. HERV17-int)."""
    return is_erv_internal(rec) and bool(_HERVW_INTERNAL_RE.match((rec.rep_name or "").strip()))


def is_hervw_ltr(rec: RepeatRecord) -> bool:
    """Return True if record is a HERV-W LTR (e.g. LTR17)."""
    return is_ltr_component(rec) and bool(_HERVW_LTR_RE.match((rec.rep_name or "").strip()))


def infer_retroviral_class(rep_family: str, rep_name: str = "") -> str:
    """Map RepeatMasker family/name to schema retroviral_class."""
    rfam = _strip_qmark(rep_family).upper()
    if rfam in _METAVIRIDAE_FAMILIES:
        return "Ty3_Gypsy_Metaviridae"
    if rfam == "ERV1":
        return "Class_I"
    if rfam == "ERVK":
        return "Class_II"
    if rfam in {"ERVL", "ERVL-MALR"}:
        return "Class_III"
    for pattern, _fam, _sub, rclass in _SUBFAMILY_RULES:
        if pattern.match((rep_name or "").strip()):
            return rclass
    return "Unknown"


def infer_family_subfamily(rep_name: str, rep_family: str = "") -> Tuple[str, str, str]:
    """Return (family, subfamily, retroviral_class) from a RepeatMasker name and family."""
    clean_name = (rep_name or "").strip()
    for pattern, fam, subfam, rclass in _SUBFAMILY_RULES:
        if pattern.match(clean_name):
            return (fam, subfam, rclass)
    rfam = _strip_qmark(rep_family)
    rclass = infer_retroviral_class(rfam, clean_name)
    if rfam:
        return (rfam, clean_name or rfam, rclass)
    return ("LTR_Retroelement", clean_name or "Unknown", rclass)


def parse_repeatmasker_out_lines(
    lines: Iterable[str],
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Parse standard 15-column RepeatMasker ``.out`` lines into 0-based half-open RepeatRecords."""
    for lineno, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line:
            continue
        fields = line.split()
        if len(fields) < 11:
            continue
        # Skip standard RepeatMasker 2-line header ("SW perc...", "score div...")
        if fields[0].upper() in {"SW", "SCORE"} or not fields[0].lstrip("-").isdigit():
            continue
        try:
            sw_score = int(fields[0])
            div_pct = float(fields[1])
            chrom = fields[4]
            if chroms is not None and chrom not in chroms:
                continue
            q_begin_1based = int(fields[5])
            q_end_1based = int(fields[6])
        except (ValueError, IndexError):
            LOG.debug("Skipping unparseable RepeatMasker .out line %d", lineno)
            continue

        start = q_begin_1based - 1
        end = q_end_1based
        if start < 0 or end <= start:
            LOG.debug("Skipping invalid interval at .out line %d: [%d, %d)", lineno, start, end)
            continue

        strand = normalize_strand(fields[8])
        rep_name = fields[9]
        rep_class, rep_family = _split_class_family(fields[10])
        rmsk_id = fields[14] if len(fields) >= 15 else ""
        yield RepeatRecord(
            chrom=chrom,
            start=start,
            end=end,
            strand=strand,
            rep_name=rep_name,
            rep_class=rep_class,
            rep_family=rep_family,
            sw_score=sw_score,
            div_pct=div_pct,
            rmsk_id=rmsk_id,
        )


def parse_repeatmasker_out(
    path: Path | str,
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Stream RepeatRecords from a RepeatMasker ``.out`` or ``.out.gz`` file."""
    with open_text_maybe_gzip(path) as handle:
        yield from parse_repeatmasker_out_lines(handle, chroms=chroms)


def parse_ucsc_rmsk_lines(
    lines: Iterable[str],
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Parse UCSC ``rmsk.txt`` lines (0-based half-open; col 5=chrom, 6=start, 7=end, 9=strand, 10=name, 11=class, 12=family)."""
    for lineno, raw in enumerate(lines, 1):
        line = raw.rstrip("\r\n")
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 13:
            LOG.debug("Skipping short UCSC rmsk line %d (%d cols)", lineno, len(fields))
            continue
        chrom = fields[5]
        if chroms is not None and chrom not in chroms:
            continue
        try:
            sw_score = int(fields[1]) if fields[1].lstrip("-").isdigit() else 0
            div_pct = float(fields[2]) / 10.0 if fields[2] else 0.0
            start = int(fields[6])
            end = int(fields[7])
        except ValueError:
            LOG.debug("Skipping header/invalid UCSC rmsk line %d", lineno)
            continue
        if start < 0 or end <= start:
            continue
        strand = normalize_strand(fields[9])
        rep_name = fields[10]
        rep_class = fields[11]
        rep_family = fields[12]
        rmsk_id = fields[16] if len(fields) >= 17 else ""
        yield RepeatRecord(
            chrom=chrom,
            start=start,
            end=end,
            strand=strand,
            rep_name=rep_name,
            rep_class=rep_class,
            rep_family=rep_family,
            sw_score=sw_score,
            div_pct=div_pct,
            rmsk_id=rmsk_id,
        )


def parse_ucsc_rmsk(
    path: Path | str,
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Stream RepeatRecords from a UCSC ``rmsk.txt`` or ``rmsk.txt.gz`` file."""
    with open_text_maybe_gzip(path) as handle:
        yield from parse_ucsc_rmsk_lines(handle, chroms=chroms)


def parse_bed_lines(
    lines: Iterable[str],
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Parse BED4/BED6/BED8 interval lines (0-based half-open) into RepeatRecords.

    Supports optional class/family encoding in column 4 (``name|class/family``),
    or explicit columns 7/8 (``rep_class``, ``rep_family``), falling back to
    name-based inference.
    """
    for lineno, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line or line.startswith(("#", "track ", "browser ")):
            continue
        fields = line.split("\t") if "\t" in line else line.split()
        if len(fields) < 4:
            continue
        chrom = fields[0]
        if chroms is not None and chrom not in chroms:
            continue
        try:
            start = int(fields[1])
            end = int(fields[2])
        except ValueError:
            LOG.debug("Skipping header/invalid BED line %d", lineno)
            continue
        if start < 0 or end <= start:
            continue

        raw_name = fields[3]
        rep_name = raw_name
        rep_class = ""
        rep_family = ""
        if "|" in raw_name:
            rep_name, cf = raw_name.split("|", 1)
            rep_class, rep_family = _split_class_family(cf)

        sw_score = 0
        if len(fields) >= 5:
            try:
                sw_score = int(float(fields[4]))
            except ValueError:
                sw_score = 0

        strand = normalize_strand(fields[5]) if len(fields) >= 6 else "."

        if len(fields) >= 8:
            rep_class = fields[6] or rep_class
            rep_family = fields[7] or rep_family
        elif len(fields) == 7 and fields[6]:
            c7, f7 = _split_class_family(fields[6])
            rep_class = rep_class or c7
            rep_family = rep_family or f7

        if not rep_class:
            rep_class, rep_family = infer_class_family_from_name(rep_name)

        yield RepeatRecord(
            chrom=chrom,
            start=start,
            end=end,
            strand=strand,
            rep_name=rep_name,
            rep_class=rep_class,
            rep_family=rep_family,
            sw_score=sw_score,
            div_pct=0.0,
            rmsk_id="",
        )


def parse_bed(
    path: Path | str,
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Stream RepeatRecords from a BED4/BED6/BED8 file (plain or gzipped)."""
    with open_text_maybe_gzip(path) as handle:
        yield from parse_bed_lines(handle, chroms=chroms)


def detect_repeat_format(path: Path | str) -> str:
    """Detect whether ``path`` is ``rmsk_out``, ``ucsc_rmsk``, or ``bed``."""
    name = Path(path).name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if name.endswith(".out"):
        return "rmsk_out"
    if name.endswith(".bed"):
        return "bed"
    if "rmsk" in name and (name.endswith(".txt") or name.endswith(".tsv")):
        return "ucsc_rmsk"

    # Content inspection fallback
    with open_text_maybe_gzip(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            if line.upper().startswith(("SW ", "SCORE ")):
                return "rmsk_out"
            tab_fields = line.split("\t")
            if len(tab_fields) >= 13 and tab_fields[6].isdigit() and tab_fields[7].isdigit():
                return "ucsc_rmsk"
            ws_fields = line.split()
            if (
                len(ws_fields) >= 14
                and ws_fields[0].isdigit()
                and ws_fields[5].isdigit()
                and ws_fields[6].isdigit()
                and ws_fields[8] in {"+", "-", "C"}
            ):
                return "rmsk_out"
            if len(ws_fields) >= 4 and ws_fields[1].isdigit() and ws_fields[2].isdigit():
                return "bed"
            break
    raise ValueError(f"Unable to detect repeat annotation format for {path}")


def load_repeats(
    path: Path | str,
    fmt: str = "auto",
    chroms: Optional[Set[str]] = None,
) -> Iterator[RepeatRecord]:
    """Load RepeatRecords from RepeatMasker .out, UCSC rmsk.txt, or BED (plain or gzip)."""
    resolved = detect_repeat_format(path) if fmt == "auto" else fmt
    if resolved == "rmsk_out":
        yield from parse_repeatmasker_out(path, chroms=chroms)
    elif resolved == "ucsc_rmsk":
        yield from parse_ucsc_rmsk(path, chroms=chroms)
    elif resolved == "bed":
        yield from parse_bed(path, chroms=chroms)
    else:
        raise ValueError(f"Unsupported repeat format: {resolved!r}")


class RepeatIndex:
    """Bisect-indexed interval store for fast overlap and anchor-walking queries.

    Uses per-chromosome sorted records paired with parallel ``starts`` and
    ``prefix_max_end`` lists so interval queries run in O(log N + k) purely
    with Python 3.9 ``bisect_left`` / ``bisect_right``.
    """

    def __init__(self, by_chrom: Optional[Dict[str, List[RepeatRecord]]] = None) -> None:
        self._records: Dict[str, List[RepeatRecord]] = {}
        self._starts: Dict[str, List[int]] = {}
        self._prefix_max_end: Dict[str, List[int]] = {}
        self._total = 0

        if by_chrom:
            for chrom, recs in by_chrom.items():
                sorted_recs = sorted(recs, key=lambda r: (r.start, r.end))
                if not sorted_recs:
                    continue
                starts: List[int] = []
                prefix_max: List[int] = []
                running_max = -1
                for rec in sorted_recs:
                    starts.append(rec.start)
                    if rec.end > running_max:
                        running_max = rec.end
                    prefix_max.append(running_max)
                self._records[chrom] = sorted_recs
                self._starts[chrom] = starts
                self._prefix_max_end[chrom] = prefix_max
                self._total += len(sorted_recs)

    @classmethod
    def from_records(cls, records: Iterable[RepeatRecord]) -> RepeatIndex:
        grouped: Dict[str, List[RepeatRecord]] = defaultdict(list)
        for rec in records:
            grouped[rec.chrom].append(rec)
        return cls(grouped)

    @classmethod
    def from_file(
        cls,
        path: Path | str,
        fmt: str = "auto",
        chroms: Optional[Set[str]] = None,
        predicate: Optional[Callable[[RepeatRecord], bool]] = None,
    ) -> RepeatIndex:
        recs = load_repeats(path, fmt=fmt, chroms=chroms)
        if predicate is not None:
            recs = (r for r in recs if predicate(r))
        return cls.from_records(recs)

    def __len__(self) -> int:
        return self._total

    @property
    def chroms(self) -> List[str]:
        return list(self._records.keys())

    def chrom_records(self, chrom: str) -> List[RepeatRecord]:
        return self._records.get(chrom, [])

    def overlaps(
        self,
        chrom: str,
        start: int,
        end: int,
        *,
        predicate: Optional[Callable[[RepeatRecord], bool]] = None,
        min_overlap: int = 1,
    ) -> List[RepeatRecord]:
        """Return all records on ``chrom`` overlapping ``[start, end)`` by >= ``min_overlap`` bp."""
        if end <= start:
            return []
        recs = self._records.get(chrom)
        if not recs:
            return []
        starts = self._starts[chrom]
        prefix_max = self._prefix_max_end[chrom]

        hi = bisect.bisect_left(starts, end)
        if hi == 0:
            return []
        lo = bisect.bisect_right(prefix_max, start, 0, hi)

        out: List[RepeatRecord] = []
        for idx in range(lo, hi):
            rec = recs[idx]
            if rec.end <= start:
                continue
            if min_overlap > 1:
                ov = min(rec.end, end) - max(rec.start, start)
                if ov < min_overlap:
                    continue
            if predicate is not None and not predicate(rec):
                continue
            out.append(rec)
        return out

    def find_non_repeat_anchor(
        self,
        chrom: str,
        inner_edge: int,
        side: str,
        flank_len: int,
        chrom_len: int,
        *,
        predicate: Optional[Callable[[RepeatRecord], bool]] = None,
        max_walk: int = 40000,
        min_gap_anchor: int = 3500,
        buffer_bp: int = 200,
        min_repeat_len: int = 200,
    ) -> Tuple[int, int]:
        """Find a repeat-free anchor block ``(a, b)`` of length ~``flank_len`` on ``side`` ('5p' or '3p').

        Generalizes HML-2 ``clean_anchor()`` using RepeatMasker intervals:
          * **WIDE gap** (>= ``min_gap_anchor`` between the locus inner edge and the
            nearest repeat): anchor *inside* the clean intervening gap so a separate
            neighboring element is NOT swallowed into the extracted span.
          * **NARROW gap** (< ``min_gap_anchor``): slide the anchor outward past the
            abutting repeat so slightly-off coordinates or flanking LTRs are enclosed
            rather than anchoring inside repetitive sequence.
        """
        if side not in {"5p", "3p"}:
            raise ValueError(f"side must be '5p' or '3p', got {side!r}")
        if chrom_len <= 0 or flank_len <= 0:
            return (0, 0)

        inner_edge = max(0, min(chrom_len, inner_edge))
        walked = 0

        def _hit_filter(rec: RepeatRecord) -> bool:
            if rec.length < min_repeat_len:
                return False
            if predicate is not None:
                return predicate(rec)
            return True

        while walked <= max_walk:
            if side == "5p":
                a, b = max(0, inner_edge - flank_len), inner_edge
            else:
                a, b = inner_edge, min(chrom_len, inner_edge + flank_len)

            if b <= a:
                return (a, b)

            hits = self.overlaps(chrom, a, b, predicate=_hit_filter)
            if not hits:
                return (a, b)

            if side == "5p":
                nearest_inner = max(h.end for h in hits)
                if inner_edge - nearest_inner >= min_gap_anchor:
                    anchor_start = min(inner_edge, nearest_inner + buffer_bp)
                    return (max(0, anchor_start), inner_edge)
                # Step outward past the repeat(s) reaching nearest_inner without jumping
                # across a wide clean gap to an unrelated distant element.
                cutoff = max(a, inner_edge - min_gap_anchor)
                abutting = [h for h in hits if h.end >= nearest_inner or h.end > cutoff]
                new_inner = max(0, min(h.start for h in abutting) - buffer_bp)
                if new_inner >= inner_edge:
                    return (a, b)
                walked += inner_edge - new_inner
                inner_edge = new_inner
                if inner_edge == 0:
                    return (0, 0)
            else:
                nearest_inner = min(h.start for h in hits)
                if nearest_inner - inner_edge >= min_gap_anchor:
                    anchor_end = max(inner_edge, nearest_inner - buffer_bp)
                    return (inner_edge, min(chrom_len, anchor_end))
                cutoff = min(b, inner_edge + min_gap_anchor)
                abutting = [h for h in hits if h.start <= nearest_inner or h.start < cutoff]
                new_inner = min(chrom_len, max(h.end for h in abutting) + buffer_bp)
                if new_inner <= inner_edge:
                    return (a, b)
                walked += new_inner - inner_edge
                inner_edge = new_inner
                if inner_edge >= chrom_len:
                    return (chrom_len, chrom_len)

        if side == "5p":
            return (max(0, inner_edge - flank_len), inner_edge)
        return (inner_edge, min(chrom_len, inner_edge + flank_len))


def build_target_mask_predicate(
    target_rep_names: Optional[Iterable[str]] = None,
    target_family: Optional[str] = None,
    mask_all_ltr_erv: bool = True,
) -> Callable[[RepeatRecord], bool]:
    """Build a RepeatIndex predicate masking target-family and/or ERV/LTR blocks."""
    names_upper = {n.strip().upper() for n in (target_rep_names or []) if n and n.strip()}
    fam_upper = _strip_qmark(target_family or "").upper()

    def _pred(rec: RepeatRecord) -> bool:
        if mask_all_ltr_erv and is_erv_or_ltr_retroelement(rec):
            return True
        if names_upper and rec.rep_name.strip().upper() in names_upper:
            return True
        if fam_upper:
            rec_fam = _strip_qmark(rec.rep_family).upper()
            inferred_fam, inferred_sub, _ = infer_family_subfamily(rec.rep_name, rec.rep_family)
            if (
                rec_fam == fam_upper
                or inferred_fam.upper() == fam_upper
                or inferred_sub.upper() == fam_upper
            ):
                return True
        return False

    return _pred


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI for inspecting, filtering, and converting RepeatMasker / UCSC rmsk / BED files."""
    ap = argparse.ArgumentParser(
        description="Parse, classify, and query RepeatMasker .out, UCSC rmsk, or BED files."
    )
    ap.add_argument("--input", required=True, help="RepeatMasker .out/.out.gz, UCSC rmsk.txt/.gz, or BED")
    ap.add_argument(
        "--format",
        default="auto",
        choices=("auto", "rmsk_out", "ucsc_rmsk", "bed"),
        help="Input file format (default: auto)",
    )
    ap.add_argument("--only-ltr-erv", action="store_true", help="Keep only HERV / LTR-retrotransposon records")
    ap.add_argument("--region", default="", help="Optional query region chrom:start-end (0-based half-open)")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args(argv)

    predicate = is_erv_or_ltr_retroelement if args.only_ltr_erv else None
    idx = RepeatIndex.from_file(args.input, fmt=args.format, predicate=predicate)

    if args.region:
        chrom, coords = args.region.split(":", 1)
        s_str, e_str = coords.split("-", 1)
        recs = idx.overlaps(chrom, int(s_str), int(e_str))
    else:
        recs = [r for chrom in idx.chroms for r in idx.chrom_records(chrom)]

    rows = [
        {
            "chrom": r.chrom,
            "start": r.start,
            "end": r.end,
            "strand": r.strand,
            "rep_name": r.rep_name,
            "rep_class": r.rep_class,
            "rep_family": r.rep_family,
            "component_type": classify_component_type(r),
            "element_class": classify_element_class(r) or "",
            "nested_te_class": classify_nested_te(r) or "",
            "sw_score": r.sw_score,
            "div_pct": f"{r.div_pct:.2f}",
            "rmsk_id": r.rmsk_id,
        }
        for r in recs
    ]
    count = atomic_write_tsv(args.out, rows, REPEAT_TSV_COLUMNS)
    print(f"Wrote {count} repeat records to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
