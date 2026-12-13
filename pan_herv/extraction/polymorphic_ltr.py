"""Polymorphic solo-LTR and tri-allelic ERV cataloger across pangenome cohorts.

Identifies ALL insertionally polymorphic and structurally non-uniform solo-LTRs
across haplotype-resolved human pangenomes (with explicit priority tagging for
``HERV-K (HML-2)`` / ``LTR5_Hs`` alongside ``LTR12C``, ``LTR7``, ``MER11``, and
every other HERV LTR family):

  1. **Insertionally polymorphic solo-LTRs** (``bi_allelic_empty_solo_ltr``):
     non-reference solo-LTR insertions (absent in GRCh38, present in other people)
     and polymorphic reference solo-LTR deletions (present in GRCh38, empty
     pre-integration site in other people).
  2. **Tri-allelic ERV loci** (``tri_allelic_empty_solo_provirus``):
     loci simultaneously segregating empty pre-integration site, solo-LTR, and
     full-length provirus across human haplotypes (e.g. HML-2 ``12q13.2`` /
     ``chr12:55333430``).
  3. **Solo-LTR-to-provirus polymorphic loci** (``bi_allelic_solo_provirus``):
     reference solo-LTRs expanding to full-length proviruses or reference
     proviruses recombining down to solo-LTRs.
  4. **Structurally non-uniform reference solo-LTRs** (``solo_ltr_internal_sv_nonuniform``):
     reference solo-LTRs carrying internal deletions, insertions, or length
     polymorphisms (``>= min_sv_bp``, default 50 bp) in pangenome SV VCFs
     (e.g. HPRC v2.0 Minigraph-Cactus ``.wave.vcf.gz``).

Pure Python 3.9+ standard library implementation.
"""
from __future__ import annotations

import argparse
import json
import logging
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from pan_herv.extraction.repeat_mask import (
    RepeatIndex,
    RepeatRecord,
    classify_element_class,
    infer_class_family_from_name,
    infer_family_subfamily,
    is_erv_or_ltr_retroelement,
    is_ltr_component,
    normalize_strand,
    open_text_maybe_gzip,
)
from pan_herv.extraction.sv_orf_discovery import _parse_hprc_gt_list
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    LOCUS_CATALOG_COLUMNS,
    ORIGIN_POLYMORPHIC_SOLO_LTR,
    ORIGIN_SOLO_LTR_EXPANDED,
    LocusRecord,
    atomic_write_tsv,
)

LOG = logging.getLogger(__name__)

_SAFE_ID_RE = re.compile(r"[^A-Za-z0-9_]+")
_HML2_LTR_NAMES: Set[str] = {"LTR5_HS", "LTR5", "LTR5A", "LTR5B"}

POLYMORPHIC_LTR_COLUMNS: Tuple[str, ...] = (
    "ltr_locus_id",
    "ref_build",
    "chrom",
    "start",
    "end",
    "strand",
    "ltr_name",
    "element_class",
    "retroviral_class",
    "family",
    "subfamily",
    "is_hml2",
    "ref_state",
    "polymorphism_class",
    "sv_specificity",
    "allelic_states",
    "n_solo_ltr_ins_haps",
    "n_solo_ltr_del_haps",
    "n_provirus_ins_haps",
    "n_provirus_del_haps",
    "n_vcf_sv_carrier_haps",
    "n_vcf_total_called_haps",
    "vcf_alt_af",
    "min_sv_delta_bp",
    "max_sv_delta_bp",
    "n_distinct_sv_alleles",
    "evidence_sources",
    "notes",
)


def is_hml2_ltr(ltr_name: str, subfamily: str = "") -> bool:
    """Return True if an LTR name or subfamily belongs to HERV-K (HML-2)."""
    if (subfamily or "").strip().upper() == "HML-2":
        return True
    name_up = (ltr_name or "").strip().upper()
    return name_up in _HML2_LTR_NAMES or name_up.startswith("LTR5_")


@dataclass
class _LtrClusterAccum:
    chrom: str
    start: int
    end: int
    strand: str
    ltr_name: str
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str
    ref_state: str               # "empty_site" | "solo_ltr" | "provirus"
    solo_ins_haps: Set[str]
    solo_del_haps: Set[str]
    prov_ins_haps: Set[str]
    prov_del_haps: Set[str]
    vcf_carrier_haps: Set[str]
    vcf_total_called: int
    sv_deltas: List[int]
    sources: Set[str]
    notes: List[str]


def _classify_allelic_spectrum(acc: _LtrClusterAccum, ref_ltr_len: int) -> Tuple[str, str]:
    """Return ``(polymorphism_class, semicolon_allelic_states)`` for a locus."""
    has_solo_ins = len(acc.solo_ins_haps) > 0
    has_solo_del = len(acc.solo_del_haps) > 0
    has_prov_ins = len(acc.prov_ins_haps) > 0
    has_prov_del = len(acc.prov_del_haps) > 0

    min_delta = min(acc.sv_deltas) if acc.sv_deltas else 0
    max_delta = max(acc.sv_deltas) if acc.sv_deltas else 0

    # Check VCF-based full solo-LTR deletion or proviral-scale expansion
    vcf_full_del = (
        acc.ref_state == "solo_ltr"
        and ref_ltr_len >= 150
        and min_delta <= -int(0.70 * ref_ltr_len)
    )
    vcf_prov_expand = acc.ref_state == "solo_ltr" and max_delta >= 1500

    states: Set[str] = set()
    if acc.ref_state == "empty_site":
        states.add("empty_site")
    elif acc.ref_state == "solo_ltr":
        states.add("solo_ltr")
    elif acc.ref_state == "provirus":
        states.add("provirus")

    if has_solo_ins:
        states.add("solo_ltr")
    if has_solo_del or vcf_full_del:
        states.add("empty_site")
    if has_prov_ins or vcf_prov_expand:
        states.add("provirus")
    if has_prov_del:
        # Reference provirus deletion in LIME-Aid: ERV-LTR DEL = solo-LTR; LTR-ERV-LTR DEL = empty_site
        if any("LTR-ERV-LTR" in n for n in acc.notes):
            states.add("empty_site")
        else:
            states.add("solo_ltr")

    if {"empty_site", "solo_ltr", "provirus"}.issubset(states):
        poly_cls = "tri_allelic_empty_solo_provirus"
    elif "empty_site" in states and "solo_ltr" in states:
        poly_cls = "bi_allelic_empty_solo_ltr"
    elif "solo_ltr" in states and "provirus" in states:
        poly_cls = "bi_allelic_solo_provirus"
    elif "empty_site" in states and "provirus" in states:
        poly_cls = "bi_allelic_empty_provirus"
    else:
        poly_cls = "solo_ltr_internal_sv_nonuniform"
        states.add("internal_sv_variant")

    return poly_cls, ";".join(sorted(states))


def _load_mei_ltr_and_erv_events(
    mei_bed_path: Path | str,
) -> List[Dict[str, object]]:
    """Parse ALL soloLTR and ERV INS/DEL events from WashU HPRCv2 MEI BED."""
    events: List[Dict[str, object]] = []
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
            st_upper = mei_status.upper()

            is_solo = st_upper == "SOLOLTR"
            is_erv = "ERV" in st_upper
            if not (is_solo or is_erv):
                continue

            rc, rf = infer_class_family_from_name(mei_name)
            fam, subfam, rclass = infer_family_subfamily(mei_name, rf or "ERV")
            eclass = ELEMENT_CLASS_HERV
            if "GYPSY" in (rf or "").upper():
                eclass = "LTR_Retrotransposon_Metaviridae"

            haps = _parse_hprc_gt_list(gt_field)
            if not haps:
                haps = ["HPRC_MEI_cohort"]

            events.append(
                {
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "svlen": svlen,
                    "mei_name": mei_name,
                    "strand": strand,
                    "svtype": svtype,
                    "mei_status": mei_status,
                    "is_solo": is_solo,
                    "is_erv": is_erv,
                    "element_class": eclass,
                    "retroviral_class": rclass,
                    "family": fam,
                    "subfamily": subfam or mei_name,
                    "haps": set(haps),
                }
            )
    return events


def scan_vcf_polymorphic_ref_ltrs(
    vcf_path: Path | str,
    ref_ltr_index: RepeatIndex,
    *,
    min_sv_bp: int = 50,
    max_sv_bp: int = 50000,
    ltr_slop: int = 100,
    ltr_name_filter: Optional[Set[str]] = None,
) -> Dict[Tuple[str, int, int, str], Dict[str, object]]:
    """Stream a pangenome SV VCF and collect all structural variants overlapping reference LTRs.

    Returns a dictionary keyed by ``(chrom, ltr_start, ltr_end, ltr_name)`` with
    carrier haplotype sets, total called haplotypes, and signed length deltas.
    """
    hits_by_ltr: Dict[Tuple[str, int, int, str], Dict[str, object]] = {}
    sample_names: List[str] = []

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

            # Fast pre-filter: check if ANY alt allele meets |delta| in [min_sv_bp, max_sv_bp].
            qual_deltas: Dict[int, int] = {}
            for alt_i, alt_seq in enumerate(alt_alleles, 1):
                if alt_seq in {".", "*"} or alt_seq.startswith("<"):
                    continue
                delta = len(alt_seq) - ref_len
                if min_sv_bp <= abs(delta) <= max_sv_bp:
                    qual_deltas[alt_i] = delta
            if not qual_deltas:
                continue

            var_end = pos_0 + ref_len
            ltr_hits = ref_ltr_index.overlaps(
                chrom,
                max(0, pos_0 - ltr_slop),
                var_end + ltr_slop,
                predicate=lambda r: is_erv_or_ltr_retroelement(r) and is_ltr_component(r),
            )
            if not ltr_hits:
                continue
            if ltr_name_filter is not None:
                ltr_hits = [r for r in ltr_hits if r.rep_name.upper() in ltr_name_filter]
                if not ltr_hits:
                    continue

            # Parse carrier haplotypes and total called haplotypes for this VCF row.
            carriers: Set[str] = set()
            called_haps = 0
            observed_deltas: List[int] = []
            if len(cols) > 9 and sample_names:
                fmt_keys = cols[8].split(":")
                gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else 0
                for s_name, s_val in zip(sample_names, cols[9:]):
                    parts = s_val.split(":")
                    gt = parts[gt_idx] if gt_idx < len(parts) else "."
                    alleles = re.split(r"[|/]", gt)
                    for hap_i, al in enumerate(alleles, 1):
                        if not al.isdigit():
                            continue
                        called_haps += 1
                        ai = int(al)
                        if ai in qual_deltas:
                            carriers.add(f"{s_name}#hap{hap_i}")
                            observed_deltas.append(qual_deltas[ai])
            else:
                observed_deltas = list(qual_deltas.values())
                carriers.add("vcf_cohort")
                called_haps = 1

            if not observed_deltas:
                continue

            # Attach to each overlapped reference LTR (only if variant actually overlaps LTR
            # or is an insertion directly inside/within ltr_slop of the LTR).
            for ltr in ltr_hits:
                key = (ltr.chrom, ltr.start, ltr.end, ltr.rep_name)
                entry = hits_by_ltr.get(key)
                if entry is None:
                    entry = {
                        "ltr": ltr,
                        "carriers": set(),
                        "max_called": 0,
                        "deltas": [],
                    }
                    hits_by_ltr[key] = entry
                entry["carriers"].update(carriers)
                if called_haps > entry["max_called"]:
                    entry["max_called"] = called_haps
                entry["deltas"].extend(observed_deltas)

    return hits_by_ltr


def build_polymorphic_solo_ltr_catalog(
    ref_repeat_index: RepeatIndex,
    *,
    mei_bed_path: Optional[Path | str] = None,
    sv_vcf_path: Optional[Path | str] = None,
    ref_build: str = "GRCh38",
    min_sv_bp: int = 50,
    max_sv_bp: int = 50000,
    cluster_slop: int = 500,
    hml2_only: bool = False,
) -> Tuple[List[Dict[str, object]], List[LocusRecord], Dict[str, object]]:
    """Build unified polymorphic solo-LTR & tri-allelic ERV catalog from MEI BED + SV VCF."""
    accum_by_chrom: Dict[str, List[_LtrClusterAccum]] = defaultdict(list)

    def _find_or_create(
        chrom: str,
        start: int,
        end: int,
        strand: str,
        ltr_name: str,
        eclass: str,
        rclass: str,
        family: str,
        subfamily: str,
        ref_state: str,
    ) -> _LtrClusterAccum:
        for existing in accum_by_chrom[chrom]:
            if existing.start <= end + cluster_slop and start <= existing.end + cluster_slop:
                # Merge same-family overlapping events (e.g., soloLTR DEL + ERV-LTR INS at same LTR5_Hs)
                if (
                    existing.family == family
                    or existing.ltr_name.upper() == ltr_name.upper()
                    or (is_hml2_ltr(existing.ltr_name, existing.subfamily) and is_hml2_ltr(ltr_name, subfamily))
                ):
                    if existing.ref_state == "empty_site" and ref_state != "empty_site":
                        existing.ref_state = ref_state
                        existing.start = start
                        existing.end = end
                    if not existing.ltr_name or (existing.ltr_name.endswith("-int") and not ltr_name.endswith("-int")):
                        existing.ltr_name = ltr_name
                    return existing
        acc = _LtrClusterAccum(
            chrom=chrom,
            start=start,
            end=end,
            strand=strand,
            ltr_name=ltr_name,
            element_class=eclass,
            retroviral_class=rclass,
            family=family,
            subfamily=subfamily,
            ref_state=ref_state,
            solo_ins_haps=set(),
            solo_del_haps=set(),
            prov_ins_haps=set(),
            prov_del_haps=set(),
            vcf_carrier_haps=set(),
            vcf_total_called=0,
            sv_deltas=[],
            sources=set(),
            notes=[],
        )
        accum_by_chrom[chrom].append(acc)
        return acc

    # 1. Ingest WashU HPRC r2 MEI BED (soloLTR + ERV INS/DEL, preserving tri-allelic linkage)
    if mei_bed_path is not None:
        mei_events = _load_mei_ltr_and_erv_events(mei_bed_path)
        # Process soloLTR rows first so LTR names and ref_state anchor cleanly before ERV rows merge in.
        mei_events.sort(key=lambda e: (0 if e["is_solo"] else 1, str(e["chrom"]), int(e["start"])))
        for ev in mei_events:
            chrom = str(ev["chrom"])
            start = int(ev["start"])
            end = int(ev["end"])
            svlen = int(ev["svlen"])
            svtype = str(ev["svtype"])
            mei_name = str(ev["mei_name"])
            mei_status = str(ev["mei_status"])
            eclass = str(ev["element_class"])
            rclass = str(ev["retroviral_class"])
            fam = str(ev["family"])
            subfam = str(ev["subfamily"])
            strand = str(ev["strand"])
            haps = set(ev["haps"])  # type: ignore[arg-type]

            if hml2_only and not is_hml2_ltr(mei_name, subfam):
                continue

            # Snap reference coordinates to reference solo-LTR if present.
            ref_ltrs = ref_repeat_index.overlaps(
                chrom,
                max(0, start - 200),
                end + 200,
                predicate=lambda r: is_erv_or_ltr_retroelement(r) and is_ltr_component(r),
            )
            if ev["is_solo"]:
                if svtype == "INS":
                    ref_state = "empty_site"
                    s_use, e_use, ltr_use = start, end, mei_name
                else:
                    ref_state = "solo_ltr"
                    if ref_ltrs:
                        best_ref = max(ref_ltrs, key=lambda r: r.length)
                        s_use, e_use, ltr_use = best_ref.start, best_ref.end, best_ref.rep_name
                    else:
                        s_use, e_use, ltr_use = start, end, mei_name
            else:
                # Provirus event (ERV-LTR or LTR-ERV-LTR): only attach if solo-LTR exists in ref or in cluster
                if svtype == "INS" and "ERV-LTR" in mei_status.upper() and "LTR-ERV-LTR" not in mei_status.upper():
                    ref_state = "solo_ltr"
                elif svtype == "INS":
                    ref_state = "empty_site"
                else:
                    ref_state = "provirus"
                if ref_ltrs and ref_state == "solo_ltr":
                    best_ref = max(ref_ltrs, key=lambda r: r.length)
                    s_use, e_use, ltr_use = best_ref.start, best_ref.end, best_ref.rep_name
                else:
                    s_use, e_use, ltr_use = start, end, mei_name

            acc = _find_or_create(chrom, s_use, e_use, strand, ltr_use, eclass, rclass, fam, subfam, ref_state)
            acc.sources.add("hprc_mei_bed")
            acc.notes.append(f"mei:{mei_name}:{svtype}:{mei_status}:{svlen}bp")
            if ev["is_solo"] and svtype == "INS":
                acc.solo_ins_haps.update(haps)
                acc.sv_deltas.append(svlen)
            elif ev["is_solo"] and svtype == "DEL":
                acc.solo_del_haps.update(haps)
                acc.sv_deltas.append(-svlen)
            elif ev["is_erv"] and svtype == "INS":
                acc.prov_ins_haps.update(haps)
                acc.sv_deltas.append(svlen)
            elif ev["is_erv"] and svtype == "DEL":
                acc.prov_del_haps.update(haps)
                acc.sv_deltas.append(-svlen)

    # 2. Scan HPRC SV VCF against ALL reference RepeatMasker solo-LTRs
    if sv_vcf_path is not None:
        vcf_hits = scan_vcf_polymorphic_ref_ltrs(
            sv_vcf_path,
            ref_repeat_index,
            min_sv_bp=min_sv_bp,
            max_sv_bp=max_sv_bp,
            ltr_name_filter=_HML2_LTR_NAMES if hml2_only else None,
        )
        for (_chrom, _s, _e, _name), info in sorted(vcf_hits.items()):
            ltr: RepeatRecord = info["ltr"]  # type: ignore[assignment]
            eclass = classify_element_class(ltr) or ELEMENT_CLASS_HERV
            fam, subfam, rclass = infer_family_subfamily(ltr.rep_name, ltr.rep_family)
            if hml2_only and not is_hml2_ltr(ltr.rep_name, subfam):
                continue
            acc = _find_or_create(
                ltr.chrom, ltr.start, ltr.end, ltr.strand, ltr.rep_name,
                eclass, rclass, fam, subfam or ltr.rep_name, "solo_ltr",
            )
            acc.sources.add("hprc_wave_vcf")
            acc.vcf_carrier_haps.update(info["carriers"])  # type: ignore[arg-type]
            acc.vcf_total_called = max(acc.vcf_total_called, int(info["max_called"]))  # type: ignore[arg-type]
            acc.sv_deltas.extend(info["deltas"])  # type: ignore[arg-type]

    # 3. Assemble final rows, promotion-ready LocusRecords, and summary counts
    rows: List[Dict[str, object]] = []
    promoted: List[LocusRecord] = []
    by_poly_cls: Counter = Counter()
    by_family: Counter = Counter()
    hml2_by_poly_cls: Counter = Counter()
    used_ids: Set[str] = set()

    for chrom in sorted(accum_by_chrom.keys()):
        accs = sorted(accum_by_chrom[chrom], key=lambda a: (a.start, a.end, a.ltr_name))
        for acc in accs:
            # Skip pure bi-allelic empty<->provirus with no solo-LTR involvement unless we want solo-LTRs
            ref_ltr_len = max(0, acc.end - acc.start)
            poly_cls, allelic_states = _classify_allelic_spectrum(acc, ref_ltr_len)
            if poly_cls == "bi_allelic_empty_provirus":
                continue

            hml2_flag = is_hml2_ltr(acc.ltr_name, acc.subfamily)
            base_id = f"POLYLTR_{_SAFE_ID_RE.sub('_', acc.ltr_name or acc.family).strip('_')}_{acc.chrom}_{acc.start}"
            locus_id = base_id
            suffix = 2
            while locus_id in used_ids:
                locus_id = f"{base_id}_{suffix}"
                suffix += 1
            used_ids.add(locus_id)

            min_d = min(acc.sv_deltas) if acc.sv_deltas else 0
            max_d = max(acc.sv_deltas) if acc.sv_deltas else 0
            n_distinct = len(set(acc.sv_deltas))
            # Classify SV specificity: CLEAN_LTR_INDEL (MEI-backed, exact LTR-sized deletion
            # within [0.70, 1.35] x ref LTR length, or clean 4-15 kb proviral expansion)
            # vs INTERNAL_LTR_SV vs CNV_OVERLAP (multi-kb genomic CNV overlapping an LTR).
            is_mei = "hprc_mei_bed" in acc.sources
            is_exact_ltr_del = (
                ref_ltr_len >= 200
                and (-int(1.35 * ref_ltr_len) <= min_d <= -int(0.70 * ref_ltr_len))
            )
            is_clean_prov_exp = 4000 <= max_d <= 15000
            if is_mei or is_exact_ltr_del or is_clean_prov_exp:
                sv_spec = "CLEAN_LTR_INDEL"
            elif poly_cls == "solo_ltr_internal_sv_nonuniform" and max(abs(min_d), abs(max_d)) < max(1500, ref_ltr_len):
                sv_spec = "INTERNAL_LTR_SV"
            else:
                sv_spec = "CNV_OVERLAP"
            af = (
                f"{len(acc.vcf_carrier_haps) / acc.vcf_total_called:.4f}"
                if acc.vcf_total_called > 0
                else "NA"
            )
            support_haps = max(
                len(acc.solo_ins_haps),
                len(acc.solo_del_haps),
                len(acc.prov_ins_haps),
                len(acc.vcf_carrier_haps),
            )

            rows.append(
                {
                    "ltr_locus_id": locus_id,
                    "ref_build": ref_build,
                    "chrom": acc.chrom,
                    "start": acc.start,
                    "end": acc.end,
                    "strand": acc.strand,
                    "ltr_name": acc.ltr_name,
                    "element_class": acc.element_class,
                    "retroviral_class": acc.retroviral_class,
                    "family": acc.family,
                    "subfamily": acc.subfamily,
                    "is_hml2": "true" if hml2_flag else "false",
                    "ref_state": acc.ref_state,
                    "polymorphism_class": poly_cls,
                    "sv_specificity": sv_spec,
                    "allelic_states": allelic_states,
                    "n_solo_ltr_ins_haps": len(acc.solo_ins_haps),
                    "n_solo_ltr_del_haps": len(acc.solo_del_haps),
                    "n_provirus_ins_haps": len(acc.prov_ins_haps),
                    "n_provirus_del_haps": len(acc.prov_del_haps),
                    "n_vcf_sv_carrier_haps": len(acc.vcf_carrier_haps),
                    "n_vcf_total_called_haps": acc.vcf_total_called,
                    "vcf_alt_af": af,
                    "min_sv_delta_bp": min_d,
                    "max_sv_delta_bp": max_d,
                    "n_distinct_sv_alleles": n_distinct,
                    "evidence_sources": ";".join(sorted(acc.sources)),
                    "notes": ";".join(sorted(set(acc.notes))[:6]),
                }
            )

            origin = (
                ORIGIN_SOLO_LTR_EXPANDED
                if poly_cls in {"tri_allelic_empty_solo_provirus", "bi_allelic_solo_provirus"}
                else ORIGIN_POLYMORPHIC_SOLO_LTR
            )
            promoted.append(
                LocusRecord(
                    locus_id=locus_id,
                    chrom=acc.chrom,
                    start=acc.start,
                    end=acc.end,
                    strand=acc.strand,
                    ref_build=ref_build,
                    element_class=acc.element_class,
                    retroviral_class=acc.retroviral_class,
                    family=acc.family,
                    subfamily=acc.subfamily,
                    gene_symbol="",
                    ltr_rmsk_names=acc.ltr_name,
                    int_rmsk_names="",
                    ref_state=acc.ref_state,
                    locus_origin=origin,
                    expected_domains="ltr_regulatory",
                    segdup_flag="unknown",
                    nested_te_flag="unknown",
                    discovery_support_haps=support_haps,
                    notes=f"poly_class={poly_cls};states={allelic_states};delta=[{min_d},{max_d}]",
                )
            )
            by_poly_cls[poly_cls] += 1
            by_family[acc.family] += 1
            if hml2_flag:
                hml2_by_poly_cls[poly_cls] += 1

    summary: Dict[str, object] = {
        "ref_build": ref_build,
        "total_polymorphic_solo_ltr_loci": len(rows),
        "by_polymorphism_class": dict(sorted(by_poly_cls.items())),
        "hml2_total": sum(hml2_by_poly_cls.values()),
        "hml2_by_polymorphism_class": dict(sorted(hml2_by_poly_cls.items())),
        "top_families": dict(by_family.most_common(25)),
    }
    return rows, promoted, summary


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=(
            "Catalog all insertionally polymorphic, tri-allelic, and structurally non-uniform "
            "solo-LTRs across pangenome cohorts (all HERV families + HML-2 LTR5_Hs highlight)."
        )
    )
    p.add_argument("--ref-rmsk", required=True, help="Reference RepeatMasker file (.out, UCSC rmsk, or BED).")
    p.add_argument("--ref-rmsk-format", default="auto", choices=("auto", "rmsk_out", "ucsc", "bed"))
    p.add_argument("--ref-build", default="GRCh38", help="Reference build (GRCh38 or CHM13).")
    p.add_argument("--hprc-mei-bed", default=None, help="WashU HPRCv2 LIME-Aid combined MEI BED.")
    p.add_argument("--sv-vcf", default=None, help="Pangenome SV VCF (e.g. HPRC v2.0 wave VCF).")
    p.add_argument("--min-sv-bp", type=int, default=50, help="Min |SV delta| bp for VCF overlap (default: 50).")
    p.add_argument("--max-sv-bp", type=int, default=50000, help="Max |SV delta| bp for VCF overlap (default: 50000).")
    p.add_argument("--hml2-only", action="store_true", help="Restrict output to HERV-K (HML-2) LTR5* loci.")
    p.add_argument("--out-tsv", required=True, help="Output polymorphic solo-LTR table TSV.")
    p.add_argument("--out-hml2-tsv", default=None, help="Optional HML-2-only subset TSV written in the same single pass.")
    p.add_argument("--out-promoted-loci", default=None, help="Optional LocusRecord catalog TSV for assembly extraction.")
    p.add_argument("--out-summary", default=None, help="Optional summary JSON path.")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_arg_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")

    ref_index = RepeatIndex.from_file(args.ref_rmsk, fmt=args.ref_rmsk_format)
    rows, promoted, summary = build_polymorphic_solo_ltr_catalog(
        ref_index,
        mei_bed_path=args.hprc_mei_bed,
        sv_vcf_path=args.sv_vcf,
        ref_build=args.ref_build,
        min_sv_bp=args.min_sv_bp,
        max_sv_bp=args.max_sv_bp,
        hml2_only=args.hml2_only,
    )
    atomic_write_tsv(args.out_tsv, rows, POLYMORPHIC_LTR_COLUMNS)
    if args.out_hml2_tsv:
        hml2_rows = [r for r in rows if r["is_hml2"] == "true"]
        atomic_write_tsv(args.out_hml2_tsv, hml2_rows, POLYMORPHIC_LTR_COLUMNS)
    if args.out_promoted_loci:
        atomic_write_tsv(
            args.out_promoted_loci,
            [r.to_row() for r in promoted],
            LOCUS_CATALOG_COLUMNS,
        )
    if args.out_summary:
        out_sum = Path(args.out_summary)
        out_sum.parent.mkdir(parents=True, exist_ok=True)
        out_sum.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(
        f"Polymorphic solo-LTR catalog complete: {len(rows)} loci -> {args.out_tsv} | "
        f"HML-2={summary['hml2_total']} | classes={summary['by_polymorphism_class']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
