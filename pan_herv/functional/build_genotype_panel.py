#!/usr/bin/env python3
"""Build the authoritative 377-donor (754-haplotype) polymorphic retroelement genotype panel.

Combines:
  - Clean v2 Pfam-verified core-bounded 754-haplotype ORF tables (GRCh38)
  - V1 754-haplotype presence/absence & structural state tables (GRCh38)
  - R3 net-new 408-locus 754-haplotype delta tables (GRCh38)
  - Unbiased HML-2 KCON+LTR5_Hs scan clustered loci (GRCh38)
  - Master catalogs & donor multi-omic metadata crosswalk (1KGP, HPRC Epigenome, MAGE, cellular phenotypes)

Preserves strict biological absence semantics:
  - Technical errors -> NA (missing, never 0)
  - Biological absence -> 0 for structural presence contrasts, NA for conditional within-element coding contrasts
  - Segdup-heavy loci (segdup_max_frac > 0.10 or segdup_flag truthy) excluded from association panel
  - Taxonomic classes (HERV_Retroviridae, LTR_Retrotransposon_Metaviridae, NonLTR_Retrotransposon_LINE1, Other_Retrotransposon) kept strictly distinct.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np


FLAGSHIP_RARE_COORDS = [
    # Confirmed R3 genic L1HS insertions (retain as flagship_rare for epigenome/expression inspection)
    ("chr1", 228249329, "R3_REF_CHECK_HERVL_DUP"),
    ("chr14", 67303605, "PALS1_EXON8_L1HS"),
    ("chr11", 35814843, "TRIM44_3UTR_L1HS"),
    ("chr17", 64094378, "ERN1_UTR_L1HS"),
]


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def parse_float(val: str, default: float = 0.0) -> float:
    if val is None or val == "" or val.upper() == "NA":
        return default
    try:
        return float(val)
    except ValueError:
        return default


def parse_int(val: str, default: int = 0) -> int:
    if val is None or val == "" or val.upper() == "NA":
        return default
    try:
        return int(float(val))
    except ValueError:
        return default


def load_catalog_metadata(paths: Sequence[str]) -> Dict[str, dict]:
    meta: Dict[str, dict] = {}
    for p in paths:
        if not p or not os.path.exists(p):
            continue
        with open_text(p) as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                lid = row["locus_id"]
                meta[lid] = {
                    "locus_id": lid,
                    "chrom": row.get("chrom", ""),
                    "start": parse_int(row.get("start", "0")),
                    "end": parse_int(row.get("end", "0")),
                    "strand": row.get("strand", "+"),
                    "element_class": row.get("element_class", ""),
                    "family": row.get("family", ""),
                    "subfamily": row.get("subfamily", ""),
                    "gene_symbol": row.get("gene_symbol", ""),
                    "ref_state": row.get("ref_state", ""),
                    "locus_origin": row.get("locus_origin", ""),
                    "segdup_flag": row.get("segdup_flag", ""),
                    "notes": row.get("notes", ""),
                }
    return meta


def load_clean_locus_summary(path: str) -> Tuple[Dict[Tuple[str, str], dict], Dict[str, dict]]:
    by_pair: Dict[Tuple[str, str], dict] = {}
    by_locus: Dict[str, dict] = {}
    with open_text(path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            lid = row["locus_id"]
            feat = row["feature_name"]
            by_pair[(lid, feat)] = row
            if lid not in by_locus:
                by_locus[lid] = row
    return by_pair, by_locus


def load_canonical_haplotypes_and_donors(clean_donor_path: str, clean_orf_path: str) -> Tuple[List[str], List[str], Dict[str, Tuple[str, str]]]:
    donors: Set[str] = set()
    with open_text(clean_donor_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        id_col = r.fieldnames[0]
        for row in r:
            donors.add(row[id_col])
    sorted_donors = sorted(donors)

    hap_set: Set[str] = set()
    donor_haps: Dict[str, Set[str]] = defaultdict(set)
    with open_text(clean_orf_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            hid = row["id_full"]
            sid = row["sample_id"]
            hap_set.add(hid)
            donor_haps[sid].add(hid)

    donor_pair: Dict[str, Tuple[str, str]] = {}
    for d in sorted_donors:
        hs = sorted(donor_haps.get(d, set()))
        if len(hs) == 2:
            donor_pair[d] = (hs[0], hs[1])
        else:
            donor_pair[d] = (f"{d}#hap1", f"{d}#hap2")
            hap_set.add(f"{d}#hap1")
            hap_set.add(f"{d}#hap2")

    sorted_haps = sorted(hap_set)
    return sorted_donors, sorted_haps, donor_pair


def build_donor_metadata(
    donors: Sequence[str],
    kgp_ped_path: str,
    kgp_vcf_samples: Set[str],
    epigenome_samples: Set[str],
    fire_asm_samples: Set[str],
    mage_meta_path: str,
    pheno_dir: str,
) -> List[dict]:
    kgp_meta: Dict[str, dict] = {}
    if kgp_ped_path and os.path.exists(kgp_ped_path):
        with open_text(kgp_ped_path) as f:
            hdr = f.readline().strip().split()
            for line in f:
                parts = line.strip().split()
                if len(parts) < 7:
                    continue
                rec = dict(zip(hdr, parts))
                kgp_meta[rec["SampleID"]] = rec

    mage_meta: Dict[str, dict] = {}
    if mage_meta_path and os.path.exists(mage_meta_path):
        with open_text(mage_meta_path) as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                sid = row["sample_kgpID"]
                # MAGE 2026 identity correction: exclude NA11919 in stale processed matrices
                if sid == "NA11919":
                    continue
                mage_meta[sid] = row

    def load_pheno(fname: str, id_col: str, val_col: str) -> Dict[str, str]:
        out: Dict[str, str] = {}
        p = os.path.join(pheno_dir, fname)
        if not pheno_dir or not os.path.exists(p):
            return out
        with open_text(p) as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                sid = row.get(id_col, "").strip()
                val = row.get(val_col, "").strip()
                if sid and val and val.upper() != "NA":
                    out[sid] = val
        return out

    mandage = load_pheno("Mandage2017_EBV_copy_number_all.tsv", "sample", "ebv_copy_number")
    # Fallback column name detection for Mandage if needed
    if not mandage and pheno_dir and os.path.exists(os.path.join(pheno_dir, "Mandage2017_EBV_copy_number_all.tsv")):
        with open_text(os.path.join(pheno_dir, "Mandage2017_EBV_copy_number_all.tsv")) as f:
            r = csv.DictReader(f, delimiter="\t")
            cols = r.fieldnames or []
            if len(cols) >= 2:
                val_c = [c for c in cols if "ebv" in c.lower() or "copy" in c.lower()]
                vc = val_c[0] if val_c else cols[-1]
                for row in r:
                    if row[cols[0]] and row[vc]:
                        mandage[row[cols[0]].strip()] = row[vc].strip()

    houldcroft = load_pheno("Houldcroft2014_EBV_qPCR_unique_all.tsv", "sample", "relative_ebv_copy_number_qpcr_mean")
    igrowth = load_pheno("Im2012_LCL_intrinsic_growth_all.tsv", "IID", "igrowth")
    takacova = load_pheno("Takacova2026_doxorubicin_EC50_all.tsv", "sample", "ec50")
    if not takacova and pheno_dir and os.path.exists(os.path.join(pheno_dir, "Takacova2026_doxorubicin_EC50_all.tsv")):
        with open_text(os.path.join(pheno_dir, "Takacova2026_doxorubicin_EC50_all.tsv")) as f:
            r = csv.DictReader(f, delimiter="\t")
            cols = r.fieldnames or []
            if len(cols) >= 2:
                vc = [c for c in cols if "ec50" in c.lower() or "dox" in c.lower()]
                vc = vc[0] if vc else cols[-1]
                for row in r:
                    if row[cols[0]] and row[vc]:
                        takacova[row[cols[0]].strip()] = row[vc].strip()

    rows = []
    for d in donors:
        km = kgp_meta.get(d, {})
        epi_id = "HG002" if d == "hg002v1" else d
        sex_code = km.get("Sex", "")
        sex = "M" if sex_code == "1" else ("F" if sex_code == "2" else "NA")
        if sex == "NA" and d in mage_meta:
            sex = "M" if mage_meta[d].get("sex") == "XY" else ("F" if mage_meta[d].get("sex") == "XX" else "NA")
        pop = km.get("Population", mage_meta.get(d, {}).get("population", "NA"))
        superpop = km.get("Superpopulation", mage_meta.get(d, {}).get("continentalGroup", "NA"))
        rows.append({
            "sample_id": d,
            "epigenome_id": epi_id if epi_id in epigenome_samples else "NA",
            "population": pop,
            "superpopulation": superpop,
            "sex": sex,
            "father_id": km.get("FatherID", "0"),
            "mother_id": km.get("MotherID", "0"),
            "in_1kgp_vcf": int(d in kgp_vcf_samples),
            "in_hprc_epigenome": int(epi_id in epigenome_samples),
            "in_fire_asm": int(epi_id in fire_asm_samples),
            "in_mage": int(d in mage_meta),
            "mandage_ebv": mandage.get(d, "NA"),
            "houldcroft_ebv": houldcroft.get(d, "NA"),
            "im_igrowth": igrowth.get(d, "NA"),
            "takacova_dox": takacova.get(d, "NA"),
        })
    return rows


def collapse_v1_states(
    v1_orf_path: str,
    target_loci: Set[str],
    hap_to_idx: Dict[str, int],
) -> Dict[str, np.ndarray]:
    """Scan v1 orf_records once and store per-haplotype structural state codes for target loci.

    State codes (int8):
      -1 = missing / not observed
       0 = technical_error
       1 = absent (biological absence / empty_site)
       2 = solo_ltr
       3 = present_non_provirus (truncated / other present)
       4 = provirus / full_length / host_gene / multi_copy
    """
    n_haps = len(hap_to_idx)
    states: Dict[str, np.ndarray] = {lid: np.full(n_haps, -1, dtype=np.int8) for lid in target_loci}

    # Handle hg002v1#1 duplicate in v1 deterministically: map 1st occurrence -> mat, 2nd -> pat per locus
    hg002_seen: Dict[str, int] = defaultdict(int)
    hg002_mat = hap_to_idx.get("hg002v1#mat")
    hg002_pat = hap_to_idx.get("hg002v1#pat")

    with open_text(v1_orf_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            lid = row["locus_id"]
            if lid not in states:
                continue
            hid = row["id_full"]
            if hid == "hg002v1#1":
                idx_choice = hg002_mat if (hg002_seen[lid] % 2 == 0) else hg002_pat
                hg002_seen[lid] += 1
                if idx_choice is None:
                    continue
                hidx = idx_choice
            else:
                hidx = hap_to_idx.get(hid)
                if hidx is None:
                    continue

            pcall = row["presence_call"].strip().lower()
            sstate = row["structural_state"].strip().lower()
            if pcall == "technical_error" or sstate == "technical_error":
                code = 0
            elif pcall == "absent" or sstate in ("empty_site", "absent", "biological_absent"):
                code = 1
            elif sstate == "solo_ltr":
                code = 2
            elif sstate in ("provirus", "full_length", "host_gene", "multi_copy", "expanded_provirus", "line1_full_length"):
                code = 4
            elif pcall == "present":
                code = 3
            else:
                code = 0

            # Preserve highest-information state if multiple features exist per (locus, hap)
            cur = states[lid][hidx]
            if cur < 0 or code > cur:
                states[lid][hidx] = code
    return states


def load_clean_v2_orfs(
    clean_orf_path: str,
    target_pairs: Set[Tuple[str, str]],
    target_l1_loci: Set[str],
    hap_to_idx: Dict[str, int],
) -> Tuple[Dict[Tuple[str, str], np.ndarray], Dict[Tuple[str, str], np.ndarray], Dict[str, np.ndarray]]:
    """Scan clean_v2 Pfam-verified ORFs once.

    Returns:
      pair_aa: (locus_id, feature_name) -> int32 array [n_haps] of max clean Pfam ORF aa_len (0 if none)
      pair_restored: (locus_id, feature_name) -> int8 array [n_haps] (1 if ref_disrupted_hap_restored else 0)
      l1_both_intact: locus_id -> int8 bitmask [n_haps] (bit 0 = ORF1p>=300aa, bit 1 = ORF2p>=1200aa)
    """
    n_haps = len(hap_to_idx)
    pair_aa: Dict[Tuple[str, str], np.ndarray] = {k: np.zeros(n_haps, dtype=np.int32) for k in target_pairs}
    pair_restored: Dict[Tuple[str, str], np.ndarray] = {k: np.zeros(n_haps, dtype=np.int8) for k in target_pairs}
    l1_mask: Dict[str, np.ndarray] = {lid: np.zeros(n_haps, dtype=np.int8) for lid in target_l1_loci}

    with open_text(clean_orf_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            lid = row["locus_id"]
            feat = row["feature_name"]
            hid = row["id_full"]
            hidx = hap_to_idx.get(hid)
            if hidx is None:
                continue
            aa = parse_int(row["orf_aa_len"], 0)
            key = (lid, feat)
            if key in pair_aa:
                if aa > pair_aa[key][hidx]:
                    pair_aa[key][hidx] = aa
                if row.get("clean_ref_comparison", "").strip().lower() == "ref_disrupted_hap_restored":
                    pair_restored[key][hidx] = 1
            if lid in l1_mask:
                fl = feat.lower()
                dom = row.get("hmmer_domain_hit", "")
                if ("orf1" in fl or "Transposase_22" in dom or "L1_ORF1" in dom) and aa >= 300:
                    l1_mask[lid][hidx] |= 1
                if ("orf2" in fl or "RVT_1" in dom or "Exo_endo_phos" in dom) and aa >= 1200:
                    l1_mask[lid][hidx] |= 2
    return pair_aa, pair_restored, l1_mask


def load_r3delta_traits(
    r3_orf_path: str,
    r3_catalog: Dict[str, dict],
    hap_to_idx: Dict[str, int],
) -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray], Dict[str, np.ndarray]]:
    """Load per-haplotype presence & both-intact L1 status for the 408 net-new R3 loci."""
    n_haps = len(hap_to_idx)
    presence: Dict[str, np.ndarray] = {lid: np.full(n_haps, -1, dtype=np.int8) for lid in r3_catalog}
    l1_mask: Dict[str, np.ndarray] = {lid: np.zeros(n_haps, dtype=np.int8) for lid in r3_catalog}
    span_arr: Dict[str, np.ndarray] = {lid: np.zeros(n_haps, dtype=np.int32) for lid in r3_catalog}

    with open_text(r3_orf_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            lid = row["locus_id"]
            if lid not in presence:
                continue
            hidx = hap_to_idx.get(row["id_full"])
            if hidx is None:
                continue
            pcall = row["presence_call"].strip().lower()
            sstate = row["structural_state"].strip().lower()
            if pcall == "technical_error" or sstate == "technical_error":
                code = 0
            elif pcall == "absent" or sstate in ("empty_site", "absent"):
                code = 1
            elif pcall == "present":
                code = 4
            else:
                code = 0
            if presence[lid][hidx] < 0 or code > presence[lid][hidx]:
                presence[lid][hidx] = code
            sp = parse_int(row.get("extracted_span", "0"), 0)
            if sp > span_arr[lid][hidx]:
                span_arr[lid][hidx] = sp

            if row.get("orf_status", "").lower() == "intact" and row.get("hmmer_domain_hit", "") not in ("", "NONE", "none"):
                aa = parse_int(row.get("orf_aa_len", "0"), 0)
                dom = row.get("hmmer_domain_hit", "")
                feat = row.get("feature_name", "").lower()
                if ("Transposase_22" in dom or "L1_ORF1" in dom or "orf1" in feat) and aa >= 300:
                    l1_mask[lid][hidx] |= 1
                if ("RVT_1" in dom or "Exo_endo_phos" in dom or "orf2" in feat) and aa >= 1200:
                    l1_mask[lid][hidx] |= 2
    return presence, l1_mask, span_arr


def load_hml2_scan_clusters(
    cl_path: str,
    hits_path: str,
    hap_to_idx: Dict[str, int],
) -> List[Tuple[dict, np.ndarray]]:
    """Build exact haplotype presence arrays for unbiased HML-2 scan polymorphic clusters."""
    clusters: Dict[str, dict] = {}
    with open_text(cl_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            clusters[row["cluster_id"]] = row

    # Map each hit to its nearest matching cluster on same chrom + type
    by_chrom_type: Dict[Tuple[str, str], List[Tuple[int, int, str]]] = defaultdict(list)
    for cid, row in clusters.items():
        by_chrom_type[(row["ref_chrom"], row["element_type"])].append(
            (parse_int(row["ref_start_min"]), parse_int(row["ref_end_max"]), cid)
        )

    n_haps = len(hap_to_idx)
    cl_vec: Dict[str, np.ndarray] = {cid: np.zeros(n_haps, dtype=np.int8) for cid in clusters}
    with open_text(hits_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            hid = row["haplotype_id"]
            if hid == "hg002v1#1":
                continue
            hidx = hap_to_idx.get(hid)
            if hidx is None:
                continue
            chrom = row["ref_chrom"]
            etype = row["element_type"]
            st = parse_int(row["ref_start"])
            en = parse_int(row["ref_end"])
            best_cid = None
            best_dist = 10000
            for c_st, c_en, cid in by_chrom_type.get((chrom, etype), []):
                if st <= c_en + 2000 and en >= c_st - 2000:
                    d = abs((st + en) // 2 - (c_st + c_en) // 2)
                    if d < best_dist:
                        best_dist = d
                        best_cid = cid
            if best_cid is not None:
                cl_vec[best_cid][hidx] = 1

    out = []
    for cid, row in sorted(clusters.items()):
        # Keep non-ref or polymorphic proviruses and non-ref solo-LTRs with >= 3 haps and <= 750 haps
        cnt = int(cl_vec[cid].sum())
        if cnt < 3 or cnt > n_haps - 4:
            continue
        if row["classification"] in (
            "NOVEL_NONREF_HML2_PROVIRUS",
            "NOVEL_NONREF_LTR5_HS_SOLO_LTR",
            "SOLO_LTR_TO_PROVIRUS_EXPANSION",
        ):
            out.append((row, cl_vec[cid]))
    return out


def compute_diploid_dosage(
    hap_vec: np.ndarray,
    donors: Sequence[str],
    donor_pair: Dict[str, Tuple[str, str]],
    hap_to_idx: Dict[str, int],
    chrom: str = "",
    donor_sex: Optional[Dict[str, str]] = None,
) -> np.ndarray:
    """Convert haplotype vector (-1=NA, 0, 1) -> diploid dosage (-1=NA, 0, 1, 2).

    On chrX, hemizygous males with one called X haplotype and one uncalled Y haplotype
    are coded as their called allele (0 or 1) rather than NA.
    """
    dosage = np.full(len(donors), -1, dtype=np.int8)
    is_chrx = chrom == "chrX"
    for i, d in enumerate(donors):
        h1, h2 = donor_pair[d]
        v1 = hap_vec[hap_to_idx[h1]]
        v2 = hap_vec[hap_to_idx[h2]]
        if v1 >= 0 and v2 >= 0:
            dosage[i] = v1 + v2
        elif is_chrx and (donor_sex is None or donor_sex.get(d, "NA") in ("M", "NA")):
            if v1 >= 0 and v2 < 0:
                dosage[i] = v1
            elif v2 >= 0 and v1 < 0:
                dosage[i] = v2
    return dosage


def is_flagship_rare(chrom: str, start: int, end: int) -> Optional[str]:
    mid = (start + end) // 2
    for fc, fpos, label in FLAGSHIP_RARE_COORDS:
        if chrom == fc and abs(mid - fpos) <= 5000:
            return label
    return None


def deduplicate_traits(
    traits: List[dict],
    hap_matrix: List[np.ndarray],
) -> Tuple[List[dict], List[np.ndarray]]:
    """Deduplicate nearly identical traits at the same genomic interval (|r| >= 0.99 within 2 kb).

    Priority: HERV_ORF_RESTORED > HERV_ORF_POLYMORPHIC_LOSS > METAVIRIDAE_CODING_POLY >
              HERV_PROVIRUS_STRUCTURAL > LINE1_INTACT_POLY > LINE1_ORF_RESTORED > POLYMORPHIC_SOLO_LTR.
    """
    prio = {
        "HERV_ORF_RESTORED": 0,
        "HERV_ORF_POLYMORPHIC_LOSS": 1,
        "METAVIRIDAE_CODING_POLY": 2,
        "HERV_PROVIRUS_STRUCTURAL": 3,
        "LINE1_INTACT_POLY": 4,
        "LINE1_ORF_RESTORED": 5,
        "POLYMORPHIC_SOLO_LTR": 6,
    }
    order = sorted(
        range(len(traits)),
        key=lambda i: (prio.get(traits[i]["trait_category"], 9), -traits[i]["n_called_haps"], traits[i]["trait_id"]),
    )
    kept_meta: List[dict] = []
    kept_vecs: List[np.ndarray] = []
    by_chrom: Dict[str, List[int]] = defaultdict(list)

    for idx in order:
        tr = traits[idx]
        vec = hap_matrix[idx]
        ch = tr["chrom"]
        st = tr["start"]
        en = tr["end"]
        is_dup = False
        for kidx in by_chrom[ch]:
            kt = kept_meta[kidx]
            if st <= kt["end"] + 2000 and en >= kt["start"] - 2000:
                # Only deduplicate within same element_class & same biological layer (coding vs structural)
                same_layer = (
                    (tr["trait_category"] == kt["trait_category"])
                    or (tr["element_class"] == kt["element_class"] and tr["contrast_mode"] == kt["contrast_mode"])
                )
                if not same_layer:
                    continue
                kv = kept_vecs[kidx]
                mask = (vec >= 0) & (kv >= 0)
                if mask.sum() >= 100:
                    a = vec[mask].astype(np.float64)
                    b = kv[mask].astype(np.float64)
                    sa = a.std()
                    sb = b.std()
                    if sa > 0 and sb > 0:
                        r = abs(float(np.corrcoef(a, b)[0, 1]))
                        if r >= 0.99:
                            kt["alias_trait_ids"] = (
                                kt["alias_trait_ids"] + ";" + tr["trait_id"]
                                if kt["alias_trait_ids"]
                                else tr["trait_id"]
                            )
                            is_dup = True
                            break
        if not is_dup:
            tr["alias_trait_ids"] = ""
            by_chrom[ch].append(len(kept_meta))
            kept_meta.append(tr)
            kept_vecs.append(vec)
    return kept_meta, kept_vecs


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Build 377-donor / 754-haplotype polymorphic retroelement genotype panel.")
    ap.add_argument("--clean-locus-summary", required=True)
    ap.add_argument("--clean-pfam-orfs", required=True)
    ap.add_argument("--clean-donor-burden", required=True)
    ap.add_argument("--v1-orf-records", required=True)
    ap.add_argument("--v1-locus-summary", required=True)
    ap.add_argument("--r3delta-orf-records", required=True)
    ap.add_argument("--r3delta-catalog", required=True)
    ap.add_argument("--main-catalog", required=True)
    ap.add_argument("--hml2-clusters", required=True)
    ap.add_argument("--hml2-hits", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--kgp-vcf-chr22", required=True)
    ap.add_argument("--mage-meta", required=True)
    ap.add_argument("--pheno-dir", required=True)
    ap.add_argument("--epigenome-samples-json", default="")
    ap.add_argument("--min-mac-haps", type=int, default=4, help="Minimum minor allele count in haplotypes (default 4)")
    ap.add_argument("--min-call-rate", type=float, default=0.80, help="Minimum haplotype call rate (default 0.80)")
    ap.add_argument("--max-segdup", type=float, default=0.10, help="Maximum segdup_max_frac (default 0.10)")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load canonical 377 donors and 754 haplotypes
    donors, haps, donor_pair = load_canonical_haplotypes_and_donors(args.clean_donor_burden, args.clean_pfam_orfs)
    hap_to_idx = {h: i for i, h in enumerate(haps)}
    n_haps = len(haps)
    print(f"[panel] Loaded {len(donors)} donors, {n_haps} haplotypes", file=sys.stderr)

    # 2. Load 1KGP VCF sample set & optional epigenome/FIRE sample sets
    kgp_vcf_samples: Set[str] = set()
    if args.kgp_vcf_chr22 and os.path.exists(args.kgp_vcf_chr22):
        import pysam
        vf = pysam.VariantFile(args.kgp_vcf_chr22)
        kgp_vcf_samples = set(vf.header.samples)
        vf.close()

    epigenome_samples: Set[str] = set()
    fire_asm_samples: Set[str] = set()
    if args.epigenome_samples_json and os.path.exists(args.epigenome_samples_json):
        with open(args.epigenome_samples_json) as f:
            epd = json.load(f)
            epigenome_samples = set(epd.get("epigenome_samples", []))
            fire_asm_samples = set(epd.get("fire_asm_samples", []))

    donor_meta_rows = build_donor_metadata(
        donors, args.kgp_ped, kgp_vcf_samples, epigenome_samples, fire_asm_samples, args.mage_meta, args.pheno_dir
    )
    donor_meta_path = os.path.join(args.outdir, "donor_metadata_377.tsv")
    with open(donor_meta_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(donor_meta_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(donor_meta_rows)

    # 3. Load catalog metadata & clean v2 locus summary
    main_cat = load_catalog_metadata([args.main_catalog])
    r3_cat = load_catalog_metadata([args.r3delta_catalog])
    v2_by_pair, v2_by_locus = load_clean_locus_summary(args.clean_locus_summary)

    # Identify all v1 locus summary rows for polymorphic solo-LTRs & structural HERVs
    v1_loc_rows: Dict[str, dict] = {}
    with open_text(args.v1_locus_summary) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            v1_loc_rows[row["locus_id"]] = row

    # Select candidate sets before streaming big files
    coding_pairs_herv_restored: List[dict] = []
    coding_pairs_herv_loss: List[dict] = []
    coding_pairs_meta: List[dict] = []
    coding_pairs_l1_restored: List[dict] = []
    l1_candidate_loci: Set[str] = set()

    for (lid, feat), row in v2_by_pair.items():
        sd = parse_float(row.get("segdup_max_frac", "0"))
        if sd > args.max_segdup:
            continue
        ec = row["element_class"]
        n_rest = parse_int(row.get("n_true_restored_haps", "0"))
        n_lost = parse_int(row.get("n_true_lost_haps", "0"))
        n_intact = parse_int(row.get("n_haplotypes_with_pfam_orf", "0"))
        ref_aa = parse_int(row.get("ref_core_max_aa", "0"))
        min_aa = parse_int(row.get("hap_min_aa", "0"))
        max_aa = parse_int(row.get("hap_max_aa", "0"))
        is_poly = row.get("is_polymorphic_coding", "").lower() in ("true", "1", "yes")

        if ec == "HERV_Retroviridae":
            if n_rest >= args.min_mac_haps and n_rest <= n_haps - args.min_mac_haps and max_aa >= 150 and (max_aa - ref_aa) >= 30:
                coding_pairs_herv_restored.append(row)
            elif ref_aa >= 150 and n_lost >= args.min_mac_haps and n_intact >= args.min_mac_haps:
                coding_pairs_herv_loss.append(row)
        elif ec == "LTR_Retrotransposon_Metaviridae":
            if is_poly or (min_aa > 0 and max_aa > min_aa) or (n_lost >= args.min_mac_haps and n_intact >= args.min_mac_haps):
                coding_pairs_meta.append(row)
        elif ec == "NonLTR_Retrotransposon_LINE1":
            # Track both full-length L1 candidates (ORF2 >= 1200 aa) and restored L1 ORFs
            if max_aa >= 1200 and n_intact >= args.min_mac_haps:
                l1_candidate_loci.add(lid)
            if n_rest >= args.min_mac_haps and n_rest <= n_haps - args.min_mac_haps and max_aa >= 300:
                coding_pairs_l1_restored.append(row)

    # Select structural HERV & polymorphic solo-LTR loci from v1_locus_summary
    polyltr_loci: List[str] = []
    herv_struct_loci: List[str] = []
    for lid, row in v1_loc_rows.items():
        cm = main_cat.get(lid, {})
        if cm.get("segdup_flag", "").lower() in ("true", "1", "yes", "segdup"):
            continue
        if lid in v2_by_locus and parse_float(v2_by_locus[lid].get("segdup_max_frac", "0")) > args.max_segdup:
            continue
        # Preserve POLYLTR_ as POLYMORPHIC_SOLO_LTR (never overwrite with HERV_PROVIRUS_STRUCTURAL)
        # Note: v1 structural_state labels non-ORF solo-LTRs as provirus when present, so check n_solo>=4 above.
        ec = row["element_class"]
        rstate = row["ref_state"]
        n_inter = parse_int(row["n_interrogated_haplotypes"])
        n_pres = parse_int(row["n_present_haplotypes"])
        n_abs = parse_int(row["n_biological_absent"])
        n_prov = parse_int(row["n_provirus"])
        n_solo = parse_int(row["n_solo_ltr"])

        min_inter_req = int((0.50 if cm.get("chrom", "") == "chrX" else args.min_call_rate) * n_haps)
        if n_inter < min_inter_req:
            continue
        if lid.startswith("POLYLTR_") or (rstate == "solo_ltr" and ec == "HERV_Retroviridae"):
            if n_pres >= args.min_mac_haps and n_abs >= args.min_mac_haps:
                polyltr_loci.append(lid)
            # Only also add to structural provirus if locus truly has BOTH solo_ltr and expanded provirus haplotypes
            if n_prov >= args.min_mac_haps and n_solo >= args.min_mac_haps:
                herv_struct_loci.append(lid)
        elif ec == "HERV_Retroviridae":
            if (n_prov >= args.min_mac_haps and (n_inter - n_prov) >= args.min_mac_haps) or (
                n_pres >= args.min_mac_haps and n_abs >= args.min_mac_haps
            ):
                herv_struct_loci.append(lid)

    target_pairs: Set[Tuple[str, str]] = {
        (r["locus_id"], r["feature_name"])
        for r in (coding_pairs_herv_restored + coding_pairs_herv_loss + coding_pairs_meta + coding_pairs_l1_restored)
    }
    target_v1_loci: Set[str] = (
        {lid for lid, _ in target_pairs}
        | l1_candidate_loci
        | set(polyltr_loci)
        | set(herv_struct_loci)
    )
    print(
        f"[panel] Scanning v1 ({len(target_v1_loci)} loci) & clean_v2 ({len(target_pairs)} coding pairs, {len(l1_candidate_loci)} L1 loci)...",
        file=sys.stderr,
    )

    v1_states = collapse_v1_states(args.v1_orf_records, target_v1_loci, hap_to_idx)
    pair_aa, pair_restored, l1_mask = load_clean_v2_orfs(args.clean_pfam_orfs, target_pairs, l1_candidate_loci, hap_to_idx)
    r3_pres, r3_l1_mask, r3_span = load_r3delta_traits(args.r3delta_orf_records, r3_cat, hap_to_idx)
    hml2_clusters = load_hml2_scan_clusters(args.hml2_clusters, args.hml2_hits, hap_to_idx)

    traits_meta: List[dict] = []
    traits_vecs: List[np.ndarray] = []

    def add_trait(
        trait_id: str,
        locus_id: str,
        trait_category: str,
        contrast_mode: str,
        allele1_def: str,
        allele0_def: str,
        chrom: str,
        start: int,
        end: int,
        strand: str,
        element_class: str,
        family: str,
        subfamily: str,
        gene_symbol: str,
        feature_name: str,
        gencode_gene: str,
        gencode_feature: str,
        segdup_frac: float,
        vec: np.ndarray,
        allow_rare_flagship: bool = False,
        notes: str = "",
    ) -> None:
        called = int((vec >= 0).sum())
        c1 = int((vec == 1).sum())
        c0 = int((vec == 0).sum())
        mac = min(c1, c0)
        call_rate = called / float(n_haps)
        req_rate = 0.50 if chrom == "chrX" else args.min_call_rate
        flag_lbl = is_flagship_rare(chrom, start, end) if allow_rare_flagship else None
        if call_rate < req_rate:
            return
        if mac < args.min_mac_haps and not flag_lbl:
            return
        if mac == 0:
            return
        maf = mac / float(called)
        af1 = c1 / float(called)
        tier = "flagship_rare" if (mac < args.min_mac_haps and flag_lbl) else ("common_maf5" if maf >= 0.05 else "lowfreq_maf1_5" if maf >= 0.01 else "rare_mac4")
        traits_meta.append({
            "trait_id": trait_id,
            "locus_id": locus_id,
            "trait_category": trait_category,
            "contrast_mode": contrast_mode,
            "panel_tier": tier,
            "allele1_def": allele1_def,
            "allele0_def": allele0_def,
            "chrom": chrom,
            "start": start,
            "end": end,
            "strand": strand,
            "element_class": element_class,
            "family": family,
            "subfamily": subfamily,
            "gene_symbol": gene_symbol,
            "feature_name": feature_name,
            "gencode_v41_gene": gencode_gene,
            "gencode_v41_feature": gencode_feature,
            "segdup_max_frac": f"{segdup_frac:.4f}",
            "n_called_haps": called,
            "n_allele1_haps": c1,
            "n_allele0_haps": c0,
            "af_allele1": f"{af1:.5f}",
            "maf": f"{maf:.5f}",
            "notes": (f"{flag_lbl}; {notes}".strip("; ") if flag_lbl else notes),
        })
        traits_vecs.append(vec.copy())

    # A1. HERV GRCh38-disrupted -> human-restored ORFs
    for row in coding_pairs_herv_restored:
        lid, feat = row["locus_id"], row["feature_name"]
        st = v1_states[lid]
        rest = pair_restored[(lid, feat)]
        aa = pair_aa[(lid, feat)]
        ref_aa = parse_int(row["ref_core_max_aa"])
        vec = np.full(n_haps, -1, dtype=np.int8)
        # Technical error -> NA; absent -> NA for conditional coding; present -> 1 if restored else 0
        present_mask = st >= 2
        vec[present_mask] = 0
        vec[(present_mask) & (rest == 1)] = 1
        # If clean_v2 found restored ORF even where v1 had state, trust clean_v2 restored
        vec[rest == 1] = 1
        vec[st == 0] = -1
        add_trait(
            trait_id=f"{lid}::{feat}::RESTORED_ORF",
            locus_id=lid,
            trait_category="HERV_ORF_RESTORED",
            contrast_mode="coding_conditional",
            allele1_def=f"restored_intact_{feat}_ORF(max={row['hap_max_aa']}aa_vs_ref={ref_aa}aa)",
            allele0_def=f"disrupted_{feat}_ORF",
            chrom=row["chrom"],
            start=parse_int(row["start"]),
            end=parse_int(row["end"]),
            strand=row["strand"],
            element_class=row["element_class"],
            family=row["family"],
            subfamily=row["subfamily"],
            gene_symbol=row["gene_symbol"],
            feature_name=feat,
            gencode_gene=row["gencode_v41_gene"],
            gencode_feature=row["gencode_v41_feature"],
            segdup_frac=parse_float(row["segdup_max_frac"]),
            vec=vec,
            notes=f"domains={row['top_domain_hits']}",
        )

    # A2. HERV reference-intact -> human-lost / truncated ORFs
    for row in coding_pairs_herv_loss:
        lid, feat = row["locus_id"], row["feature_name"]
        st = v1_states[lid]
        aa = pair_aa[(lid, feat)]
        ref_aa = parse_int(row["ref_core_max_aa"])
        thr = max(150, int(0.80 * ref_aa))
        vec = np.full(n_haps, -1, dtype=np.int8)
        present_mask = st >= 2
        vec[present_mask] = 0
        vec[(present_mask) & (aa >= thr)] = 1
        vec[aa >= thr] = 1
        vec[st == 0] = -1
        add_trait(
            trait_id=f"{lid}::{feat}::INTACT_VS_LOST",
            locus_id=lid,
            trait_category="HERV_ORF_POLYMORPHIC_LOSS",
            contrast_mode="coding_conditional",
            allele1_def=f"intact_{feat}_ORF(>={thr}aa,ref={ref_aa}aa)",
            allele0_def=f"disrupted_or_truncated_{feat}_ORF",
            chrom=row["chrom"],
            start=parse_int(row["start"]),
            end=parse_int(row["end"]),
            strand=row["strand"],
            element_class=row["element_class"],
            family=row["family"],
            subfamily=row["subfamily"],
            gene_symbol=row["gene_symbol"],
            feature_name=feat,
            gencode_gene=row["gencode_v41_gene"],
            gencode_feature=row["gencode_v41_feature"],
            segdup_frac=parse_float(row["segdup_max_frac"]),
            vec=vec,
            notes=f"domains={row['top_domain_hits']}",
        )

    # A3. Metaviridae length/coding polymorphism
    for row in coding_pairs_meta:
        lid, feat = row["locus_id"], row["feature_name"]
        st = v1_states[lid]
        aa = pair_aa[(lid, feat)]
        modal_aa = parse_int(row["hap_modal_aa"])
        if modal_aa <= 0:
            continue
        # Check non-modal length alleles (split longer vs shorter if both common, else non-modal vs modal)
        present_mask = (st >= 2) | (aa > 0)
        n_longer = int(((aa > modal_aa) & present_mask).sum())
        n_shorter = int(((aa > 0) & (aa < modal_aa) & present_mask).sum())
        n_lost = int(((aa == 0) & (st >= 2)).sum())
        if n_longer >= args.min_mac_haps:
            vec = np.full(n_haps, -1, dtype=np.int8)
            vec[present_mask] = 0
            vec[(present_mask) & (aa > modal_aa)] = 1
            vec[st == 0] = -1
            add_trait(
                trait_id=f"{lid}::{feat}::LONG_ISOFORM",
                locus_id=lid,
                trait_category="METAVIRIDAE_CODING_POLY",
                contrast_mode="coding_length",
                allele1_def=f"longer_than_modal_{modal_aa}aa(max={row['hap_max_aa']}aa)",
                allele0_def=f"modal_or_shorter_{modal_aa}aa",
                chrom=row["chrom"],
                start=parse_int(row["start"]),
                end=parse_int(row["end"]),
                strand=row["strand"],
                element_class=row["element_class"],
                family=row["family"],
                subfamily=row["subfamily"],
                gene_symbol=row["gene_symbol"],
                feature_name=feat,
                gencode_gene=row["gencode_v41_gene"],
                gencode_feature=row["gencode_v41_feature"],
                segdup_frac=parse_float(row["segdup_max_frac"]),
                vec=vec,
                notes=f"modal={modal_aa}aa;min={row['hap_min_aa']};max={row['hap_max_aa']}",
            )
        if (n_shorter + n_lost) >= args.min_mac_haps:
            vec = np.full(n_haps, -1, dtype=np.int8)
            vec[present_mask] = 0
            vec[(present_mask) & (aa < modal_aa)] = 1
            vec[st == 0] = -1
            add_trait(
                trait_id=f"{lid}::{feat}::SHORT_OR_TRUNC",
                locus_id=lid,
                trait_category="METAVIRIDAE_CODING_POLY",
                contrast_mode="coding_length",
                allele1_def=f"shorter_than_modal_{modal_aa}aa(min={row['hap_min_aa']}aa)",
                allele0_def=f"modal_or_longer_{modal_aa}aa",
                chrom=row["chrom"],
                start=parse_int(row["start"]),
                end=parse_int(row["end"]),
                strand=row["strand"],
                element_class=row["element_class"],
                family=row["family"],
                subfamily=row["subfamily"],
                gene_symbol=row["gene_symbol"],
                feature_name=feat,
                gencode_gene=row["gencode_v41_gene"],
                gencode_feature=row["gencode_v41_feature"],
                segdup_frac=parse_float(row["segdup_max_frac"]),
                vec=vec,
                notes=f"modal={modal_aa}aa;min={row['hap_min_aa']};max={row['hap_max_aa']}",
            )

    # B1. HERV Structural Provirus / Presence polymorphism (from v1)
    for lid in sorted(set(herv_struct_loci)):
        st = v1_states[lid]
        cm = main_cat.get(lid, {})
        v2r = v2_by_locus.get(lid, {})
        chrom = v2r.get("chrom", cm.get("chrom", ""))
        start = parse_int(v2r.get("start", str(cm.get("start", 0))))
        end = parse_int(v2r.get("end", str(cm.get("end", 0))))
        sd = parse_float(v2r.get("segdup_max_frac", "0"))
        # Provirus vs non-provirus (solo-LTR or empty)
        vec_p = np.full(n_haps, -1, dtype=np.int8)
        vec_p[st >= 1] = 0
        vec_p[st == 4] = 1
        add_trait(
            trait_id=f"{lid}::STRUCT::PROVIRUS",
            locus_id=lid,
            trait_category="HERV_PROVIRUS_STRUCTURAL",
            contrast_mode="structural_provirus",
            allele1_def="provirus_or_expanded_internal",
            allele0_def="solo_ltr_or_empty_site",
            chrom=chrom,
            start=start,
            end=end,
            strand=v2r.get("strand", cm.get("strand", "+")),
            element_class="HERV_Retroviridae",
            family=v2r.get("family", cm.get("family", "")),
            subfamily=v2r.get("subfamily", cm.get("subfamily", "")),
            gene_symbol=v2r.get("gene_symbol", cm.get("gene_symbol", "")),
            feature_name="structural_provirus",
            gencode_gene=v2r.get("gencode_v41_gene", ""),
            gencode_feature=v2r.get("gencode_v41_feature", ""),
            segdup_frac=sd,
            vec=vec_p,
        )
        # Also element presence vs empty site if biologically absent in >= min_mac_haps
        if int((st == 1).sum()) >= args.min_mac_haps and int((st >= 2).sum()) >= args.min_mac_haps:
            vec_e = np.full(n_haps, -1, dtype=np.int8)
            vec_e[st == 1] = 0
            vec_e[st >= 2] = 1
            add_trait(
                trait_id=f"{lid}::STRUCT::PRESENT",
                locus_id=lid,
                trait_category="HERV_PROVIRUS_STRUCTURAL",
                contrast_mode="structural_presence",
                allele1_def="element_present(provirus_or_solo_ltr)",
                allele0_def="empty_site_absent",
                chrom=chrom,
                start=start,
                end=end,
                strand=v2r.get("strand", cm.get("strand", "+")),
                element_class="HERV_Retroviridae",
                family=v2r.get("family", cm.get("family", "")),
                subfamily=v2r.get("subfamily", cm.get("subfamily", "")),
                gene_symbol=v2r.get("gene_symbol", cm.get("gene_symbol", "")),
                feature_name="structural_presence",
                gencode_gene=v2r.get("gencode_v41_gene", ""),
                gencode_feature=v2r.get("gencode_v41_feature", ""),
                segdup_frac=sd,
                vec=vec_e,
            )

    # B1b. Unbiased HML-2 Scan non-ref proviruses & solo-LTRs (catches Xq21.33, 8q11.23, etc.)
    for crow, vec in hml2_clusters:
        cid = crow["cluster_id"]
        etype = crow["element_type"]
        cat = "HERV_PROVIRUS_STRUCTURAL" if etype == "HML2_PROVIRUS" else "POLYMORPHIC_SOLO_LTR"
        cmode = "structural_provirus" if etype == "HML2_PROVIRUS" else "structural_presence"
        add_trait(
            trait_id=f"{cid}::HML2SCAN::{etype}",
            locus_id=crow.get("matched_catalog_id") or cid,
            trait_category=cat,
            contrast_mode=cmode,
            allele1_def=f"{etype}_present({crow['classification']})",
            allele0_def="absent_in_hml2_scan",
            chrom=crow["ref_chrom"],
            start=parse_int(crow["ref_start_min"]),
            end=parse_int(crow["ref_end_max"]),
            strand="+",
            element_class="HERV_Retroviridae",
            family="HML-2",
            subfamily="LTR5_Hs",
            gene_symbol="",
            feature_name=etype.lower(),
            gencode_gene="",
            gencode_feature="",
            segdup_frac=0.0,
            vec=vec,
            notes=f"hml2_scan;median_span={crow['median_asm_span']}",
        )

    # B2. Polymorphic Solo-LTRs (all HERV families + HML-2 LTR5_Hs highlight)
    for lid in sorted(set(polyltr_loci)):
        st = v1_states[lid]
        cm = main_cat.get(lid, {})
        v2r = v2_by_locus.get(lid, {})
        vec = np.full(n_haps, -1, dtype=np.int8)
        vec[st == 1] = 0
        vec[st >= 2] = 1
        add_trait(
            trait_id=f"{lid}::SOLOLTR::PRESENT",
            locus_id=lid,
            trait_category="POLYMORPHIC_SOLO_LTR",
            contrast_mode="structural_presence",
            allele1_def="solo_ltr_present",
            allele0_def="empty_site_absent",
            chrom=cm.get("chrom", v2r.get("chrom", "")),
            start=parse_int(str(cm.get("start", v2r.get("start", 0)))),
            end=parse_int(str(cm.get("end", v2r.get("end", 0)))),
            strand=cm.get("strand", "+"),
            element_class="HERV_Retroviridae",
            family=cm.get("family", ""),
            subfamily=cm.get("subfamily", ""),
            gene_symbol=cm.get("gene_symbol", ""),
            feature_name="solo_ltr_presence",
            gencode_gene=v2r.get("gencode_v41_gene", ""),
            gencode_feature=v2r.get("gencode_v41_feature", ""),
            segdup_frac=parse_float(v2r.get("segdup_max_frac", "0")),
            vec=vec,
        )

    # B3. Polymorphic Replication-Competent (Both-Intact ORF1p+ORF2p) LINE-1 (Main v2 + R3 delta)
    for lid in sorted(l1_candidate_loci):
        st = v1_states[lid]
        mask = l1_mask[lid]
        v2r = v2_by_locus.get(lid, {})
        cm = main_cat.get(lid, {})
        vec = np.full(n_haps, -1, dtype=np.int8)
        vec[st >= 1] = 0
        vec[mask == 3] = 1
        vec[st == 0] = -1
        add_trait(
            trait_id=f"{lid}::L1_BOTH_INTACT",
            locus_id=lid,
            trait_category="LINE1_INTACT_POLY",
            contrast_mode="l1_intact_carrier",
            allele1_def="both_intact_L1(ORF1p>=300aa_and_ORF2p>=1200aa)",
            allele0_def="absent_or_non_intact_L1",
            chrom=v2r.get("chrom", cm.get("chrom", "")),
            start=parse_int(v2r.get("start", str(cm.get("start", 0)))),
            end=parse_int(v2r.get("end", str(cm.get("end", 0)))),
            strand=v2r.get("strand", cm.get("strand", "+")),
            element_class="NonLTR_Retrotransposon_LINE1",
            family="LINE-1",
            subfamily=v2r.get("subfamily", cm.get("subfamily", "L1HS")),
            gene_symbol=v2r.get("gene_symbol", ""),
            feature_name="L1_ORF1p_ORF2p_both_intact",
            gencode_gene=v2r.get("gencode_v41_gene", ""),
            gencode_feature=v2r.get("gencode_v41_feature", ""),
            segdup_frac=parse_float(v2r.get("segdup_max_frac", "0")),
            vec=vec,
        )

    # B3b. R3 net-new delta 408 loci (144 new both-intact L1HS + 3 new LTR5_Hs solo-LTRs + flagship genic L1s!)
    for lid, cm in sorted(r3_cat.items()):
        if cm.get("segdup_flag", "").lower() in ("true", "1", "yes", "segdup"):
            continue
        pr = r3_pres[lid]
        lm = r3_l1_mask[lid]
        ec = cm["element_class"]
        if ec == "NonLTR_Retrotransposon_LINE1":
            vec = np.full(n_haps, -1, dtype=np.int8)
            vec[pr >= 1] = 0
            vec[lm == 3] = 1
            vec[pr == 0] = -1
            add_trait(
                trait_id=f"{lid}::R3DELTA::L1_BOTH_INTACT",
                locus_id=lid,
                trait_category="LINE1_INTACT_POLY",
                contrast_mode="l1_intact_carrier",
                allele1_def="r3delta_both_intact_L1(ORF1p>=300aa_and_ORF2p>=1200aa)",
                allele0_def="absent_or_non_intact_L1",
                chrom=cm["chrom"],
                start=cm["start"],
                end=cm["end"],
                strand=cm["strand"],
                element_class=ec,
                family="LINE-1",
                subfamily=cm["subfamily"],
                gene_symbol=cm["gene_symbol"],
                feature_name="L1_ORF1p_ORF2p_both_intact",
                gencode_gene="",
                gencode_feature="",
                segdup_frac=0.0,
                vec=vec,
                allow_rare_flagship=True,
                notes="r3_netnew_delta",
            )
        elif ec == "HERV_Retroviridae" and "LTR5_Hs" in (cm.get("subfamily", "") + cm.get("ltr_rmsk_names", "") + cm.get("notes", "")):
            vec = np.full(n_haps, -1, dtype=np.int8)
            vec[pr == 1] = 0
            vec[pr >= 2] = 1
            vec[pr == 0] = -1
            add_trait(
                trait_id=f"{lid}::R3DELTA::LTR5HS_SOLO",
                locus_id=lid,
                trait_category="POLYMORPHIC_SOLO_LTR",
                contrast_mode="structural_presence",
                allele1_def="nonref_LTR5_Hs_solo_ltr_present",
                allele0_def="empty_site_absent",
                chrom=cm["chrom"],
                start=cm["start"],
                end=cm["end"],
                strand=cm["strand"],
                element_class="HERV_Retroviridae",
                family="HML-2",
                subfamily="LTR5_Hs",
                gene_symbol=cm["gene_symbol"],
                feature_name="solo_ltr_presence",
                gencode_gene="",
                gencode_feature="",
                segdup_frac=0.0,
                vec=vec,
                notes="r3_netnew_delta_kcon_solo_ltr",
            )

    # B4. GRCh38-disrupted -> human-restored LINE-1 ORFs
    for row in coding_pairs_l1_restored:
        lid, feat = row["locus_id"], row["feature_name"]
        st = v1_states[lid]
        rest = pair_restored[(lid, feat)]
        vec = np.full(n_haps, -1, dtype=np.int8)
        present_mask = st >= 2
        vec[present_mask] = 0
        vec[(present_mask) & (rest == 1)] = 1
        vec[rest == 1] = 1
        vec[st == 0] = -1
        add_trait(
            trait_id=f"{lid}::{feat}::L1_RESTORED_ORF",
            locus_id=lid,
            trait_category="LINE1_ORF_RESTORED",
            contrast_mode="coding_conditional",
            allele1_def=f"restored_intact_{feat}(max={row['hap_max_aa']}aa_vs_ref={row['ref_core_max_aa']}aa)",
            allele0_def=f"disrupted_{feat}",
            chrom=row["chrom"],
            start=parse_int(row["start"]),
            end=parse_int(row["end"]),
            strand=row["strand"],
            element_class=row["element_class"],
            family=row["family"],
            subfamily=row["subfamily"],
            gene_symbol=row["gene_symbol"],
            feature_name=feat,
            gencode_gene=row["gencode_v41_gene"],
            gencode_feature=row["gencode_v41_feature"],
            segdup_frac=parse_float(row["segdup_max_frac"]),
            vec=vec,
            notes=f"domains={row['top_domain_hits']}",
        )

    print(f"[panel] Pre-dedup traits: {len(traits_meta)}", file=sys.stderr)
    traits_meta, traits_vecs = deduplicate_traits(traits_meta, traits_vecs)
    print(f"[panel] Post-dedup traits: {len(traits_meta)}", file=sys.stderr)

    # Sort canonically by chrom & start
    chrom_order = {f"chr{i}": i for i in range(1, 23)}
    chrom_order.update({"chrX": 23, "chrY": 24, "chrM": 25})
    sort_idx = sorted(
        range(len(traits_meta)),
        key=lambda i: (chrom_order.get(traits_meta[i]["chrom"], 99), traits_meta[i]["start"], traits_meta[i]["trait_id"]),
    )
    traits_meta = [traits_meta[i] for i in sort_idx]
    traits_vecs = [traits_vecs[i] for i in sort_idx]

    # Write trait catalog TSV
    cat_out = os.path.join(args.outdir, "polymorphic_traits_catalog.tsv")
    with open(cat_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(traits_meta[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(traits_meta)

    # Write haplotype genotype matrix (gzipped TSV)
    hap_out = os.path.join(args.outdir, "haplotype_genotypes_754.tsv.gz")
    with gzip.open(hap_out, "wt", encoding="utf-8") as f:
        f.write("trait_id\t" + "\t".join(haps) + "\n")
        for tr, vec in zip(traits_meta, traits_vecs):
            vals = ["NA" if v < 0 else str(int(v)) for v in vec]
            f.write(tr["trait_id"] + "\t" + "\t".join(vals) + "\n")

    # Write diploid donor dosage matrix (gzipped TSV) + compute donor-level aggregate burdens
    dip_out = os.path.join(args.outdir, "donor_dosage_377.tsv.gz")
    burdens: Dict[str, np.ndarray] = {
        "BURDEN_HERV_RESTORED_ORFS": np.zeros(len(donors), dtype=np.int32),
        "BURDEN_HERV_INTACT_POLY_ORFS": np.zeros(len(donors), dtype=np.int32),
        "BURDEN_HERV_PROVIRUS_POLY": np.zeros(len(donors), dtype=np.int32),
        "BURDEN_POLYLTR_ALL": np.zeros(len(donors), dtype=np.int32),
        "BURDEN_POLYLTR_HML2_LTR5HS": np.zeros(len(donors), dtype=np.int32),
        "BURDEN_L1_BOTH_INTACT_POLY": np.zeros(len(donors), dtype=np.int32),
        "BURDEN_METAVIRIDAE_NONMODAL": np.zeros(len(donors), dtype=np.int32),
    }
    donor_sex_map = {r["sample_id"]: r["sex"] for r in donor_meta_rows}
    with gzip.open(dip_out, "wt", encoding="utf-8") as f:
        f.write("trait_id\t" + "\t".join(donors) + "\n")
        for tr, vec in zip(traits_meta, traits_vecs):
            dos = compute_diploid_dosage(vec, donors, donor_pair, hap_to_idx, chrom=tr["chrom"], donor_sex=donor_sex_map)
            vals = ["NA" if v < 0 else str(int(v)) for v in dos]
            f.write(tr["trait_id"] + "\t" + "\t".join(vals) + "\n")
            pos = np.where(dos > 0, dos, 0)
            cat = tr["trait_category"]
            if cat == "HERV_ORF_RESTORED":
                burdens["BURDEN_HERV_RESTORED_ORFS"] += pos
            elif cat == "HERV_ORF_POLYMORPHIC_LOSS":
                burdens["BURDEN_HERV_INTACT_POLY_ORFS"] += pos
            elif cat == "HERV_PROVIRUS_STRUCTURAL":
                burdens["BURDEN_HERV_PROVIRUS_POLY"] += pos
            elif cat == "POLYMORPHIC_SOLO_LTR":
                burdens["BURDEN_POLYLTR_ALL"] += pos
                if tr["family"] == "HML-2" or tr["subfamily"] == "LTR5_Hs":
                    burdens["BURDEN_POLYLTR_HML2_LTR5HS"] += pos
            elif cat == "LINE1_INTACT_POLY":
                burdens["BURDEN_L1_BOTH_INTACT_POLY"] += pos
            elif cat == "METAVIRIDAE_CODING_POLY":
                burdens["BURDEN_METAVIRIDAE_NONMODAL"] += pos

    # Write donor aggregate burdens TSV
    burden_out = os.path.join(args.outdir, "donor_poly_burdens_377.tsv")
    bkeys = list(burdens.keys())
    with open(burden_out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample_id"] + bkeys)
        for i, d in enumerate(donors):
            w.writerow([d] + [int(burdens[k][i]) for k in bkeys])

    # Summary JSON
    cat_counts = Counter(t["trait_category"] for t in traits_meta)
    tier_counts = Counter(t["panel_tier"] for t in traits_meta)
    class_counts = Counter(t["element_class"] for t in traits_meta)
    summary = {
        "n_donors": len(donors),
        "n_haplotypes": n_haps,
        "n_traits_total": len(traits_meta),
        "by_trait_category": dict(cat_counts),
        "by_panel_tier": dict(tier_counts),
        "by_element_class": dict(class_counts),
        "donor_overlaps": {
            "in_1kgp_vcf": sum(r["in_1kgp_vcf"] for r in donor_meta_rows),
            "in_hprc_epigenome": sum(r["in_hprc_epigenome"] for r in donor_meta_rows),
            "in_fire_asm": sum(r["in_fire_asm"] for r in donor_meta_rows),
            "in_mage": sum(r["in_mage"] for r in donor_meta_rows),
            "mandage_ebv": sum(r["mandage_ebv"] != "NA" for r in donor_meta_rows),
            "houldcroft_ebv": sum(r["houldcroft_ebv"] != "NA" for r in donor_meta_rows),
            "im_igrowth": sum(r["im_igrowth"] != "NA" for r in donor_meta_rows),
            "takacova_dox": sum(r["takacova_dox"] != "NA" for r in donor_meta_rows),
        },
    }
    with open(os.path.join(args.outdir, "genotype_panel_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
