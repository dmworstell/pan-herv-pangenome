#!/usr/bin/env python3
"""
Pax 1KGP 30x trans-ancestry LD & credible-set PIP audit for pan-HERV structural leads.

Computes exact signed r and r^2 across ALL, EUR, AFR, EAS, SAS, and AMR between
our phased HPRC R2+R3 structural retroelement genotypes (from pan_herv_v1.0 VCF)
and:
  1. Every variant in Open Targets v4 95% credible sets (GWAS & QTL)
  2. Regional comparator peak SNPs (LACTB vs TPM1 peaks on chr15; canonical PLA2R1
     MN leads on chr2; canonical CCDC92/ZNF664 leads on chr12; canonical LPA leads
     on chr6; chr4 CAD/PlatCount/PDE5A credible-set variants).

Also computes per-credible-set cumulative PIP captured by variants in tight EUR
and AFR LD with the structural retroelement.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pysam


LEAD_TO_TRAIT_ID = {
    "HML2_SCAN_00010": "HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR",
    "CURATED_PNMA8B_pG163S": "CURATED_PNMA8B::capsid::LONG_ISOFORM",
    "LTR5_Hs_chr4_platelet": "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT",
    "HERVE_LTR2_chr3_CFAP91": "POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT",
    "HML2_19q13_12_ZNF585A": "GEVE_HML-2_chr19_37109545::gag::INTACT_VS_LOST",
    "HML2_SCAN_00008_DDX55": "HML2_SCAN_00008::HML2SCAN::HML2_SOLO_LTR",
    "POLYLTR_LTR36_chr18_DLGAP1": "POLYLTR_LTR36_chr18_4813632::SOLOLTR::PRESENT",
    "POLYLTR_MLT1A1_chr2_LY75": "POLYLTR_MLT1A1_chr2_159998933::SOLOLTR::PRESENT",
    "HML2_SCAN_00020_chr6": "HML2_SCAN_00020::HML2SCAN::HML2_SOLO_LTR",
    "POLYLTR_LTR5_Hs_chr11_FOLR1": "POLYLTR_LTR5_Hs_chr11_72164373::SOLOLTR::PRESENT",
}


def load_superpops(ped_path: str) -> dict[str, str]:
    pop_map: dict[str, str] = {}
    with open(ped_path) as f:
        header = None
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            if header is None and any(x.lower() in ("sampleid", "sample", "iid", "superpopulation", "superpop") for x in parts):
                header = [x.lower() for x in parts]
                continue
            if header:
                row = dict(zip(header, parts))
                sid = row.get("sampleid") or row.get("sample") or row.get("iid") or parts[1]
                sp = row.get("superpopulation") or row.get("superpop") or row.get("super_pop") or parts[-1]
                pop_map[sid] = sp
            else:
                if len(parts) >= 2:
                    pop_map[parts[0]] = parts[-1]
    return pop_map


def load_pan_herv_traits(vcf_path: str, wanted_ids: set[str]) -> tuple[list[str], dict[str, dict[str, Any]]]:
    """Load diploid dosages (0/1/2) & locus metadata for wanted trait IDs."""
    samples: list[str] = []
    traits: dict[str, dict[str, Any]] = {}
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.strip().split("\t")[9:]
                continue
            parts = line.rstrip("\n").split("\t")
            tid = parts[2]
            if tid not in wanted_ids or tid in traits:
                continue
            chrom, pos = parts[0], int(parts[1])
            dos = {}
            for s, gt_field in zip(samples, parts[9:]):
                gt = gt_field.split(":")[0]
                if "." in gt:
                    continue
                alleles = gt.replace("|", "/").split("/")
                if len(alleles) == 2 and alleles[0].isdigit() and alleles[1].isdigit():
                    dos[s] = int(alleles[0]) + int(alleles[1])
            traits[tid] = {
                "trait_id": tid,
                "chrom": chrom,
                "pos": pos,
                "dosage": dos,
            }
    return samples, traits


def find_1kgp_vcf(vcf_dir: str, chrom: str) -> str:
    c = chrom if chrom.startswith("chr") else f"chr{chrom}"
    for fn in sorted(os.listdir(vcf_dir)):
        if fn.endswith(".vcf.gz") and f".{c}." in fn and "panel" in fn:
            return os.path.join(vcf_dir, fn)
    for fn in sorted(os.listdir(vcf_dir)):
        if fn.endswith(".vcf.gz") and f".{c}." in fn:
            return os.path.join(vcf_dir, fn)
    raise FileNotFoundError(f"No 1KGP VCF found for {c} in {vcf_dir}")


def pearson_r_r2(x: np.ndarray, y: np.ndarray) -> tuple[float | None, float | None, int]:
    n = len(x)
    if n < 10:
        return None, None, n
    sx = float(np.std(x))
    sy = float(np.std(y))
    if sx == 0.0 or sy == 0.0:
        return None, None, n
    r = float(np.corrcoef(x, y)[0, 1])
    if math.isnan(r):
        return None, None, n
    return round(r, 4), round(r * r, 4), n


def compute_ld_by_superpop(
    sv_dos: dict[str, int],
    snp_dos: dict[str, int],
    pop_map: dict[str, str],
) -> dict[str, Any]:
    common = sorted(set(sv_dos.keys()) & set(snp_dos.keys()))
    out: dict[str, Any] = {}
    groups = {"ALL": common}
    for sp in ("EUR", "AFR", "EAS", "SAS", "AMR"):
        groups[sp] = [s for s in common if pop_map.get(s) == sp]
    for g, s_list in groups.items():
        if len(s_list) < 10:
            out[g] = {"n": len(s_list), "r": None, "r2": None, "af_sv": None, "af_snp": None}
            continue
        xv = np.array([sv_dos[s] for s in s_list], dtype=float)
        yv = np.array([snp_dos[s] for s in s_list], dtype=float)
        r, r2, n = pearson_r_r2(xv, yv)
        out[g] = {
            "n": n,
            "r": r,
            "r2": r2,
            "af_sv": round(float(np.mean(xv) / 2.0), 4),
            "af_snp": round(float(np.mean(yv) / 2.0), 4),
        }
    return out


def fetch_snp_dosages(
    vf: pysam.VariantFile,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    target_samples: list[str],
) -> tuple[dict[str, int] | None, str | None, str | None, str | None]:
    """Fetch diploid ALT dosage from 1KGP VCF at chrom:pos matching ref/alt (or fallback to pos match)."""
    c = chrom if chrom.startswith("chr") else f"chr{chrom}"
    best_rec = None
    fallback_rec = None
    try:
        it = vf.fetch(c, max(0, pos - 2), pos + 2)
    except ValueError:
        c_no = c.replace("chr", "")
        it = vf.fetch(c_no, max(0, pos - 2), pos + 2)
    for rec in it:
        if rec.pos == pos:
            r_ref = rec.ref
            r_alts = list(rec.alts or [])
            if r_ref == ref and alt in r_alts:
                best_rec = (rec, r_alts.index(alt) + 1)
                break
            if r_ref == alt and ref in r_alts:
                # Flipped orientation relative to query; still exact site
                best_rec = (rec, r_alts.index(ref) + 1)
                break
            if fallback_rec is None and len(r_alts) >= 1:
                fallback_rec = (rec, 1)
        elif abs(rec.pos - pos) <= 1 and len(ref) != len(alt):
            # Indel left-normalization offset by 1 bp
            r_ref = rec.ref
            r_alts = list(rec.alts or [])
            if (len(r_ref) - len(r_alts[0])) == (len(ref) - len(alt)) if r_alts else False:
                if fallback_rec is None:
                    fallback_rec = (rec, 1)

    chosen = best_rec or fallback_rec
    if chosen is None:
        return None, None, None, None
    rec, alt_idx = chosen
    dos: dict[str, int] = {}
    for s in target_samples:
        gt = rec.samples[s].get("GT")
        if gt is None or None in gt or len(gt) != 2:
            continue
        dos[s] = int(gt[0] == alt_idx) + int(gt[1] == alt_idx)
    return dos, rec.id, rec.ref, (rec.alts[alt_idx - 1] if rec.alts else "")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pan-herv-vcf", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--credset-tsv", required=True)
    ap.add_argument("--extra-tsv", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    pop_map = load_superpops(args.kgp_ped)
    wanted_tids = set(LEAD_TO_TRAIT_ID.values())
    samples, traits = load_pan_herv_traits(args.pan_herv_vcf, wanted_tids)
    print(f"Loaded {len(traits)}/{len(wanted_tids)} pan-HERV traits across {len(samples)} donors.", file=sys.stderr)
    for k, tid in LEAD_TO_TRAIT_ID.items():
        if tid not in traits:
            print(f"  WARNING: missing trait {k} -> {tid}", file=sys.stderr)

    # Read credible set rows + extra comparator rows
    cs_rows = []
    with open(args.credset_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cs_rows.append(r)
    extra_rows = []
    with open(args.extra_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            extra_rows.append(r)

    # Collect all unique (chrom, pos, ref, alt) to fetch per chromosome
    by_chrom_queries: dict[str, set[tuple[int, str, str]]] = defaultdict(set)
    for r in cs_rows:
        c = r["chrom"] if r["chrom"].startswith("chr") else f"chr{r['chrom']}"
        by_chrom_queries[c].add((int(r["pos"]), r["ref"], r["alt"]))
    for r in extra_rows:
        c = r["chrom"] if r["chrom"].startswith("chr") else f"chr{r['chrom']}"
        by_chrom_queries[c].add((int(r["pos38"]), r["ref"], r["alt"]))

    # Fetch 1KGP dosages once per unique variant
    snp_cache: dict[tuple[str, int, str, str], tuple[dict[str, int] | None, str | None, str | None, str | None]] = {}
    for chrom, qset in sorted(by_chrom_queries.items()):
        vcf_path = find_1kgp_vcf(args.vcf_dir, chrom)
        vf = pysam.VariantFile(vcf_path)
        vcf_samples = set(vf.header.samples)
        overlap_samples = [s for s in samples if s in vcf_samples]
        print(f"[{chrom}] {len(qset)} unique variants; overlap={len(overlap_samples)} donors in {os.path.basename(vcf_path)}", file=sys.stderr)
        for pos, ref, alt in sorted(qset):
            snp_cache[(chrom, pos, ref, alt)] = fetch_snp_dosages(vf, chrom, pos, ref, alt, overlap_samples)
        vf.close()

    # 1. Score every credible-set variant against its lead structural retroelement
    cs_scored = []
    by_cs_group: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in cs_rows:
        lead = r["lead"]
        tid = LEAD_TO_TRAIT_ID.get(lead)
        if not tid or tid not in traits:
            continue
        sv = traits[tid]
        c = r["chrom"] if r["chrom"].startswith("chr") else f"chr{r['chrom']}"
        pos = int(r["pos"])
        dos, vcf_id, vref, valt = snp_cache[(c, pos, r["ref"], r["alt"])]
        if dos is None:
            ld = {g: {"n": 0, "r": None, "r2": None, "af_sv": None, "af_snp": None} for g in ("ALL", "EUR", "AFR", "EAS", "SAS", "AMR")}
        else:
            ld = compute_ld_by_superpop(sv["dosage"], dos, pop_map)
        pip = float(r["pip"]) if r["pip"] not in ("", "NA", "None") else 0.0
        rec = {
            "lead": lead,
            "trait_id": tid,
            "cs_label": r["cs_label"],
            "studyLocusId": r["studyLocusId"],
            "variant_id_ot": r["variant_id_ot"],
            "rsid": r["rsid"],
            "chrom": c,
            "pos": pos,
            "dist_to_sv_bp": pos - sv["pos"],
            "ref": r["ref"],
            "alt": r["alt"],
            "vcf_ref_alt": f"{vref}/{valt}" if vref else "MISSING",
            "pip": pip,
            "r_ALL": ld["ALL"]["r"],
            "r2_ALL": ld["ALL"]["r2"],
            "r_EUR": ld["EUR"]["r"],
            "r2_EUR": ld["EUR"]["r2"],
            "r_AFR": ld["AFR"]["r"],
            "r2_AFR": ld["AFR"]["r2"],
            "r2_EAS": ld["EAS"]["r2"],
            "r2_SAS": ld["SAS"]["r2"],
            "r2_AMR": ld["AMR"]["r2"],
            "af_sv_EUR": ld["EUR"]["af_sv"],
            "af_sv_AFR": ld["AFR"]["af_sv"],
            "af_snp_EUR": ld["EUR"]["af_snp"],
            "af_snp_AFR": ld["AFR"]["af_snp"],
        }
        cs_scored.append(rec)
        by_cs_group[(lead, r["cs_label"], r["studyLocusId"])].append(rec)

    # Aggregate cumulative PIP per credible set!
    cs_summary = []
    for (lead, cs_label, slid), items in sorted(by_cs_group.items()):
        tot_pip = sum(x["pip"] for x in items)
        pip_eur90 = sum(x["pip"] for x in items if (x["r2_EUR"] or 0.0) >= 0.90)
        pip_eur80 = sum(x["pip"] for x in items if (x["r2_EUR"] or 0.0) >= 0.80)
        pip_afr75 = sum(x["pip"] for x in items if (x["r2_AFR"] or 0.0) >= 0.75)
        pip_afr50 = sum(x["pip"] for x in items if (x["r2_AFR"] or 0.0) >= 0.50)
        pip_both_eur90_afr75 = sum(
            x["pip"] for x in items if (x["r2_EUR"] or 0.0) >= 0.90 and (x["r2_AFR"] or 0.0) >= 0.75
        )
        pip_within_2kb = sum(x["pip"] for x in items if abs(x["dist_to_sv_bp"]) <= 2000)
        top_v = max(items, key=lambda x: x["pip"])
        cs_summary.append({
            "lead": lead,
            "cs_label": cs_label,
            "studyLocusId": slid,
            "n_variants": len(items),
            "total_pip_in_table": round(tot_pip, 4),
            "cum_pip_r2EUR_ge_090": round(pip_eur90, 4),
            "cum_pip_r2EUR_ge_080": round(pip_eur80, 4),
            "cum_pip_r2AFR_ge_075": round(pip_afr75, 4),
            "cum_pip_r2AFR_ge_050": round(pip_afr50, 4),
            "cum_pip_EUR90_AND_AFR75": round(pip_both_eur90_afr75, 4),
            "cum_pip_within_2kb": round(pip_within_2kb, 4),
            "top_pip_rsid": top_v["rsid"],
            "top_pip": round(top_v["pip"], 4),
            "top_pip_dist_bp": top_v["dist_to_sv_bp"],
            "top_pip_r2_EUR": top_v["r2_EUR"],
            "top_pip_r2_AFR": top_v["r2_AFR"],
        })

    # 2. Score every extra comparator / peak variant against its lead structural retroelement
    extra_scored = []
    for r in extra_rows:
        lead = r["lead"]
        tid = LEAD_TO_TRAIT_ID.get(lead)
        if not tid or tid not in traits:
            continue
        sv = traits[tid]
        c = r["chrom"] if r["chrom"].startswith("chr") else f"chr{r['chrom']}"
        pos = int(r["pos38"])
        dos, vcf_id, vref, valt = snp_cache[(c, pos, r["ref"], r["alt"])]
        if dos is None:
            ld = {g: {"n": 0, "r": None, "r2": None, "af_sv": None, "af_snp": None} for g in ("ALL", "EUR", "AFR", "EAS", "SAS", "AMR")}
        else:
            ld = compute_ld_by_superpop(sv["dosage"], dos, pop_map)
        extra_scored.append({
            "lead": lead,
            "role": r["role"],
            "rsid": r["rsid"],
            "chrom": c,
            "pos38": pos,
            "dist_to_sv_bp": pos - sv["pos"],
            "ref": r["ref"],
            "alt": r["alt"],
            "vcf_ref_alt": f"{vref}/{valt}" if vref else "MISSING",
            "n_ALL": ld["ALL"]["n"],
            "r_ALL": ld["ALL"]["r"],
            "r2_ALL": ld["ALL"]["r2"],
            "n_EUR": ld["EUR"]["n"],
            "r_EUR": ld["EUR"]["r"],
            "r2_EUR": ld["EUR"]["r2"],
            "n_AFR": ld["AFR"]["n"],
            "r_AFR": ld["AFR"]["r"],
            "r2_AFR": ld["AFR"]["r2"],
            "r2_EAS": ld["EAS"]["r2"],
            "r2_SAS": ld["SAS"]["r2"],
            "r2_AMR": ld["AMR"]["r2"],
            "af_sv_EUR": ld["EUR"]["af_sv"],
            "af_snp_EUR": ld["EUR"]["af_snp"],
            "af_sv_AFR": ld["AFR"]["af_sv"],
            "af_snp_AFR": ld["AFR"]["af_snp"],
        })

    # Write TSVs + JSON
    def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            return
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(out_dir / "credset_variants_pax_ld.tsv", cs_scored)
    write_tsv(out_dir / "credset_cum_pip_summary.tsv", cs_summary)
    write_tsv(out_dir / "comparator_peaks_pax_ld.tsv", extra_scored)
    with (out_dir / "pax_transancestry_ld_summary.json").open("w") as f:
        json.dump(
            {
                "credset_cum_pip_summary": cs_summary,
                "comparator_peaks_ld": extra_scored,
                "n_cs_variants": len(cs_scored),
            },
            f,
            indent=2,
        )
    print(f"Done! Wrote {len(cs_scored)} CS variant rows, {len(cs_summary)} CS summaries, {len(extra_scored)} comparator rows.", file=sys.stderr)


if __name__ == "__main__":
    main()
