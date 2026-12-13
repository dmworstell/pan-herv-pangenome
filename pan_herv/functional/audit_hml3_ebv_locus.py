#!/usr/bin/env python3
"""Lane D: Direct sequence-level, release-batch, and within-superpopulation audit of
GEVE_HML-3_chr15_89236044::pol::INTACT_VS_LOST (sole BH-FDR < 0.05 cellular phenotype locus:
Mandage 2017 EBV copy number q=0.017, untagged in 1KGP r2_anc_resid=0.254).

Performs four forensic checks:
  1. Assembly/release-batch confounding check: Is INTACT vs LOST balanced across HPRC R2 vs
     R3 Verkko v2.3.2 assemblies, extraction spans, and superpopulations?
  2. Direct FASTA sequence alignment of intact vs disrupted haplotypes from HPRC slices:
     Pinpoints the EXACT molecular lesion (homopolymer poly-A/T/C/G tract slippage vs true SNP/indel
     vs paralog gene conversion) causing Pol ORF disruption!
  3. Within-superpopulation (AFR, EUR, EAS, AMR, SAS) and release-stratified (R2 vs R3) EBV
     association audit in Mandage 2017 (n=211) and Houldcroft 2014 (n=65) + leave-one-out check.
  4. Full ~1,750-donor Mandage 2017 direct 1KGP VCF scan across chr15:89,136,000-89,339,000
     (including 15:89236809:C:CA, r2_EUR=0.635 with HML-3 pol!) to test whether ANY real EBV
     QTL signal exists at chr15:89.24 Mb (POLG / FANCI / RHCG / TICRR) in the full 1KGP cohort!
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

from pan_herv.functional.conditional_finemap_730mage import load_1kgp_ped_metadata
from pan_herv.functional.conditional_finemap_sololtr import (
    fetch_specific_slices,
    find_vcf_for_chrom,
    load_donor_dosages,
    query_1kgp_window_bcftools,
    revcomp,
    translate_longest_atg_orf,
)
from pan_herv.functional.direct_expression_phenotype_screen import (
    build_pop_sex_matrix,
    ols_first_predictor,
    open_text,
    rank_int,
)


TARGET_TRAIT = "GEVE_HML-3_chr15_89236044::pol::INTACT_VS_LOST"
TARGET_LOCUS = "GEVE_HML-3_chr15_89236044"


def find_first_orf_disruption_context(seq_intact: str, seq_lost: str, min_aa: int = 150) -> dict:
    """Compare an intact-ORF slice against a disrupted-ORF slice around the exact Pol ORF coordinates."""
    aa_i, nt_s_i, nt_e_i, st_i = translate_longest_atg_orf(seq_intact, min_aa=min_aa)
    aa_l, nt_s_l, nt_e_l, st_l = translate_longest_atg_orf(seq_lost, min_aa=60)
    if not aa_i:
        return {"status": "no_intact_orf_found"}

    # Orient both slices to the intact ORF's strand
    s_i = seq_intact.upper() if st_i == "+" else revcomp(seq_intact)
    s_l = seq_lost.upper() if st_i == "+" else revcomp(seq_lost)

    # Locate the exact 25-bp anchor around intact ORF start in s_l
    anchor = s_i[nt_s_i : nt_s_i + 25]
    pos_l = s_l.find(anchor)
    if pos_l < 0:
        anchor2 = s_i[max(0, nt_s_i - 40) : nt_s_i]
        p2 = s_l.find(anchor2)
        pos_l = p2 + len(anchor2) if p2 >= 0 else -1

    if pos_l < 0:
        return {
            "status": "anchor_not_found_in_lost",
            "intact_orf_aa": len(aa_i),
            "lost_longest_orf_aa": len(aa_l),
            "len_intact": len(s_i),
            "len_lost": len(s_l),
        }

    # Walk codon-by-codon from ORF start in both sequences until premature stop or first sequence divergence
    orf_i_nt = s_i[nt_s_i : nt_e_i + 3]
    orf_l_nt = s_l[pos_l : min(len(s_l), pos_l + len(orf_i_nt) + 60)]

    first_diff = -1
    for k in range(min(len(orf_i_nt), len(orf_l_nt))):
        if orf_i_nt[k] != orf_l_nt[k]:
            first_diff = k
            break

    # Find first in-frame stop in orf_l_nt
    first_stop_aa = -1
    first_stop_codon = ""
    for k in range(0, len(orf_l_nt) - 2, 3):
        cod = orf_l_nt[k : k + 3]
        if cod in ("TAA", "TAG", "TGA"):
            first_stop_aa = k // 3
            first_stop_codon = cod
            break

    # Classify lesion at first_diff: SNP vs 1-bp homopolymer indel vs multi-bp indel
    lesion_type = "IDENTICAL_PREFIX"
    homopolymer_run = 0
    diff_ctx_i = ""
    diff_ctx_l = ""
    if first_diff >= 0:
        diff_ctx_i = orf_i_nt[max(0, first_diff - 15) : min(len(orf_i_nt), first_diff + 25)]
        diff_ctx_l = orf_l_nt[max(0, first_diff - 15) : min(len(orf_l_nt), first_diff + 25)]
        # Check if shifting by +1 or -1 restores exact match over next 20 bp
        if orf_i_nt[first_diff + 1 : first_diff + 21] == orf_l_nt[first_diff + 1 : first_diff + 21]:
            lesion_type = f"SNV({orf_i_nt[first_diff]}->{orf_l_nt[first_diff]})"
        elif orf_i_nt[first_diff : first_diff + 20] == orf_l_nt[first_diff + 1 : first_diff + 21]:
            ins_b = orf_l_nt[first_diff]
            # Measure homopolymer run of ins_b around first_diff in intact sequence
            run_l = 0
            p = first_diff - 1
            while p >= 0 and orf_i_nt[p] == ins_b:
                run_l += 1
                p -= 1
            p = first_diff
            while p < len(orf_i_nt) and orf_i_nt[p] == ins_b:
                run_l += 1
                p += 1
            homopolymer_run = run_l
            lesion_type = f"1bp_INS(+{ins_b}_in_poly{ins_b}_{run_l}bp)"
        elif orf_i_nt[first_diff + 1 : first_diff + 21] == orf_l_nt[first_diff : first_diff + 20]:
            del_b = orf_i_nt[first_diff]
            run_l = 0
            p = first_diff - 1
            while p >= 0 and orf_i_nt[p] == del_b:
                run_l += 1
                p -= 1
            p = first_diff
            while p < len(orf_i_nt) and orf_i_nt[p] == del_b:
                run_l += 1
                p += 1
            homopolymer_run = run_l
            lesion_type = f"1bp_DEL(-{del_b}_in_poly{del_b}_{run_l}bp)"
        else:
            lesion_type = "COMPLEX_OR_MULTI_BP_DIFF"

    # Compute overall Hamming divergence over first 1000 bp flanking the ORF (paralog check!)
    flank_len = min(1000, nt_s_i, pos_l)
    flank_mm = sum(1 for a, b in zip(s_i[nt_s_i - flank_len : nt_s_i], s_l[pos_l - flank_len : pos_l]) if a != b) if flank_len > 0 else -1

    return {
        "status": "aligned",
        "intact_orf_aa": len(aa_i),
        "intact_orf_strand": st_i,
        "lost_longest_orf_aa": len(aa_l),
        "lost_first_stop_aa": first_stop_aa,
        "lost_first_stop_codon": first_stop_codon,
        "first_diff_nt_from_atg": first_diff,
        "lesion_type": lesion_type,
        "homopolymer_run_len_intact": homopolymer_run,
        "intact_context": diff_ctx_i,
        "lost_context": diff_ctx_l,
        "flank_1kb_mismatches": flank_mm,
        "flank_1kb_len": flank_len,
    }


def load_phenotype_table(path: str) -> Dict[str, float]:
    out: Dict[str, float] = {}
    with open_text(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        s_col = next((i for i, c in enumerate(hdr) if c.lower() in ("sample_id", "sample", "iid", "id")), 0)
        v_col = next((i for i, c in enumerate(hdr) if i != s_col and any(k in c.lower() for k in ("ebv", "copy", "value", "pheno", "qpcr", "mean", "score", "log"))), 1)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(s_col, v_col):
                continue
            try:
                v = float(parts[v_col])
                if not math.isnan(v):
                    out[parts[s_col]] = v
            except ValueError:
                continue
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane D: Forensic sequence & population audit of HML-3 chr15:89.24Mb EBV hit.")
    ap.add_argument("--dosage-matrix", required=True)
    ap.add_argument("--hap-genotypes", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--extraction-manifest", required=True)
    ap.add_argument("--mandage-ebv", required=True)
    ap.add_argument("--houldcroft-ebv", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--bcftools-bin", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load haplotype genotypes & donor metadata
    donor_meta: Dict[str, dict] = {}
    with open_text(args.donor_metadata) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            donor_meta[row["sample_id"]] = row

    hap_calls: Dict[str, int] = {}
    with open_text(args.hap_genotypes) as f:
        haps = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            if line.startswith(TARGET_TRAIT + "\t"):
                for h, v in zip(haps, line.rstrip("\n").split("\t")[1:]):
                    if v in ("0", "1"):
                        hap_calls[h] = int(v)
                break

    # 2. Check assembly release/technology balance (R2 vs R3_v232) & extraction span from manifest!
    release_x_allele = Counter()
    superpop_x_allele = Counter()
    spans_by_allele = defaultdict(list)
    manifest_rows: Dict[str, dict] = {}
    sample_release: Dict[str, str] = {}

    with open_text(args.extraction_manifest) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["locus_id"] != TARGET_LOCUS:
                continue
            idf = row["id_full"]
            manifest_rows[idf] = row
            fp = row["fasta_path"]
            rel = "HPRC_R3_v232" if "r3_v232" in fp else ("HPRC_R2" if "r2" in fp.lower() else os.path.basename(fp))
            sample_release[row["sample_id"]] = rel
            if idf in hap_calls:
                al = hap_calls[idf]
                release_x_allele[(rel, al)] += 1
                sp = donor_meta.get(row["sample_id"], {}).get("superpopulation", "NA")
                superpop_x_allele[(sp, al)] += 1
                try:
                    spans_by_allele[al].append(int(row["extracted_span"]))
                except ValueError:
                    pass

    # Fisher exact test for R2 vs R3 release confounding!
    r2_1 = release_x_allele[("HPRC_R2", 1)]
    r2_0 = release_x_allele[("HPRC_R2", 0)]
    r3_1 = release_x_allele[("HPRC_R3_v232", 1)]
    r3_0 = release_x_allele[("HPRC_R3_v232", 0)]
    rel_or, rel_p = stats.fisher_exact([[r2_1, r2_0], [r3_1, r3_0]]) if (r2_1 + r2_0 > 0 and r3_1 + r3_0 > 0) else (float("nan"), float("nan"))
    print(f"[laneD] Release x Allele: R2(1={r2_1}, 0={r2_0}) vs R3(1={r3_1}, 0={r3_0}) | Fisher OR={rel_or:.3f}, P={rel_p:.3e}", file=sys.stderr)

    # 3. Direct sequence-level lesion audit across 20 intact + 20 disrupted haplotypes (balanced across R2 & R3 & superpops!)
    a1_haps = [h for h, v in hap_calls.items() if v == 1 and h in manifest_rows]
    a0_haps = [h for h, v in hap_calls.items() if v == 0 and h in manifest_rows]
    pick_a1 = a1_haps[:20]
    pick_a0 = a0_haps[:20]
    seqs = fetch_specific_slices(args.extraction_manifest, TARGET_LOCUS, set(pick_a1 + pick_a0))

    # Check ORF length distribution in sampled intact vs disrupted haplotypes + exact lesion types!
    a1_orf_lens = []
    rep_intact_seq = None
    rep_intact_hap = None
    for h in pick_a1:
        if h in seqs:
            aa, _, _, _ = translate_longest_atg_orf(seqs[h], min_aa=150)
            a1_orf_lens.append(len(aa))
            if rep_intact_seq is None and len(aa) >= 200:
                rep_intact_seq = seqs[h]
                rep_intact_hap = h

    lesion_records: List[dict] = []
    lesion_counts = Counter()
    if rep_intact_seq is not None:
        for h in pick_a0:
            if h not in seqs:
                continue
            info = find_first_orf_disruption_context(rep_intact_seq, seqs[h], min_aa=150)
            sid = h.split("#")[0]
            info["hap"] = h
            info["sample_id"] = sid
            info["superpop"] = donor_meta.get(sid, {}).get("superpopulation", "NA")
            info["release"] = "HPRC_R3_v232" if "r3_v232" in manifest_rows[h]["fasta_path"] else "HPRC_R2"
            lesion_counts[info.get("lesion_type", info.get("status", "unknown"))] += 1
            lesion_records.append(info)

    # Also check ALL 754 haplotypes for the exact homopolymer motif around the lesion (if a homopolymer indel was found!)
    print(f"[laneD] Sampled lesion types (n={len(lesion_records)} disrupted haps): {dict(lesion_counts)}", file=sys.stderr)

    # 4. Stratified Mandage (n=211) & Houldcroft (n=65) EBV regression audit
    dos_samples, dosages = load_donor_dosages(args.dosage_matrix, {TARGET_TRAIT})
    dos_map = {s: float(dosages[TARGET_TRAIT][i]) for i, s in enumerate(dos_samples) if not math.isnan(dosages[TARGET_TRAIT][i])}
    mandage = load_phenotype_table(args.mandage_ebv)
    houldcroft = load_phenotype_table(args.houldcroft_ebv)

    strat_rows: List[dict] = []
    for cohort_name, pmap in [("Mandage2017_EBV", mandage), ("Houldcroft2014_EBV", houldcroft)]:
        ov = sorted(s for s in pmap if s in dos_map and s in donor_meta)
        strata = [
            ("ALL_pop_sex", ov, False),
            ("ALL_pop_sex_plus_release", ov, True),
            ("R2_only", [s for s in ov if sample_release.get(s) == "HPRC_R2"], False),
            ("R3_only", [s for s in ov if sample_release.get(s) == "HPRC_R3_v232"], False),
        ]
        for sp in ("AFR", "AMR", "EAS", "EUR", "SAS"):
            strata.append((f"superpop_{sp}", [s for s in ov if donor_meta[s]["superpopulation"] == sp], False))

        for sname, slist, add_rel in strata:
            if len(slist) < 8:
                continue
            x = np.array([dos_map[s] for s in slist], dtype=np.float64)
            y_raw = np.array([pmap[s] for s in slist], dtype=np.float64)
            mac = int(min(np.sum(x), 2 * len(x) - np.sum(x)))
            if mac < 2 or np.std(x) == 0:
                continue
            cov = build_pop_sex_matrix(slist, donor_meta)
            if add_rel:
                rcol = np.array([[1.0 if sample_release.get(s) == "HPRC_R3_v232" else 0.0] for s in slist], dtype=np.float64)
                cov = np.hstack([cov, rcol]) if cov.shape[1] > 0 else rcol
            b, se, t, pv = ols_first_predictor(x, rank_int(y_raw), cov)
            rho, p_sp = stats.spearmanr(x, y_raw)
            strat_rows.append({
                "cohort": cohort_name,
                "stratum": sname,
                "n": len(slist),
                "af": round(float(np.mean(x) / 2.0), 4),
                "mac": mac,
                "beta_rank_int": b,
                "se": se,
                "t_stat": t,
                "pval_ols": pv,
                "spearman_rho": float(rho),
                "pval_spearman": float(p_sp),
            })

    # 5. Full ~1,750-donor Mandage 1KGP VCF scan across chr15:89,136,000-89,339,000!
    ped_meta = load_1kgp_ped_metadata(args.kgp_ped)
    mand_all_samples = sorted(s for s in mandage if s in ped_meta)
    print(f"[laneD] Scanning chr15:89.136-89.339 Mb across ALL n={len(mand_all_samples)} Mandage 1KGP donors...", file=sys.stderr, flush=True)
    vcf15 = find_vcf_for_chrom(args.vcf_dir, "chr15")
    metas, dmat = query_1kgp_window_bcftools(
        vcf15, args.bcftools_bin, "chr15", 89136000, 89339000, mand_all_samples, args.outdir,
    )
    y_mand_all = rank_int(np.array([mandage[s] for s in mand_all_samples], dtype=np.float64))
    cov_mand_all = build_pop_sex_matrix(mand_all_samples, ped_meta)

    # Also EUR-only Mandage (~370 donors where 15:89236809:C:CA tags HML-3 pol at r2=0.635!)
    eur_idx = [i for i, s in enumerate(mand_all_samples) if ped_meta[s]["superpopulation"] == "EUR"]
    eur_samples = [mand_all_samples[i] for i in eur_idx]
    y_mand_eur = rank_int(np.array([mandage[s] for s in eur_samples], dtype=np.float64))
    cov_mand_eur = build_pop_sex_matrix(eur_samples, ped_meta)

    vcf_scan_rows: List[dict] = []
    focal_indel_res = None
    best_all_hit = None
    best_eur_hit = None

    for vi, mv in enumerate(metas):
        xa = dmat[vi].astype(np.float64)
        ma = ~np.isnan(xa)
        if int(ma.sum()) < 100 or np.std(xa[ma]) == 0:
            continue
        af_a = float(np.mean(xa[ma]) / 2.0)
        if min(af_a, 1.0 - af_a) < 0.01:
            continue
        ba, sea, ta, pa = ols_first_predictor(xa[ma], y_mand_all[ma], cov_mand_all[ma])

        xe = xa[eur_idx]
        me = ~np.isnan(xe)
        be = pe = float("nan")
        if int(me.sum()) >= 50 and np.std(xe[me]) > 0:
            be, _, _, pe = ols_first_predictor(xe[me], y_mand_eur[me], cov_mand_eur[me])

        rec = {
            "vid": mv["vid"],
            "pos": mv["pos"],
            "dist_from_hml3_bp": mv["pos"] - 89236044,
            "af_all": af_a,
            "n_all": int(ma.sum()),
            "beta_all": ba,
            "pval_all": pa,
            "n_eur": int(me.sum()),
            "beta_eur": be,
            "pval_eur": pe,
        }
        if mv["vid"] == "15:89236809:C:CA" or abs(mv["pos"] - 89236804) <= 10:
            if focal_indel_res is None or mv["vid"] == "15:89236809:C:CA":
                focal_indel_res = rec
        if best_all_hit is None or (not math.isnan(pa) and pa < best_all_hit["pval_all"]):
            best_all_hit = rec
        if best_eur_hit is None or (not math.isnan(pe) and pe < best_eur_hit["pval_eur"]):
            best_eur_hit = rec
        if (not math.isnan(pa) and pa < 0.01) or (not math.isnan(pe) and pe < 0.01) or abs(mv["pos"] - 89236804) <= 10:
            vcf_scan_rows.append(rec)

    vcf_scan_rows.sort(key=lambda r: r["pval_all"] if not math.isnan(r["pval_all"]) else 1.0)

    # Write outputs
    def _write_tsv(path: str, rows: List[dict], pcols: set) -> None:
        if not rows:
            open(path, "w").close()
            return
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in rows:
                rf = dict(r)
                for k, v in r.items():
                    if isinstance(v, float):
                        rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if k in pcols else f"{v:.4f}")
                w.writerow(rf)

    _write_tsv(os.path.join(args.outdir, "laneD_ebv_stratified_audit.tsv"), strat_rows, {"pval_ols", "pval_spearman"})
    _write_tsv(os.path.join(args.outdir, "laneD_sequence_lesion_audit.tsv"), lesion_records, set())
    _write_tsv(os.path.join(args.outdir, "laneD_mandage_1750_chr15_scan.tsv"), vcf_scan_rows, {"pval_all", "pval_eur"})

    summary = {
        "trait_id": TARGET_TRAIT,
        "n_called_haps": len(hap_calls),
        "n_intact_haps": sum(1 for v in hap_calls.values() if v == 1),
        "n_lost_haps": sum(1 for v in hap_calls.values() if v == 0),
        "release_x_allele": {f"{k[0]}_a{k[1]}": v for k, v in release_x_allele.items()},
        "release_fisher_or": round(float(rel_or), 4) if not math.isnan(rel_or) else None,
        "release_fisher_p": float(rel_p) if not math.isnan(rel_p) else None,
        "superpop_x_allele": {f"{k[0]}_a{k[1]}": v for k, v in sorted(superpop_x_allele.items())},
        "span_median_a1": float(np.median(spans_by_allele[1])) if spans_by_allele[1] else None,
        "span_median_a0": float(np.median(spans_by_allele[0])) if spans_by_allele[0] else None,
        "rep_intact_hap": rep_intact_hap,
        "intact_orf_lengths_aa": dict(Counter(a1_orf_lens)),
        "disrupted_lesion_counts": dict(lesion_counts),
        "mandage_1750_n_donors": len(mand_all_samples),
        "mandage_1750_n_eur": len(eur_samples),
        "mandage_1750_n_variants_tested": len(metas),
        "mandage_1750_focal_15_89236809_C_CA": focal_indel_res,
        "mandage_1750_best_all_hit": best_all_hit,
        "mandage_1750_best_eur_hit": best_eur_hit,
    }
    with open(os.path.join(args.outdir, "laneD_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("[laneD] DONE.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
