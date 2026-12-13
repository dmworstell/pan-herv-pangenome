#!/usr/bin/env python3
"""Multi-omic epigenomic and chromatin state screens using HPRC public cloud resources:
  Mode 1 (--mode fire):
    Queries HPRC Release 2 Fiber-seq FIRE chromatin accessibility peaks (peaks-hg38.bed.gz on Kopah)
    across all polymorphic retroelement loci (39 HPRC v2 donors = 78 phased haplotypes), testing both
    across-haplotype accessibility differences AND within-heterozygote allele-specific chromatin
    accessibility (ASCA: allele1 hap vs allele0 hap inside the same cell nucleus).

  Mode 2 (--mode methyl_hic):
    Queries HPRC Epigenome (s3://hprc-epigenome, 232 donors) via remote tabix for a priority panel
    of polymorphic retroelement loci:
      - Native assembly-lifted PacBio 5mC CpG methylation (hap1_vs_hg38.gz -> methylation.PacBio.hap{1,2}.methylc.gz)
        measuring internal 5'/body/3' methylation and +/-1.5 kb flanking host methylation spreading,
        with both across-haplotype and within-heterozygote paired comparisons.
      - GRCh38 Hi-C TAD insulation scores (hg38.hic.insulation.bedgraph.gz) and TAD boundary presence
        (hg38.hic.boundary.bedgraph.gz) across genotypes (superpopulation-adjusted OLS + Spearman).

  Mode 3 (--mode kinnex):
    Uses pyBigWig (deepTools_env) on HPRC Epigenome haplotype-specific RNA/Kinnex tracks
    (expression.{plus,minus}.{hap1,hap2}.{specific,combined}.bw) using the lifted native coordinates
    saved by Mode 2, quantifying strand- and haplotype-specific expression inside vs flanking each element.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import shutil
import sys
import tempfile
import urllib.request
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pysam
from scipy import stats


FIRE_HG38_URL = "https://s3.kopah.uw.edu/stergachis/public/HPRCv2/FIRE-peaks/peaks-hg38.bed.gz"
HPRC_EPI_BASE = "https://hprc-epigenome.s3.us-east-2.amazonaws.com/samples"
GENOMEALIGN_RE = re.compile(r'chr:"([^"]+)",start:(\d+),stop:(\d+),strand:"([+-])"')


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def bh_fdr(pvals: Sequence[float]) -> List[float]:
    n = len(pvals)
    if n == 0:
        return []
    arr = np.asarray([1.0 if (p is None or math.isnan(p)) else p for p in pvals], dtype=np.float64)
    order = np.argsort(arr)
    ranked = arr[order]
    q = np.empty(n, dtype=np.float64)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / float(i + 1)
        if val < prev:
            prev = val
        q[i] = min(1.0, prev)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out.tolist()


def load_traits_and_haplotypes(
    traits_catalog_path: str,
    hap_geno_path: str,
    donor_meta_path: str,
) -> Tuple[Dict[str, dict], List[str], Dict[str, np.ndarray], Dict[str, dict]]:
    donor_meta: Dict[str, dict] = {}
    with open_text(donor_meta_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            donor_meta[row["sample_id"]] = row

    traits: Dict[str, dict] = {}
    with open_text(traits_catalog_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["start"] = int(row["start"])
            row["end"] = int(row["end"])
            traits[row["trait_id"]] = row

    hap_geno: Dict[str, np.ndarray] = {}
    with open_text(hap_geno_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        haps = hdr[1:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            tid = parts[0]
            if tid in traits:
                hap_geno[tid] = np.array([-1 if v == "NA" else int(v) for v in parts[1:]], dtype=np.int8)
    return traits, haps, hap_geno, donor_meta


def map_donor_hap_indices(haps: Sequence[str]) -> Dict[Tuple[str, str], int]:
    """Map (canonical_donor_id, '1'|'2') -> index in haps list.

    Handles both HG00097#hap1/#hap2 and hg002v1#mat/#pat (mapped to HG002, '1'/'2').
    """
    out: Dict[Tuple[str, str], int] = {}
    for i, h in enumerate(haps):
        if "#" not in h:
            continue
        sid, hlab = h.split("#", 1)
        if sid == "hg002v1":
            # In FIRE peaks-hg38: HG002_HG002_1 = MATERNAL, HG002_HG002_2 = PATERNAL
            if hlab == "mat":
                out[("HG002", "1")] = i
                out[("hg002v1", "1")] = i
            elif hlab == "pat":
                out[("HG002", "2")] = i
                out[("hg002v1", "2")] = i
        elif hlab in ("hap1", "1", "mat"):
            out[(sid, "1")] = i
        elif hlab in ("hap2", "2", "pat"):
            out[(sid, "2")] = i
    return out


def run_fire_screen(args) -> int:
    traits, haps, hap_geno, donor_meta = load_traits_and_haplotypes(
        args.traits_catalog, args.hap_genotypes, args.donor_metadata
    )
    dh_idx = map_donor_hap_indices(haps)

    print(f"[fire] Opening remote Kopah FIRE peaks: {FIRE_HG38_URL}", file=sys.stderr)
    tb = pysam.TabixFile(FIRE_HG38_URL)
    hdr_lines = list(tb.header)
    if hdr_lines:
        cols = hdr_lines[-1].lstrip("#").strip().split("\t")
    else:
        raise RuntimeError("No header found in peaks-hg38.bed.gz")
    col_i = {c: idx for idx, c in enumerate(cols)}

    # Discover all primary FIRE donors overlapping our 754 haplotypes by scanning chr1:0-10Mb
    fire_donors_set: Set[str] = set()
    for row in tb.fetch("chr1", 0, 15000000):
        parts = row.split("\t")
        if parts[col_i["is_primary_sample"]].upper() != "TRUE":
            continue
        ind = parts[col_i["Individual_ID"]]
        if (ind, "1") in dh_idx and (ind, "2") in dh_idx:
            fire_donors_set.add(ind)
    fire_donors = sorted(fire_donors_set)
    print(f"[fire] Discovered {len(fire_donors)} primary FIRE donors overlapping pan_herv haplotypes", file=sys.stderr)

    results: List[dict] = []
    # Sort traits by chrom & start for sequential HTTP range cache locality!
    chrom_order = {f"chr{i}": i for i in range(1, 23)}
    chrom_order["chrX"] = 23
    ordered_traits = sorted(traits.values(), key=lambda r: (chrom_order.get(r["chrom"], 99), r["start"]))

    pad_bp = args.fire_flank_bp
    for idx_t, tr in enumerate(ordered_traits):
        tid = tr["trait_id"]
        if tid not in hap_geno:
            continue
        gvec = hap_geno[tid]
        ch = tr["chrom"]
        st = tr["start"]
        en = tr["end"]
        q_st = max(0, st - pad_bp)
        q_en = en + pad_bp

        # Fetch all FIRE peaks overlapping [st - pad_bp, en + pad_bp]
        # Track per-(donor, hap) max FIRE fraction & peak status, separated into exact-element vs flank!
        hap_max_frac_any: Dict[Tuple[str, str], float] = {}
        hap_max_frac_exact: Dict[Tuple[str, str], float] = {}
        hap_is_peak_any: Dict[Tuple[str, str], int] = {}
        hap_is_peak_exact: Dict[Tuple[str, str], int] = {}
        hap_distinct_hits: Dict[str, List[Tuple[float, float, str]]] = defaultdict(list)

        try:
            rows_it = tb.fetch(ch, q_st, q_en)
        except ValueError:
            continue

        n_raw_rows = 0
        for raw in rows_it:
            parts = raw.split("\t")
            if len(parts) <= col_i["fisher_p"]:
                continue
            if parts[col_i["is_primary_sample"]].upper() != "TRUE":
                continue
            ind = parts[col_i["Individual_ID"]]
            if ind not in fire_donors_set:
                continue
            h_raw = parts[col_i["Haplotype"]]
            # Haplotype field can be "1"/"2" or "MATERNAL"/"PATERNAL" or "hap1"/"hap2"
            if h_raw in ("1", "hap1", "MATERNAL", "mat"):
                hk = "1"
            elif h_raw in ("2", "hap2", "PATERNAL", "pat"):
                hk = "2"
            else:
                # Fallback from sample_id suffix _1 / _2
                sid_f = parts[col_i["sample_id"]]
                hk = "1" if sid_f.endswith("_1") else ("2" if sid_f.endswith("_2") else "")
            if not hk:
                continue

            n_raw_rows += 1
            p_st = int(parts[col_i["start"]])
            p_en = int(parts[col_i["end"]])
            overlaps_elem = (p_st <= en + 250) and (p_en >= st - 250)
            try:
                frac = float(parts[col_i["fire_cov_OV_cov"]])
            except ValueError:
                frac = 0.0
            is_pk = 1 if parts[col_i["is_peak"]].upper() == "TRUE" else 0

            key = (ind, hk)
            if frac > hap_max_frac_any.get(key, -1.0):
                hap_max_frac_any[key] = frac
            if is_pk > hap_is_peak_any.get(key, 0):
                hap_is_peak_any[key] = is_pk
            if overlaps_elem:
                if frac > hap_max_frac_exact.get(key, -1.0):
                    hap_max_frac_exact[key] = frac
                if is_pk > hap_is_peak_exact.get(key, 0):
                    hap_is_peak_exact[key] = is_pk

            hd_val = parts[col_i["haplotype_distinct"]].strip()
            if "haplotype-selective" in hd_val.lower() or hd_val.upper() == "TRUE":
                try:
                    fp = float(parts[col_i["fisher_p"]])
                    df = float(parts[col_i["diff"]])
                except ValueError:
                    fp, df = 1.0, 0.0
                hap_distinct_hits[ind].append((fp, df, parts[col_i["consensus_peak_id"]]))

        if n_raw_rows == 0:
            continue

        # Compare allele1 vs allele0 haplotypes AND 100% phase-invariant diploid donor dosage & het-ASCA enrichment!
        a1_frac_any, a0_frac_any = [], []
        a1_frac_ex, a0_frac_ex = [], []
        a1_pk_any, a0_pk_any = 0, 0
        a1_pk_ex, a0_pk_ex = 0, 0
        het_deltas_any: List[float] = []
        het_deltas_ex: List[float] = []
        n_het_distinct = 0
        n_het_total = 0
        n_hom_distinct = 0
        n_hom_total = 0
        het_abs_diff_any: List[float] = []
        hom_abs_diff_any: List[float] = []
        dip_dos: List[int] = []
        dip_mean_flk: List[float] = []
        dip_mean_ex: List[float] = []

        for ind in fire_donors:
            i1 = dh_idx.get((ind, "1"))
            i2 = dh_idx.get((ind, "2"))
            if i1 is None or i2 is None:
                continue
            g1, g2 = int(gvec[i1]), int(gvec[i2])
            f1_a = hap_max_frac_any.get((ind, "1"), 0.0)
            f2_a = hap_max_frac_any.get((ind, "2"), 0.0)
            f1_e = hap_max_frac_exact.get((ind, "1"), 0.0)
            f2_e = hap_max_frac_exact.get((ind, "2"), 0.0)

            for hk, gv in (("1", g1), ("2", g2)):
                if gv < 0:
                    continue
                fa = hap_max_frac_any.get((ind, hk), 0.0)
                fe = hap_max_frac_exact.get((ind, hk), 0.0)
                pa = hap_is_peak_any.get((ind, hk), 0)
                pe = hap_is_peak_exact.get((ind, hk), 0)
                if gv == 1:
                    a1_frac_any.append(fa)
                    a1_frac_ex.append(fe)
                    a1_pk_any += pa
                    a1_pk_ex += pe
                else:
                    a0_frac_any.append(fa)
                    a0_frac_ex.append(fe)
                    a0_pk_any += pa
                    a0_pk_ex += pe

            if g1 >= 0 and g2 >= 0:
                dos = g1 + g2
                dip_dos.append(dos)
                dip_mean_flk.append(0.5 * (f1_a + f2_a))
                dip_mean_ex.append(0.5 * (f1_e + f2_e))
                if dos == 1:
                    n_het_total += 1
                    het_abs_diff_any.append(abs(f1_a - f2_a))
                    if g1 == 1:
                        het_deltas_any.append(f1_a - f2_a)
                        het_deltas_ex.append(f1_e - f2_e)
                    else:
                        het_deltas_any.append(f2_a - f1_a)
                        het_deltas_ex.append(f2_e - f1_e)
                    if ind in hap_distinct_hits:
                        n_het_distinct += 1
                else:
                    n_hom_total += 1
                    hom_abs_diff_any.append(abs(f1_a - f2_a))
                    if ind in hap_distinct_hits:
                        n_hom_distinct += 1

        n1 = len(a1_frac_any)
        n0 = len(a0_frac_any)
        if n1 == 0 and n0 == 0:
            continue

        # Phase-invariant diploid dosage Spearman correlation (require minor allele >= 4 haps to prevent singleton tie inflation!)
        rho_dip_flk = p_dip_flk = float("nan")
        rho_dip_ex = p_dip_ex = float("nan")
        if len(dip_dos) >= 10 and min(n1, n0) >= 4 and len(set(dip_dos)) >= 2:
            if max(dip_mean_flk) > 0:
                rho_dip_flk, p_dip_flk = stats.spearmanr(dip_dos, dip_mean_flk)
            if max(dip_mean_ex) > 0:
                rho_dip_ex, p_dip_ex = stats.spearmanr(dip_dos, dip_mean_ex)

        # Phase-invariant heterozygote enrichment of haplotype-selective FIRE peaks & |fire1 - fire2|!
        p_het_asca_fisher = float("nan")
        if n_het_total >= 2 and n_hom_total >= 2 and (n_het_distinct + n_hom_distinct) >= 1:
            _, p_het_asca_fisher = stats.fisher_exact(
                [[n_het_distinct, n_het_total - n_het_distinct], [n_hom_distinct, n_hom_total - n_hom_distinct]],
                alternative="greater",
            )
        p_het_absdiff = float("nan")
        if len(het_abs_diff_any) >= 3 and len(hom_abs_diff_any) >= 3 and max(het_abs_diff_any + hom_abs_diff_any) > 0:
            try:
                _, p_het_absdiff = stats.mannwhitneyu(het_abs_diff_any, hom_abs_diff_any, alternative="greater")
            except ValueError:
                p_het_absdiff = 1.0

        # Haplotype-level Mann-Whitney (exact for homozygotes + trio-phased samples)
        if n1 >= 2 and n0 >= 2 and (max(a1_frac_any + a0_frac_any) > 0):
            try:
                _, p_mwu_any = stats.mannwhitneyu(a1_frac_any, a0_frac_any, alternative="two-sided")
            except ValueError:
                p_mwu_any = 1.0
        else:
            p_mwu_any = float("nan")

        if n1 >= 2 and n0 >= 2 and (max(a1_frac_ex + a0_frac_ex) > 0):
            try:
                _, p_mwu_ex = stats.mannwhitneyu(a1_frac_ex, a0_frac_ex, alternative="two-sided")
            except ValueError:
                p_mwu_ex = 1.0
        else:
            p_mwu_ex = float("nan")

        nz_any = [d for d in het_deltas_any if abs(d) > 1e-6]
        if len(nz_any) >= 4:
            try:
                _, p_het_any = stats.wilcoxon(nz_any, alternative="two-sided")
            except ValueError:
                p_het_any = 1.0
        else:
            p_het_any = float("nan")

        mean_a1_any = float(np.mean(a1_frac_any)) if n1 else float("nan")
        mean_a0_any = float(np.mean(a0_frac_any)) if n0 else float("nan")
        mean_a1_ex = float(np.mean(a1_frac_ex)) if n1 else float("nan")
        mean_a0_ex = float(np.mean(a0_frac_ex)) if n0 else float("nan")
        mean_het_d_any = float(np.mean(het_deltas_any)) if het_deltas_any else float("nan")
        mean_het_d_ex = float(np.mean(het_deltas_ex)) if het_deltas_ex else float("nan")

        results.append({
            "trait_id": tid,
            "locus_id": tr["locus_id"],
            "trait_category": tr["trait_category"],
            "element_class": tr["element_class"],
            "family": tr["family"],
            "subfamily": tr["subfamily"],
            "gene_symbol": tr["gene_symbol"],
            "gencode_v41_gene": tr["gencode_v41_gene"],
            "allele1_def": tr["allele1_def"],
            "chrom": ch,
            "start": st,
            "end": en,
            "af_allele1": tr["af_allele1"],
            "n_fire_a1_haps": n1,
            "n_fire_a0_haps": n0,
            "a1_peak_rate_exact": (a1_pk_ex / float(n1)) if n1 else float("nan"),
            "a0_peak_rate_exact": (a0_pk_ex / float(n0)) if n0 else float("nan"),
            "a1_mean_fire_exact": mean_a1_ex,
            "a0_mean_fire_exact": mean_a0_ex,
            "delta_fire_exact": (mean_a1_ex - mean_a0_ex) if (n1 and n0) else float("nan"),
            "p_mwu_exact": p_mwu_ex,
            "a1_peak_rate_flank": (a1_pk_any / float(n1)) if n1 else float("nan"),
            "a0_peak_rate_flank": (a0_pk_any / float(n0)) if n0 else float("nan"),
            "a1_mean_fire_flank": mean_a1_any,
            "a0_mean_fire_flank": mean_a0_any,
            "delta_fire_flank": (mean_a1_any - mean_a0_any) if (n1 and n0) else float("nan"),
            "p_mwu_flank": p_mwu_any,
            "rho_diploid_exact": float(rho_dip_ex),
            "p_diploid_exact": float(p_dip_ex),
            "rho_diploid_flank": float(rho_dip_flk),
            "p_diploid_flank": float(p_dip_flk),
            "n_het_donors": n_het_total,
            "n_het_haplotype_distinct_fire": n_het_distinct,
            "n_hom_donors": n_hom_total,
            "n_hom_haplotype_distinct_fire": n_hom_distinct,
            "p_het_asca_fisher": float(p_het_asca_fisher),
            "het_mean_absdiff_flank": float(np.mean(het_abs_diff_any)) if het_abs_diff_any else float("nan"),
            "hom_mean_absdiff_flank": float(np.mean(hom_abs_diff_any)) if hom_abs_diff_any else float("nan"),
            "p_het_absdiff_flank": float(p_het_absdiff),
            "het_mean_delta_exact": mean_het_d_ex,
            "het_mean_delta_flank": mean_het_d_any,
            "p_het_wilcoxon_flank": p_het_any,
        })

        if (idx_t + 1) % 250 == 0:
            print(f"[fire] Scanned {idx_t + 1}/{len(ordered_traits)} traits (hits with FIRE overlap: {len(results)})", file=sys.stderr)

    tb.close()

    # BH-FDR across phase-invariant diploid FIRE tests, het-ASCA tests, and haplotype MWU tests
    for pcol, qcol in [
        ("p_diploid_flank", "q_bh_diploid_flank"),
        ("p_diploid_exact", "q_bh_diploid_exact"),
        ("p_het_asca_fisher", "q_bh_het_asca"),
        ("p_mwu_flank", "q_bh_flank"),
        ("p_mwu_exact", "q_bh_exact"),
    ]:
        idxs = [i for i, r in enumerate(results) if not math.isnan(r[pcol])]
        qs = bh_fdr([results[i][pcol] for i in idxs])
        for r in results:
            r[qcol] = float("nan")
        for i, qv in zip(idxs, qs):
            results[i][qcol] = qv

    testable_flank = [i for i, r in enumerate(results) if not math.isnan(r["p_diploid_flank"])]
    testable_ex = [i for i, r in enumerate(results) if not math.isnan(r["p_diploid_exact"])]

    results.sort(key=lambda r: (
        min(r["p_diploid_exact"] if not math.isnan(r["p_diploid_exact"]) else 1.0,
            r["p_diploid_flank"] if not math.isnan(r["p_diploid_flank"]) else 1.0,
            r["p_het_asca_fisher"] if not math.isnan(r["p_het_asca_fisher"]) else 1.0),
        -abs(r["delta_fire_flank"] if not math.isnan(r["delta_fire_flank"]) else 0.0),
    ))

    out_tsv = os.path.join(args.outdir, "fiberseq_fire_accessibility_results.tsv")
    if results:
        pcols = {
            "p_mwu_exact", "p_mwu_flank", "p_diploid_exact", "p_diploid_flank",
            "p_het_asca_fisher", "p_het_absdiff_flank", "p_het_wilcoxon_flank",
            "q_bh_diploid_flank", "q_bh_diploid_exact", "q_bh_het_asca", "q_bh_flank", "q_bh_exact",
        }
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(results[0].keys()), delimiter="\t")
            w.writeheader()
            for r in results:
                rf = dict(r)
                for k, v in r.items():
                    if isinstance(v, float):
                        rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if k in pcols else f"{v:.4f}")
                w.writerow(rf)

    summary = {
        "n_fire_primary_donors": len(fire_donors),
        "n_traits_scanned": len(ordered_traits),
        "n_traits_with_fire_overlap": len(results),
        "n_testable_diploid_flank": len(testable_flank),
        "n_testable_diploid_exact": len(testable_ex),
        "n_q_bh_diploid_flank_lt_005": sum(1 for r in results if not math.isnan(r["q_bh_diploid_flank"]) and r["q_bh_diploid_flank"] < 0.05),
        "n_q_bh_diploid_exact_lt_005": sum(1 for r in results if not math.isnan(r["q_bh_diploid_exact"]) and r["q_bh_diploid_exact"] < 0.05),
        "n_q_bh_diploid_flank_lt_010": sum(1 for r in results if not math.isnan(r["q_bh_diploid_flank"]) and r["q_bh_diploid_flank"] < 0.10),
        "n_q_bh_het_asca_lt_005": sum(1 for r in results if not math.isnan(r["q_bh_het_asca"]) and r["q_bh_het_asca"] < 0.05),
        "n_with_het_haplotype_distinct_ge2": sum(1 for r in results if r["n_het_haplotype_distinct_fire"] >= 2),
        "sig_diploid_exact_by_category": dict(Counter(
            r["trait_category"] for r in results if not math.isnan(r["q_bh_diploid_exact"]) and r["q_bh_diploid_exact"] < 0.05
        )),
        "sig_diploid_flank_by_category": dict(Counter(
            r["trait_category"] for r in results if not math.isnan(r["q_bh_diploid_flank"]) and r["q_bh_diploid_flank"] < 0.05
        )),
    }
    with open(os.path.join(args.outdir, "fiberseq_fire_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    return 0


def lift_hg38_to_asm(tb_aln: pysam.TabixFile, chrom: str, st: int, en: int) -> Optional[Tuple[str, int, int, str]]:
    """Lift a GRCh38 interval [st, en] onto native haplotype assembly coordinates using hap{1,2}_vs_hg38.gz."""
    try:
        rows = list(tb_aln.fetch(chrom, max(0, st - 5000), en + 5000))
    except Exception:
        return None
    if not rows:
        return None

    # Find best spanning or overlapping alignment block; also track flanking blocks for large insertions!
    best_span = None
    best_overlap = -1
    left_blk = None
    right_blk = None
    for raw in rows:
        parts = raw.split("\t")
        if len(parts) < 4:
            continue
        r_st, r_en = int(parts[1]), int(parts[2])
        m = GENOMEALIGN_RE.search(parts[3])
        if not m:
            continue
        a_chr, a_st, a_en, strand = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)
        ov = min(r_en, en) - max(r_st, st)
        if r_st <= st and r_en >= en:
            # Exact spanning block -> linear coordinate interpolation
            r_len = max(1, r_en - r_st)
            a_len = max(1, a_en - a_st)
            f_lo = (st - r_st) / float(r_len)
            f_hi = (en - r_st) / float(r_len)
            if strand == "+":
                q_lo = int(a_st + f_lo * a_len)
                q_hi = int(a_st + f_hi * a_len)
            else:
                q_hi = int(a_en - f_lo * a_len)
                q_lo = int(a_en - f_hi * a_len)
            return (a_chr, min(q_lo, q_hi), max(q_lo, q_hi), strand)
        if ov > best_overlap:
            best_overlap = ov
            best_span = (r_st, r_en, a_chr, a_st, a_en, strand)
        if r_en <= st + 200 and (left_blk is None or r_en > left_blk[1]):
            left_blk = (r_st, r_en, a_chr, a_st, a_en, strand)
        if r_st >= en - 200 and (right_blk is None or r_st < right_blk[0]):
            right_blk = (r_st, r_en, a_chr, a_st, a_en, strand)

    # Insertion between left_blk and right_blk on the same assembly contig!
    if left_blk and right_blk and left_blk[2] == right_blk[2] and left_blk[5] == right_blk[5]:
        a_chr = left_blk[2]
        strand = left_blk[5]
        if strand == "+":
            q_lo, q_hi = min(left_blk[4], right_blk[3]), max(left_blk[4], right_blk[3])
        else:
            q_lo, q_hi = min(right_blk[4], left_blk[3]), max(right_blk[4], left_blk[3])
        if 0 <= q_hi - q_lo <= 40000:
            return (a_chr, q_lo, q_hi, strand)

    if best_span is not None:
        r_st, r_en, a_chr, a_st, a_en, strand = best_span
        r_len = max(1, r_en - r_st)
        a_len = max(1, a_en - a_st)
        f_lo = max(0.0, min(1.0, (st - r_st) / float(r_len)))
        f_hi = max(0.0, min(1.0, (en - r_st) / float(r_len)))
        if strand == "+":
            q_lo = int(a_st + f_lo * a_len)
            q_hi = int(a_st + f_hi * a_len)
        else:
            q_hi = int(a_en - f_lo * a_len)
            q_lo = int(a_en - f_hi * a_len)
        return (a_chr, min(q_lo, q_hi), max(q_lo, q_hi), strand)
    return None


def query_methylc_all_zones(
    tb_mc: pysam.TabixFile,
    contig: str,
    a_st: int,
    a_en: int,
    same_dir: bool,
    min_cov: int = 3,
) -> Tuple[float, int, float, float, float, int]:
    """Fetch [a_st - 1500, a_en + 1500] in ONE remote HTTP range call and partition into internal/5'/3'/flank."""
    span = a_en - a_st
    q_lo = max(0, a_st - 1500)
    q_hi = a_en + 1500
    try:
        it = tb_mc.fetch(contig, q_lo, q_hi)
    except ValueError:
        return (float("nan"), 0, float("nan"), float("nan"), float("nan"), 0)

    win_end = min(1000, max(200, span // 3)) if span >= 200 else 0
    v_int, v_left, v_right, v_up, v_dn = [], [], [], [], []
    try:
        for raw in it:
            parts = raw.split("\t")
            if len(parts) < 7:
                continue
            try:
                cov = int(parts[6])
                if cov < min_cov:
                    continue
                pos = int(parts[1])
                val = float(parts[4])
            except ValueError:
                continue
            if span >= 200 and a_st <= pos < a_en:
                v_int.append(val)
                if pos < a_st + win_end:
                    v_left.append(val)
                if pos >= a_en - win_end:
                    v_right.append(val)
            elif (a_st - 1500) <= pos < (a_st - 50):
                v_up.append(val)
            elif (a_en + 50) <= pos < (a_en + 1500):
                v_dn.append(val)
    except Exception:
        # Guard against transient remote HTTP/BGZF stream reset on a single region
        pass

    m_int = float(np.mean(v_int)) if v_int else float("nan")
    m_left = float(np.mean(v_left)) if v_left else float("nan")
    m_right = float(np.mean(v_right)) if v_right else float("nan")
    m_5p, m_3p = (m_left, m_right) if same_dir else (m_right, m_left)
    m_up = float(np.mean(v_up)) if v_up else float("nan")
    m_dn = float(np.mean(v_dn)) if v_dn else float("nan")
    flank_vals = [v for v in (m_up, m_dn) if not math.isnan(v)]
    m_flank = float(np.mean(flank_vals)) if flank_vals else float("nan")
    return (m_int, len(v_int), m_5p, m_3p, m_flank, len(v_up) + len(v_dn))


def select_priority_traits_and_samples(
    traits: Dict[str, dict],
    hap_geno: Dict[str, np.ndarray],
    dh_idx: Dict[Tuple[str, str], int],
    donor_meta: Dict[str, dict],
    gwas_hits_path: str,
    eqtl_hits_path: str,
    sqtl_hits_path: str,
    fire_results_path: str,
    max_loci: int = 120,
    max_samples: int = 72,
) -> Tuple[List[dict], List[str]]:
    """Select the highest-value priority retroelement panel + balanced diverse HPRC Epigenome donor subset."""
    gwas_tids: Set[str] = set()
    if gwas_hits_path and os.path.exists(gwas_hits_path) and os.path.getsize(gwas_hits_path) > 0:
        with open_text(gwas_hits_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("gw_sig_5e8") == "1" and r.get("ld_tier") in ("GOLD_LD_08", "SUPERPOP_LD_08"):
                    gwas_tids.add(r["trait_id"])

    eqtl_tids: Set[str] = set()
    for p in (eqtl_hits_path, sqtl_hits_path):
        if p and os.path.exists(p) and os.path.getsize(p) > 0:
            with open_text(p) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r.get("ld_tier") == "GOLD_LD_08":
                        eqtl_tids.add(r["trait_id"])

    fire_tids: Set[str] = set()
    if fire_results_path and os.path.exists(fire_results_path) and os.path.getsize(fire_results_path) > 0:
        with open_text(fire_results_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                qf = float(r["q_bh_diploid_flank"]) if r.get("q_bh_diploid_flank", "NA") != "NA" else 1.0
                qe = float(r["q_bh_diploid_exact"]) if r.get("q_bh_diploid_exact", "NA") != "NA" else 1.0
                qa = float(r["q_bh_het_asca"]) if r.get("q_bh_het_asca", "NA") != "NA" else 1.0
                hd = int(r.get("n_het_haplotype_distinct_fire", "0") or 0)
                if qf < 0.15 or qe < 0.15 or qa < 0.15 or hd >= 2:
                    fire_tids.add(r["trait_id"])

    scored: List[Tuple[int, float, str]] = []
    for tid, tr in traits.items():
        if tid not in hap_geno:
            continue
        score = 0
        cat = tr["trait_category"]
        if tr["panel_tier"] == "flagship_rare":
            score += 100
        if tid in gwas_tids:
            score += 80
        if tid in fire_tids:
            score += 70
        if tid in eqtl_tids:
            score += 55
        if cat == "HERV_ORF_RESTORED":
            score += 60
        elif cat == "METAVIRIDAE_CODING_POLY":
            score += 55
        elif cat == "HERV_PROVIRUS_STRUCTURAL":
            score += 50
        elif cat == "HERV_ORF_POLYMORPHIC_LOSS":
            score += 45
        elif cat == "POLYMORPHIC_SOLO_LTR" and (tr["family"] == "HML-2" or tr["subfamily"] == "LTR5_Hs"):
            score += 40
        elif cat == "LINE1_INTACT_POLY" and tr.get("gencode_v41_gene", ""):
            score += 30
        if score >= 40:
            maf = float(tr["maf"])
            scored.append((score, maf, tid))

    scored.sort(key=lambda x: (-x[0], -x[1], x[2]))
    chosen_traits = [traits[tid] for _, _, tid in scored[:max_loci]]
    for tr in chosen_traits:
        tid = tr["trait_id"]
        tags = []
        if tid in gwas_tids:
            tags.append("GWAS")
        if tid in eqtl_tids:
            tags.append("MAGE_QTL")
        if tid in fire_tids:
            tags.append("FIRE_ASCA")
        if tr["panel_tier"] == "flagship_rare":
            tags.append("FLAGSHIP_RARE")
        tr["priority_tags"] = ",".join(tags) if tags else tr["trait_category"]

    # Choose balanced diverse HPRC Epigenome samples (guaranteeing carriers of flagship rare + FIRE overlap + 5 superpops)
    epi_all = [
        (d, dm["epigenome_id"], dm["superpopulation"], int(dm["in_fire_asm"]))
        for d, dm in donor_meta.items()
        if dm.get("in_hprc_epigenome") == "1" and dm.get("epigenome_id", "NA") != "NA"
    ]
    selected_epi: List[str] = []
    selected_set: Set[str] = set()

    # 1. Include any epigenome carrier of rare flagship loci first!
    for tr in chosen_traits:
        if tr["panel_tier"] == "flagship_rare" or float(tr["maf"]) < 0.03:
            gvec = hap_geno[tr["trait_id"]]
            for d, eid, sp, infire in epi_all:
                if eid in selected_set:
                    continue
                i1, i2 = dh_idx.get((eid, "1")), dh_idx.get((eid, "2"))
                if (i1 is not None and gvec[i1] == 1) or (i2 is not None and gvec[i2] == 1):
                    selected_epi.append(eid)
                    selected_set.add(eid)
                    if len(selected_epi) >= max_samples // 3:
                        break

    # 2. Prefer samples with Fiber-seq FIRE overlap next (multi-omic triangulation in identical donors!)
    for d, eid, sp, infire in sorted(epi_all, key=lambda x: (-x[3], x[2], x[1])):
        if len(selected_epi) >= max_samples:
            break
        if infire == 1 and eid not in selected_set:
            selected_epi.append(eid)
            selected_set.add(eid)

    # 3. Fill remaining slots balanced across all 5 superpopulations
    by_sp: Dict[str, List[str]] = defaultdict(list)
    for d, eid, sp, infire in sorted(epi_all, key=lambda x: x[1]):
        if eid not in selected_set:
            by_sp[sp].append(eid)
    sp_keys = ["AFR", "AMR", "EAS", "EUR", "SAS", "NA"]
    while len(selected_epi) < max_samples:
        added_any = False
        for sp in sp_keys:
            if by_sp[sp] and len(selected_epi) < max_samples:
                eid = by_sp[sp].pop(0)
                selected_epi.append(eid)
                selected_set.add(eid)
                added_any = True
        if not added_any:
            break

    print(f"[epi] Selected {len(chosen_traits)} priority loci and {len(selected_epi)} diverse HPRC Epigenome samples", file=sys.stderr)
    return chosen_traits, selected_epi


def open_remote_tabix(url: str, cache_dir: str, tag: str) -> pysam.TabixFile:
    """Open a remote bgzip+tabix URL with a dedicated per-sample local .tbi path.

    Prevents htslib from reusing ./<basename>.tbi across different sample URLs.
    """
    local_tbi = os.path.join(cache_dir, f"{tag}_{os.path.basename(url)}.tbi")
    if not os.path.exists(local_tbi):
        urllib.request.urlretrieve(url + ".tbi", local_tbi)
    return pysam.TabixFile(url, index=local_tbi)


def run_methyl_hic_screen(args) -> int:
    traits, haps, hap_geno, donor_meta = load_traits_and_haplotypes(
        args.traits_catalog, args.hap_genotypes, args.donor_metadata
    )
    dh_idx = map_donor_hap_indices(haps)

    chosen_traits, epi_samples = select_priority_traits_and_samples(
        traits,
        hap_geno,
        dh_idx,
        donor_meta,
        args.gwas_hits,
        args.eqtl_hits,
        args.sqtl_hits,
        args.fire_results,
        max_loci=args.max_loci,
        max_samples=args.max_samples,
    )

    # Map epigenome_id -> superpopulation
    epi_to_sp = {}
    for d, dm in donor_meta.items():
        if dm.get("epigenome_id", "NA") != "NA":
            epi_to_sp[dm["epigenome_id"]] = dm["superpopulation"]

    # Collect per-trait per-haplotype 5mC methylation & per-donor Hi-C insulation + lifted native coords (for Kinnex pass!)
    # Process samples concurrently (8 threads) + single-fetch methylc -> ~20x faster (~3-4 min for 64 samples!)
    from concurrent.futures import ThreadPoolExecutor, as_completed

    methyl_obs: Dict[str, List[dict]] = defaultdict(list)
    hic_obs: Dict[str, List[dict]] = defaultdict(list)
    tbi_cache = tempfile.mkdtemp(prefix="pan_herv_tbi_")
    n_samples_with_mc = 0
    n_samples_with_hic = 0

    def process_one_sample(eid: str):
        s_meth: List[Tuple[str, dict]] = []
        s_hic: List[Tuple[str, dict]] = []
        got_mc = False
        got_hic = False

        for hk in ("1", "2"):
            aln_url = f"{HPRC_EPI_BASE}/{eid}/hap{hk}_vs_hg38.gz"
            mc_url = f"{HPRC_EPI_BASE}/{eid}/methylation.PacBio.hap{hk}.methylc.gz"
            try:
                tb_aln = open_remote_tabix(aln_url, tbi_cache, f"{eid}_h{hk}_aln")
                tb_mc = open_remote_tabix(mc_url, tbi_cache, f"{eid}_h{hk}_mc")
            except Exception as e:
                print(f"[epi]   skip {eid} hap{hk} methylc: {e}", file=sys.stderr, flush=True)
                continue
            got_mc = True

            for tr in chosen_traits:
                tid = tr["trait_id"]
                hidx = dh_idx.get((eid, hk))
                if hidx is None:
                    continue
                allele = int(hap_geno[tid][hidx])
                if allele < 0:
                    continue
                lifted = lift_hg38_to_asm(tb_aln, tr["chrom"], tr["start"], tr["end"])
                if lifted is None:
                    continue
                a_chr, a_st, a_en, a_strand = lifted
                span = a_en - a_st
                same_dir = (tr["strand"] == a_strand)
                m_int, n_int, m_5p, m_3p, m_flank, n_flk = query_methylc_all_zones(
                    tb_mc, a_chr, a_st, a_en, same_dir=same_dir
                )
                s_meth.append((tid, {
                    "sample_id": eid,
                    "hap": hk,
                    "allele": allele,
                    "asm_chr": a_chr,
                    "asm_start": a_st,
                    "asm_end": a_en,
                    "asm_strand": a_strand,
                    "asm_span": span,
                    "m_internal": m_int,
                    "n_cpg_internal": n_int,
                    "m_5p": m_5p,
                    "m_3p": m_3p,
                    "m_flank_1500bp": m_flank,
                    "n_cpg_flank": n_flk,
                }))
            tb_aln.close()
            tb_mc.close()

        ins_url = f"{HPRC_EPI_BASE}/{eid}/hg38.hic.insulation.bedgraph.gz"
        bnd_url = f"{HPRC_EPI_BASE}/{eid}/hg38.hic.boundary.bedgraph.gz"
        try:
            tb_ins = open_remote_tabix(ins_url, tbi_cache, f"{eid}_ins")
        except Exception:
            tb_ins = None
        try:
            tb_bnd = open_remote_tabix(bnd_url, tbi_cache, f"{eid}_bnd")
        except Exception:
            tb_bnd = None

        if tb_ins is not None or tb_bnd is not None:
            got_hic = True
            for tr in chosen_traits:
                tid = tr["trait_id"]
                i1, i2 = dh_idx.get((eid, "1")), dh_idx.get((eid, "2"))
                if i1 is None or i2 is None:
                    continue
                g1, g2 = int(hap_geno[tid][i1]), int(hap_geno[tid][i2])
                if g1 < 0 or g2 < 0:
                    continue
                dos = g1 + g2
                ch = tr["chrom"]
                mid = (tr["start"] + tr["end"]) // 2

                ins_val = float("nan")
                if tb_ins is not None:
                    try:
                        vals = []
                        for raw in tb_ins.fetch(ch, max(0, mid - 25000), mid + 25000):
                            ps = raw.split("\t")
                            if len(ps) >= 4:
                                v = float(ps[3])
                                if not math.isnan(v):
                                    vals.append(v)
                        if vals:
                            ins_val = float(np.mean(vals))
                    except Exception:
                        pass

                has_bnd = 0
                if tb_bnd is not None:
                    try:
                        brows = list(tb_bnd.fetch(ch, max(0, mid - 25000), mid + 25000))
                        has_bnd = 1 if brows else 0
                    except Exception:
                        pass

                if not math.isnan(ins_val):
                    s_hic.append((tid, {
                        "sample_id": eid,
                        "superpop": epi_to_sp.get(eid, "NA"),
                        "dosage": dos,
                        "insulation": ins_val,
                        "has_boundary_25kb": has_bnd,
                    }))
            if tb_ins is not None:
                tb_ins.close()
            if tb_bnd is not None:
                tb_bnd.close()
        return eid, got_mc, got_hic, s_meth, s_hic

    try:
        with ThreadPoolExecutor(max_workers=16) as ex:
            futs = {ex.submit(process_one_sample, eid): eid for eid in epi_samples}
            done_n = 0
            for fut in as_completed(futs):
                eid_sub = futs[fut]
                done_n += 1
                try:
                    eid, got_mc, got_hic, s_meth, s_hic = fut.result()
                except Exception as e:
                    print(f"[epi] WARNING sample {eid_sub} failed cleanly: {e}", file=sys.stderr, flush=True)
                    continue
                if got_mc:
                    n_samples_with_mc += 1
                if got_hic:
                    n_samples_with_hic += 1
                for tid, rec in s_meth:
                    methyl_obs[tid].append(rec)
                for tid, rec in s_hic:
                    hic_obs[tid].append(rec)
                if done_n % 8 == 0 or done_n == len(epi_samples):
                    print(f"[epi] Completed {done_n}/{len(epi_samples)} samples (mc={n_samples_with_mc}, hic={n_samples_with_hic})", file=sys.stderr, flush=True)
    finally:
        shutil.rmtree(tbi_cache, ignore_errors=True)
    print(f"[epi] Completed remote queries: {n_samples_with_mc} samples with 5mC, {n_samples_with_hic} samples with Hi-C", file=sys.stderr, flush=True)

    # Save lifted native coordinates + raw per-haplotype methylation observations (also reused by Mode 3 Kinnex!)
    raw_meth_out = os.path.join(args.outdir, "hprc_5mc_haplotype_observations.tsv.gz")
    with gzip.open(raw_meth_out, "wt", encoding="utf-8") as f:
        cols = [
            "trait_id", "sample_id", "hap", "allele", "asm_chr", "asm_start", "asm_end", "asm_strand",
            "asm_span", "m_internal", "n_cpg_internal", "m_5p", "m_3p", "m_flank_1500bp", "n_cpg_flank",
        ]
        f.write("\t".join(cols) + "\n")
        for tid, obs_list in methyl_obs.items():
            for o in obs_list:
                vals = [
                    tid, o["sample_id"], o["hap"], str(o["allele"]), o["asm_chr"], str(o["asm_start"]),
                    str(o["asm_end"]), o["asm_strand"], str(o["asm_span"]),
                    f"{o['m_internal']:.4f}" if not math.isnan(o["m_internal"]) else "NA",
                    str(o["n_cpg_internal"]),
                    f"{o['m_5p']:.4f}" if not math.isnan(o["m_5p"]) else "NA",
                    f"{o['m_3p']:.4f}" if not math.isnan(o["m_3p"]) else "NA",
                    f"{o['m_flank_1500bp']:.4f}" if not math.isnan(o["m_flank_1500bp"]) else "NA",
                    str(o["n_cpg_flank"]),
                ]
                f.write("\t".join(vals) + "\n")

    # Summarize 5mC methylation & Hi-C insulation statistics per priority locus
    meth_summary_rows: List[dict] = []
    hic_summary_rows: List[dict] = []

    for tr in chosen_traits:
        tid = tr["trait_id"]
        mobs = methyl_obs.get(tid, [])
        if mobs:
            a1_int = [o["m_internal"] for o in mobs if o["allele"] == 1 and not math.isnan(o["m_internal"])]
            a0_int = [o["m_internal"] for o in mobs if o["allele"] == 0 and not math.isnan(o["m_internal"])]
            a1_5p = [o["m_5p"] for o in mobs if o["allele"] == 1 and not math.isnan(o["m_5p"])]
            a0_5p = [o["m_5p"] for o in mobs if o["allele"] == 0 and not math.isnan(o["m_5p"])]
            a1_flk = [o["m_flank_1500bp"] for o in mobs if o["allele"] == 1 and not math.isnan(o["m_flank_1500bp"])]
            a0_flk = [o["m_flank_1500bp"] for o in mobs if o["allele"] == 0 and not math.isnan(o["m_flank_1500bp"])]

            # Phase-invariant diploid donor mean 5mC methylation + span-polarized within-het deltas!
            by_samp = defaultdict(dict)
            for o in mobs:
                by_samp[o["sample_id"]][o["hap"]] = o
            is_struct = tr["trait_category"] in ("POLYMORPHIC_SOLO_LTR", "HERV_PROVIRUS_STRUCTURAL", "LINE1_INTACT_POLY")
            het_d_int, het_d_flk = [], []
            dip_dos_int, dip_m_int = [], []
            dip_dos_flk, dip_m_flk = [], []
            for sid, hmap in by_samp.items():
                if "1" in hmap and "2" in hmap:
                    o1, o2 = hmap["1"], hmap["2"]
                    dos = o1["allele"] + o2["allele"]
                    if not math.isnan(o1["m_internal"]) and not math.isnan(o2["m_internal"]):
                        dip_dos_int.append(dos)
                        dip_m_int.append(0.5 * (o1["m_internal"] + o2["m_internal"]))
                    if not math.isnan(o1["m_flank_1500bp"]) and not math.isnan(o2["m_flank_1500bp"]):
                        dip_dos_flk.append(dos)
                        dip_m_flk.append(0.5 * (o1["m_flank_1500bp"] + o2["m_flank_1500bp"]))
                    if dos == 1:
                        # For structural variants, polarize directly by R2 native asm_span when spans differ >= 250 bp
                        if is_struct and abs(o1["asm_span"] - o2["asm_span"]) >= 250:
                            oa1 = o1 if o1["asm_span"] > o2["asm_span"] else o2
                            oa0 = o2 if o1["asm_span"] > o2["asm_span"] else o1
                        else:
                            oa1 = o1 if o1["allele"] == 1 else o2
                            oa0 = o2 if o1["allele"] == 1 else o1
                        if not math.isnan(oa1["m_internal"]) and not math.isnan(oa0["m_internal"]):
                            het_d_int.append(oa1["m_internal"] - oa0["m_internal"])
                        if not math.isnan(oa1["m_flank_1500bp"]) and not math.isnan(oa0["m_flank_1500bp"]):
                            het_d_flk.append(oa1["m_flank_1500bp"] - oa0["m_flank_1500bp"])

            rho_dip_int = p_dip_int = float("nan")
            if len(dip_dos_int) >= 10 and len(set(dip_dos_int)) >= 2:
                rho_dip_int, p_dip_int = stats.spearmanr(dip_dos_int, dip_m_int)
            rho_dip_flk = p_dip_flk = float("nan")
            if len(dip_dos_flk) >= 10 and len(set(dip_dos_flk)) >= 2:
                rho_dip_flk, p_dip_flk = stats.spearmanr(dip_dos_flk, dip_m_flk)

            p_int = stats.mannwhitneyu(a1_int, a0_int, alternative="two-sided")[1] if (len(a1_int) >= 3 and len(a0_int) >= 3) else float("nan")
            p_flk = stats.mannwhitneyu(a1_flk, a0_flk, alternative="two-sided")[1] if (len(a1_flk) >= 3 and len(a0_flk) >= 3) else float("nan")
            p_het_flk = stats.wilcoxon(het_d_flk)[1] if len([x for x in het_d_flk if abs(x) > 1e-6]) >= 5 else float("nan")
            p_het_int = stats.wilcoxon(het_d_int)[1] if len([x for x in het_d_int if abs(x) > 1e-6]) >= 5 else float("nan")

            meth_summary_rows.append({
                "trait_id": tid,
                "locus_id": tr["locus_id"],
                "trait_category": tr["trait_category"],
                "priority_tags": tr["priority_tags"],
                "element_class": tr["element_class"],
                "family": tr["family"],
                "subfamily": tr["subfamily"],
                "gencode_v41_gene": tr["gencode_v41_gene"],
                "allele1_def": tr["allele1_def"],
                "chrom": tr["chrom"],
                "start": tr["start"],
                "end": tr["end"],
                "n_a1_int": len(a1_int),
                "n_a0_int": len(a0_int),
                "mean_5mc_a1_internal": float(np.mean(a1_int)) if a1_int else float("nan"),
                "mean_5mc_a0_internal": float(np.mean(a0_int)) if a0_int else float("nan"),
                "delta_5mc_internal": (float(np.mean(a1_int)) - float(np.mean(a0_int))) if (a1_int and a0_int) else float("nan"),
                "mean_5mc_a1_5p": float(np.mean(a1_5p)) if a1_5p else float("nan"),
                "mean_5mc_a0_5p": float(np.mean(a0_5p)) if a0_5p else float("nan"),
                "p_mwu_internal": float(p_int),
                "rho_dip_internal": float(rho_dip_int),
                "p_dip_internal": float(p_dip_int),
                "n_het_internal": len(het_d_int),
                "het_delta_5mc_internal": float(np.mean(het_d_int)) if het_d_int else float("nan"),
                "p_het_internal": float(p_het_int),
                "n_a1_flank": len(a1_flk),
                "n_a0_flank": len(a0_flk),
                "mean_5mc_a1_flank": float(np.mean(a1_flk)) if a1_flk else float("nan"),
                "mean_5mc_a0_flank": float(np.mean(a0_flk)) if a0_flk else float("nan"),
                "delta_5mc_flank": (float(np.mean(a1_flk)) - float(np.mean(a0_flk))) if (a1_flk and a0_flk) else float("nan"),
                "p_mwu_flank": float(p_flk),
                "rho_dip_flank": float(rho_dip_flk),
                "p_dip_flank": float(p_dip_flk),
                "n_het_flank": len(het_d_flk),
                "het_delta_5mc_flank": float(np.mean(het_d_flk)) if het_d_flk else float("nan"),
                "p_het_flank": float(p_het_flk),
            })

        hobs = hic_obs.get(tid, [])
        if len(hobs) >= 15:
            dos_arr = np.array([o["dosage"] for o in hobs], dtype=np.float64)
            ins_arr = np.array([o["insulation"] for o in hobs], dtype=np.float64)
            bnd_arr = np.array([o["has_boundary_25kb"] for o in hobs], dtype=np.int32)
            if np.unique(dos_arr).size >= 2 and min(int(dos_arr.sum()), int(2 * len(dos_arr) - dos_arr.sum())) >= 4:
                rho, p_sp = stats.spearmanr(dos_arr, ins_arr)
                m0 = dos_arr == 0
                m12 = dos_arr >= 1
                mean_ins_0 = float(np.mean(ins_arr[m0])) if m0.any() else float("nan")
                mean_ins_12 = float(np.mean(ins_arr[m12])) if m12.any() else float("nan")
                bnd_rate_0 = float(np.mean(bnd_arr[m0])) if m0.any() else float("nan")
                bnd_rate_12 = float(np.mean(bnd_arr[m12])) if m12.any() else float("nan")
                hic_summary_rows.append({
                    "trait_id": tid,
                    "locus_id": tr["locus_id"],
                    "trait_category": tr["trait_category"],
                    "priority_tags": tr["priority_tags"],
                    "family": tr["family"],
                    "gencode_v41_gene": tr["gencode_v41_gene"],
                    "chrom": tr["chrom"],
                    "start": tr["start"],
                    "end": tr["end"],
                    "n_hic_donors": len(hobs),
                    "n_carriers": int(m12.sum()),
                    "mean_insul_noncarrier": mean_ins_0,
                    "mean_insul_carrier": mean_ins_12,
                    "delta_insul_carrier_minus_non": (mean_ins_12 - mean_ins_0) if (m0.any() and m12.any()) else float("nan"),
                    "spearman_rho_insul": float(rho),
                    "pval_spearman_insul": float(p_sp),
                    "bnd_rate_noncarrier": bnd_rate_0,
                    "bnd_rate_carrier": bnd_rate_12,
                })

    # Apply BH-FDR to 5mC methylation (phase-invariant diploid + hap MWU + het paired) and Hi-C insulation screens
    for rows_list, pcol, qcol in [
        (meth_summary_rows, "p_dip_flank", "q_bh_dip_flank"),
        (meth_summary_rows, "p_dip_internal", "q_bh_dip_internal"),
        (meth_summary_rows, "p_mwu_flank", "q_bh_flank"),
        (meth_summary_rows, "p_mwu_internal", "q_bh_internal"),
        (meth_summary_rows, "p_het_flank", "q_bh_het_flank"),
        (hic_summary_rows, "pval_spearman_insul", "q_bh_insul"),
    ]:
        idxs = [i for i, r in enumerate(rows_list) if not math.isnan(r[pcol])]
        qs = bh_fdr([rows_list[i][pcol] for i in idxs])
        for r in rows_list:
            r[qcol] = float("nan")
        for i, qv in zip(idxs, qs):
            rows_list[i][qcol] = qv

    meth_summary_rows.sort(key=lambda r: min(
        r["p_dip_flank"] if not math.isnan(r["p_dip_flank"]) else 1.0,
        r["p_dip_internal"] if not math.isnan(r["p_dip_internal"]) else 1.0,
        r["p_het_flank"] if not math.isnan(r["p_het_flank"]) else 1.0,
        r["p_mwu_flank"] if not math.isnan(r["p_mwu_flank"]) else 1.0,
    ))
    hic_summary_rows.sort(key=lambda r: r["pval_spearman_insul"] if not math.isnan(r["pval_spearman_insul"]) else 1.0)

    def write_formatted(path: str, rows: List[dict], pcols: Set[str]) -> None:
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

    write_formatted(
        os.path.join(args.outdir, "hprc_5mc_methylation_summary.tsv"),
        meth_summary_rows,
        {
            "p_mwu_internal", "p_dip_internal", "p_het_internal", "p_mwu_flank", "p_dip_flank", "p_het_flank",
            "q_bh_dip_flank", "q_bh_dip_internal", "q_bh_flank", "q_bh_internal", "q_bh_het_flank",
        },
    )
    write_formatted(
        os.path.join(args.outdir, "hprc_hic_insulation_summary.tsv"),
        hic_summary_rows,
        {"pval_spearman_insul", "q_bh_insul"},
    )

    summary = {
        "n_priority_loci": len(chosen_traits),
        "n_epigenome_samples_queried": len(epi_samples),
        "n_loci_with_5mc": len(meth_summary_rows),
        "n_5mc_dip_flank_q_lt_005": sum(1 for r in meth_summary_rows if not math.isnan(r["q_bh_dip_flank"]) and r["q_bh_dip_flank"] < 0.05),
        "n_5mc_dip_internal_q_lt_005": sum(1 for r in meth_summary_rows if not math.isnan(r["q_bh_dip_internal"]) and r["q_bh_dip_internal"] < 0.05),
        "n_5mc_flank_q_lt_005": sum(1 for r in meth_summary_rows if not math.isnan(r["q_bh_flank"]) and r["q_bh_flank"] < 0.05),
        "n_5mc_internal_q_lt_005": sum(1 for r in meth_summary_rows if not math.isnan(r["q_bh_internal"]) and r["q_bh_internal"] < 0.05),
        "n_5mc_het_flank_q_lt_005": sum(1 for r in meth_summary_rows if not math.isnan(r["q_bh_het_flank"]) and r["q_bh_het_flank"] < 0.05),
        "n_loci_with_hic": len(hic_summary_rows),
        "n_hic_insul_q_lt_005": sum(1 for r in hic_summary_rows if not math.isnan(r["q_bh_insul"]) and r["q_bh_insul"] < 0.05),
        "n_hic_insul_q_lt_010": sum(1 for r in hic_summary_rows if not math.isnan(r["q_bh_insul"]) and r["q_bh_insul"] < 0.10),
    }
    with open(os.path.join(args.outdir, "hprc_methyl_hic_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    return 0


def _kinnex_worker(payload: Tuple[str, Dict[str, List[dict]]]):
    """Run pyBigWig in an isolated OS process (libBigWig is not C thread-safe)."""
    import pyBigWig
    eid, hap_items = payload
    out_recs: List[Tuple[str, dict]] = []
    got_any = False
    for hk in ("1", "2"):
        items = hap_items.get(hk, [])
        if not items:
            continue
        bw_p_spec = bw_m_spec = bw_p_comb = bw_m_comb = None
        try:
            bw_p_spec = pyBigWig.open(f"{HPRC_EPI_BASE}/{eid}/expression.plus.hap{hk}.specific.bw")
            bw_m_spec = pyBigWig.open(f"{HPRC_EPI_BASE}/{eid}/expression.minus.hap{hk}.specific.bw")
            bw_p_comb = pyBigWig.open(f"{HPRC_EPI_BASE}/{eid}/expression.plus.hap{hk}.combined.bw")
            bw_m_comb = pyBigWig.open(f"{HPRC_EPI_BASE}/{eid}/expression.minus.hap{hk}.combined.bw")
        except Exception as e:
            for b in (bw_p_spec, bw_m_spec, bw_p_comb, bw_m_comb):
                if b is not None:
                    try:
                        b.close()
                    except Exception:
                        pass
            continue
        got_any = True
        chroms = bw_p_comb.chroms()
        for it in items:
            c = it["asm_chr"]
            if c not in chroms:
                continue
            clen = chroms[c]
            st = max(0, min(it["asm_start"], clen - 1))
            en = max(st + 1, min(it["asm_end"], clen))
            fl_lo = max(0, st - 2000)
            fl_hi = min(clen, en + 2000)

            def bw_mean(bw, a, b):
                if b <= a:
                    return 0.0
                try:
                    v = bw.stats(c, a, b, type="mean")[0]
                    return 0.0 if v is None else float(v)
                except Exception:
                    return 0.0

            # WashU HPRC Epigenome expression.minus.*.bw encodes minus-strand signal as negative values!
            int_spec = abs(bw_mean(bw_p_spec, st, en)) + abs(bw_mean(bw_m_spec, st, en))
            int_comb = abs(bw_mean(bw_p_comb, st, en)) + abs(bw_mean(bw_m_comb, st, en))
            flk_spec = 0.5 * (
                abs(bw_mean(bw_p_spec, fl_lo, st)) + abs(bw_mean(bw_m_spec, fl_lo, st))
                + abs(bw_mean(bw_p_spec, en, fl_hi)) + abs(bw_mean(bw_m_spec, en, fl_hi))
            )
            flk_comb = 0.5 * (
                abs(bw_mean(bw_p_comb, fl_lo, st)) + abs(bw_mean(bw_m_comb, fl_lo, st))
                + abs(bw_mean(bw_p_comb, en, fl_hi)) + abs(bw_mean(bw_m_comb, en, fl_hi))
            )
            out_recs.append((it["trait_id"], {
                "sample_id": eid,
                "hap": hk,
                "allele": it["allele"],
                "int_spec": int_spec,
                "int_comb": int_comb,
                "flk_spec": flk_spec,
                "flk_comb": flk_comb,
            }))
        for b in (bw_p_spec, bw_m_spec, bw_p_comb, bw_m_comb):
            b.close()
    return eid, got_any, out_recs


def run_kinnex_screen(args) -> int:
    """Mode 3: Haplotype-specific strand-resolved RNA/Kinnex expression via pyBigWig (deepTools_env)."""
    from concurrent.futures import ProcessPoolExecutor, as_completed

    # Read lifted native coordinates generated by Mode 2!
    by_sample: Dict[str, Dict[str, List[dict]]] = defaultdict(lambda: defaultdict(list))
    with open_text(args.lifted_obs) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["allele"] = int(row["allele"])
            row["asm_start"] = int(row["asm_start"])
            row["asm_end"] = int(row["asm_end"])
            row["asm_span"] = int(row["asm_span"])
            by_sample[row["sample_id"]][row["hap"]].append(row)

    # Load trait metadata for strand/labels
    traits: Dict[str, dict] = {}
    with open_text(args.traits_catalog) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            traits[row["trait_id"]] = row

    samples_sorted = sorted(by_sample.keys())[: args.max_samples]
    obs_by_trait: Dict[str, List[dict]] = defaultdict(list)

    n_got_bw = 0
    n_workers = min(8, os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_kinnex_worker, (eid, dict(by_sample[eid]))): eid for eid in samples_sorted}
        done_n = 0
        for fut in as_completed(futs):
            eid_sub = futs[fut]
            done_n += 1
            try:
                eid, got_any, recs = fut.result()
            except Exception as e:
                print(f"[kinnex] WARNING sample {eid_sub} failed cleanly: {e}", file=sys.stderr, flush=True)
                continue
            if got_any:
                n_got_bw += 1
            for tid, rec in recs:
                obs_by_trait[tid].append(rec)
            if done_n % 4 == 0 or done_n == len(samples_sorted):
                print(f"[kinnex] Completed {done_n}/{len(samples_sorted)} samples (with_bw={n_got_bw})", file=sys.stderr, flush=True)

    # Summarize Kinnex haplotype-specific internal & flanking expression per trait
    rows_out: List[dict] = []
    for tid, obs in obs_by_trait.items():
        tr = traits.get(tid, {})
        a1_is = [o["int_spec"] for o in obs if o["allele"] == 1]
        a0_is = [o["int_spec"] for o in obs if o["allele"] == 0]
        a1_ic = [o["int_comb"] for o in obs if o["allele"] == 1]
        a0_ic = [o["int_comb"] for o in obs if o["allele"] == 0]
        a1_fs = [o["flk_spec"] for o in obs if o["allele"] == 1]
        a0_fs = [o["flk_spec"] for o in obs if o["allele"] == 0]

        by_s = defaultdict(dict)
        for o in obs:
            by_s[o["sample_id"]][o["hap"]] = o
        het_d_int, het_d_flk = [], []
        dip_dos, dip_ic, dip_fc = [], [], []
        for sid, hm in by_s.items():
            if "1" in hm and "2" in hm:
                dos = hm["1"]["allele"] + hm["2"]["allele"]
                dip_dos.append(dos)
                dip_ic.append(0.5 * (hm["1"]["int_comb"] + hm["2"]["int_comb"]))
                dip_fc.append(0.5 * (hm["1"]["flk_comb"] + hm["2"]["flk_comb"]))
                if dos == 1:
                    oa1 = hm["1"] if hm["1"]["allele"] == 1 else hm["2"]
                    oa0 = hm["2"] if hm["1"]["allele"] == 1 else hm["1"]
                    het_d_int.append(oa1["int_spec"] - oa0["int_spec"])
                    het_d_flk.append(oa1["flk_spec"] - oa0["flk_spec"])

        rho_dip_ic = p_dip_ic = float("nan")
        rho_dip_fc = p_dip_fc = float("nan")
        if len(dip_dos) >= 10 and len(set(dip_dos)) >= 2:
            if max(dip_ic) > 0:
                rho_dip_ic, p_dip_ic = stats.spearmanr(dip_dos, dip_ic)
            if max(dip_fc) > 0:
                rho_dip_fc, p_dip_fc = stats.spearmanr(dip_dos, dip_fc)

        p_is = stats.mannwhitneyu(a1_is, a0_is, alternative="two-sided")[1] if (len(a1_is) >= 3 and len(a0_is) >= 3 and max(a1_is + a0_is) > 0) else float("nan")
        p_fs = stats.mannwhitneyu(a1_fs, a0_fs, alternative="two-sided")[1] if (len(a1_fs) >= 3 and len(a0_fs) >= 3 and max(a1_fs + a0_fs) > 0) else float("nan")
        p_hi = stats.wilcoxon([x for x in het_d_int if abs(x) > 1e-8])[1] if len([x for x in het_d_int if abs(x) > 1e-8]) >= 5 else float("nan")

        rows_out.append({
            "trait_id": tid,
            "locus_id": tr.get("locus_id", ""),
            "trait_category": tr.get("trait_category", ""),
            "family": tr.get("family", ""),
            "gencode_v41_gene": tr.get("gencode_v41_gene", ""),
            "chrom": tr.get("chrom", ""),
            "start": tr.get("start", ""),
            "end": tr.get("end", ""),
            "n_a1": len(a1_is),
            "n_a0": len(a0_is),
            "mean_int_spec_a1": float(np.mean(a1_is)) if a1_is else float("nan"),
            "mean_int_spec_a0": float(np.mean(a0_is)) if a0_is else float("nan"),
            "mean_int_comb_a1": float(np.mean(a1_ic)) if a1_ic else float("nan"),
            "mean_int_comb_a0": float(np.mean(a0_ic)) if a0_ic else float("nan"),
            "max_int_comb_a1": float(np.max(a1_ic)) if a1_ic else float("nan"),
            "mean_flk_spec_a1": float(np.mean(a1_fs)) if a1_fs else float("nan"),
            "mean_flk_spec_a0": float(np.mean(a0_fs)) if a0_fs else float("nan"),
            "p_mwu_int_spec": float(p_is),
            "p_mwu_flk_spec": float(p_fs),
            "rho_dip_int_comb": float(rho_dip_ic),
            "p_dip_int_comb": float(p_dip_ic),
            "rho_dip_flk_comb": float(rho_dip_fc),
            "p_dip_flk_comb": float(p_dip_fc),
            "n_het": len(het_d_int),
            "het_delta_int_spec": float(np.mean(het_d_int)) if het_d_int else float("nan"),
            "het_delta_flk_spec": float(np.mean(het_d_flk)) if het_d_flk else float("nan"),
            "p_het_int_spec": float(p_hi),
        })

    for pcol, qcol in [
        ("p_dip_int_comb", "q_bh_dip_int"),
        ("p_dip_flk_comb", "q_bh_dip_flk"),
        ("p_mwu_int_spec", "q_bh_int_spec"),
        ("p_mwu_flk_spec", "q_bh_flk_spec"),
    ]:
        idxs = [i for i, r in enumerate(rows_out) if not math.isnan(r[pcol])]
        qs = bh_fdr([rows_out[i][pcol] for i in idxs])
        for r in rows_out:
            r[qcol] = float("nan")
        for i, qv in zip(idxs, qs):
            rows_out[i][qcol] = qv

    rows_out.sort(key=lambda r: (
        min(r["p_dip_int_comb"] if not math.isnan(r["p_dip_int_comb"]) else 1.0,
            r["p_dip_flk_comb"] if not math.isnan(r["p_dip_flk_comb"]) else 1.0,
            r["p_mwu_int_spec"] if not math.isnan(r["p_mwu_int_spec"]) else 1.0),
        -(r["mean_int_comb_a1"] if not math.isnan(r["mean_int_comb_a1"]) else 0.0),
    ))

    out_tsv = os.path.join(args.outdir, "hprc_kinnex_hap_expression_summary.tsv")
    if rows_out:
        pcols = {
            "p_mwu_int_spec", "p_mwu_flk_spec", "p_dip_int_comb", "p_dip_flk_comb", "p_het_int_spec",
            "q_bh_dip_int", "q_bh_dip_flk", "q_bh_int_spec", "q_bh_flk_spec",
        }
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()), delimiter="\t")
            w.writeheader()
            for r in rows_out:
                rf = dict(r)
                for k, v in r.items():
                    if isinstance(v, float):
                        rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if k in pcols else f"{v:.4f}")
                w.writerow(rf)

    summary = {
        "n_kinnex_samples": n_got_bw,
        "n_loci_evaluated": len(rows_out),
        "n_expressed_internal_comb_gt_05": sum(1 for r in rows_out if not math.isnan(r["mean_int_comb_a1"]) and r["mean_int_comb_a1"] > 0.5),
        "n_q_bh_dip_int_lt_005": sum(1 for r in rows_out if not math.isnan(r["q_bh_dip_int"]) and r["q_bh_dip_int"] < 0.05),
        "n_q_bh_dip_flk_lt_005": sum(1 for r in rows_out if not math.isnan(r["q_bh_dip_flk"]) and r["q_bh_dip_flk"] < 0.05),
        "n_q_bh_int_spec_lt_005": sum(1 for r in rows_out if not math.isnan(r["q_bh_int_spec"]) and r["q_bh_int_spec"] < 0.05),
        "n_q_bh_flk_spec_lt_005": sum(1 for r in rows_out if not math.isnan(r["q_bh_flk_spec"]) and r["q_bh_flk_spec"] < 0.05),
    }
    with open(os.path.join(args.outdir, "hprc_kinnex_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="HPRC Fiber-seq FIRE, 5mC methylation, Hi-C insulation, and Kinnex RNA screen.")
    ap.add_argument("--mode", choices=["fire", "methyl_hic", "kinnex"], required=True)
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--hap-genotypes", default="")
    ap.add_argument("--donor-metadata", default="")
    ap.add_argument("--fire-flank-bp", type=int, default=1500)
    ap.add_argument("--gwas-hits", default="")
    ap.add_argument("--eqtl-hits", default="")
    ap.add_argument("--sqtl-hits", default="")
    ap.add_argument("--fire-results", default="")
    ap.add_argument("--lifted-obs", default="")
    ap.add_argument("--max-loci", type=int, default=120)
    ap.add_argument("--max-samples", type=int, default=64)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    if args.mode == "fire":
        return run_fire_screen(args)
    if args.mode == "methyl_hic":
        return run_methyl_hic_screen(args)
    if args.mode == "kinnex":
        return run_kinnex_screen(args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
