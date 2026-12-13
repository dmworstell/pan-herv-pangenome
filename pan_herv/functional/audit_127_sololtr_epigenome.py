#!/usr/bin/env python3
"""Job C1: Complete 127-canonical-solo-LTR cis-epigenetic polarity (span-polarized PacBio 5mC
across all 64 HPRC Epigenome donors) + GTEx v10 49-tissue eQTL/sQTL + ENCODE cCRE atlas.

Tests across ALL 127 sequence-verified canonical solo-LTRs (41 HIGH + 86 LIKELY from Lane M1)
whether HML-2 LTR5_Hs hypomethylation vs non-HML-2 (HERV-E/LTR2, MaLR, HERV-H, HERV-9)
hypermethylation is a genome-wide subfamily law, and surfaces every additional canonical solo-LTR
with cis-epigenetic (5mC) or multi-tissue regulatory (GTEx v10 / ENCODE cCRE) consequences.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import socket
import sys
import tempfile
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, TimeoutError as FuturesTimeoutError, as_completed
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam
from scipy import stats

from pan_herv.functional.epigenome_chromatin_screen import (
    GENOMEALIGN_RE,
    HPRC_EPI_BASE,
    bh_fdr,
    lift_hg38_to_asm,
    load_traits_and_haplotypes,
    map_donor_hap_indices,
    open_text,
)
from pan_herv.functional.mechanistic_gtex_sqtl_protein import (
    query_gtex_v10_eqtl_sqtl,
    query_ucsc_encode_regulatory,
    vid_to_gtex_variant_id,
)


def _download_with_timeout(url: str, dest: str, timeout: int = 20) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "pan-herv-c1/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest, "wb") as fh:
        shutil.copyfileobj(resp, fh)


def _fetch_sample_127_5mc(payload: Tuple[str, List[dict], Dict[Tuple[str, str], int], Dict[str, np.ndarray], str]) -> Tuple[str, List[dict]]:
    """Lift all 127 canonical solo-LTRs to native assembly coords and query flanking 5mC for one donor."""
    sid, solo_list, dh_idx, hap_geno, tmp_root = payload
    sub = os.path.join(tmp_root, f"s127_{sid}")
    os.makedirs(sub, exist_ok=True)
    obs: List[dict] = []
    try:
        for hk in ("1", "2"):
            if (sid, hk) not in dh_idx:
                continue
            hi = dh_idx[(sid, hk)]
            lift_url = f"{HPRC_EPI_BASE}/{sid}/hap{hk}_vs_hg38.gz"
            meth_url = f"{HPRC_EPI_BASE}/{sid}/methylation.PacBio.hap{hk}.methylc.gz"
            lift_tbi = os.path.join(sub, f"lift_h{hk}.tbi")
            meth_tbi = os.path.join(sub, f"meth_h{hk}.tbi")
            tb_l = tb_m = None
            try:
                _download_with_timeout(lift_url + ".tbi", lift_tbi, timeout=20)
                _download_with_timeout(meth_url + ".tbi", meth_tbi, timeout=20)
                tb_l = pysam.TabixFile(lift_url, index=lift_tbi)
                tb_m = pysam.TabixFile(meth_url, index=meth_tbi)
                m_contigs = set(tb_m.contigs)
                for tr in solo_list:
                    tid = tr["trait_id"]
                    al = int(hap_geno[tid][hi]) if tid in hap_geno else -1
                    if al not in (0, 1):
                        continue
                    ch, st, en = tr["chrom"], int(tr["start"]), int(tr["end"])
                    lifted = lift_hg38_to_asm(tb_l, ch, st, en)
                    if not lifted or lifted[0] not in m_contigs:
                        continue
                    ac, ast, aen, astr = lifted
                    outer_span = aen - ast
                    elem_on_asm = "+" if tr["strand"] == astr else "-"
                    # Fetch +/-1500 bp flanking 5mC in one tabix call (distinguishing 5' prox [-500..0], 3' prox [0..+500], and full +/-1500 bp!)
                    q_lo = max(0, ast - 1500)
                    q_hi = aen + 1500
                    f_all, f_5p, f_3p, m_int = [], [], [], []
                    try:
                        for line in tb_m.fetch(ac, q_lo, q_hi):
                            p = line.split("\t")
                            if len(p) < 7:
                                continue
                            if int(p[6]) < 3:
                                continue
                            pos = int(p[1])
                            val = float(p[4])
                            if math.isnan(val):
                                continue
                            if ast <= pos < aen:
                                m_int.append(val)
                            else:
                                f_all.append(val)
                                if elem_on_asm == "+":
                                    if ast - 500 <= pos < ast:
                                        f_5p.append(val)
                                    elif aen <= pos < aen + 500:
                                        f_3p.append(val)
                                else:
                                    if aen <= pos < aen + 500:
                                        f_5p.append(val)
                                    elif ast - 500 <= pos < ast:
                                        f_3p.append(val)
                    except Exception:
                        continue
                    obs.append({
                        "trait_id": tid,
                        "sample_id": sid,
                        "hap": hk,
                        "allele": al,
                        "asm_span": aen - ast,
                        "outer_span": outer_span,
                        "m_flank_1500": float(np.mean(f_all)) if f_all else float("nan"),
                        "m_5p_500": float(np.mean(f_5p)) if f_5p else float("nan"),
                        "m_3p_500": float(np.mean(f_3p)) if f_3p else float("nan"),
                        "m_internal": float(np.mean(m_int)) if m_int else float("nan"),
                        "n_cpg_flank": len(f_all),
                    })
            except Exception:
                continue
            finally:
                for tb in (tb_l, tb_m):
                    if tb is not None:
                        try:
                            tb.close()
                        except Exception:
                            pass
    finally:
        shutil.rmtree(sub, ignore_errors=True)
    return sid, obs


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Job C1: Complete 127-canonical-solo-LTR 5mC polarity + GTEx v10 + ENCODE atlas.")
    ap.add_argument("--purity-table", required=True)
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--hap-genotypes", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--best-markers", required=True)
    ap.add_argument("--epi-samples-json", required=True)
    ap.add_argument("--max-samples", type=int, default=64)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load all 127 verified canonical solo-LTRs
    pur_rows = {}
    with open_text(args.purity_table) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["purity_class"] in ("CANONICAL_SOLO_LTR_HIGH", "CANONICAL_SOLO_LTR_LIKELY"):
                pur_rows[r["trait_id"]] = r

    traits, haps, hap_geno, donor_meta = load_traits_and_haplotypes(
        args.traits_catalog, args.hap_genotypes, args.donor_metadata
    )
    dh_idx = map_donor_hap_indices(haps)

    solo_list = [traits[tid] for tid in sorted(pur_rows.keys()) if tid in traits and tid in hap_geno]
    print(f"[jobC1] Auditing ALL {len(solo_list)} canonical solo-LTRs across HPRC Epigenome...", file=sys.stderr, flush=True)

    # 2. Pick up to 64 overlapping HPRC Epigenome donors
    epi_json = json.load(open(args.epi_samples_json))
    epi_set = set(epi_json.get("hprc_epigenome_samples", epi_json if isinstance(epi_json, list) else []))
    overlap_donors = []
    for sid, m in sorted(donor_meta.items()):
        eid = m.get("epigenome_id", "NA")
        if eid != "NA" and (eid in epi_set or not epi_set):
            if (sid, "1") in dh_idx and (sid, "2") in dh_idx:
                overlap_donors.append(eid)
    overlap_donors = sorted(set(overlap_donors))[: args.max_samples]
    socket.setdefaulttimeout(20)
    print(f"[jobC1] Querying {len(overlap_donors)} HPRC Epigenome donors (24 threads, 360s hang-proof cutoff)...", file=sys.stderr, flush=True)

    tmp_root = tempfile.mkdtemp(prefix="jobC1_127_")
    obs_by_tid: Dict[str, List[dict]] = defaultdict(list)
    n_timed_out = 0
    ex = ThreadPoolExecutor(max_workers=24)
    try:
        futs = {ex.submit(_fetch_sample_127_5mc, (eid, solo_list, dh_idx, hap_geno, tmp_root)): eid for eid in overlap_donors}
        done = 0
        try:
            for fut in as_completed(futs, timeout=360):
                done += 1
                try:
                    _, recs = fut.result(timeout=5)
                    for r in recs:
                        obs_by_tid[r["trait_id"]].append(r)
                except Exception as exc:
                    print(f"[jobC1] WARN donor {futs[fut]} error: {exc}", file=sys.stderr, flush=True)
                if done % 8 == 0 or done == len(overlap_donors):
                    print(f"[jobC1] Completed {done}/{len(overlap_donors)} donors", file=sys.stderr, flush=True)
        except FuturesTimeoutError:
            n_timed_out = sum(1 for f in futs if not f.done())
            print(f"[jobC1] Hit 360s straggler cutoff with {done}/{len(overlap_donors)} donors done ({n_timed_out} hung S3 threads skipped).", file=sys.stderr, flush=True)
    finally:
        ex.shutdown(wait=False, cancel_futures=True)
        shutil.rmtree(tmp_root, ignore_errors=True)

    # 3. Load best 1KGP markers for GTEx v10 lookup
    best_m: Dict[str, dict] = {}
    with open_text(args.best_markers) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["trait_id"] in pur_rows:
                best_m[r["trait_id"]] = r

    # 4. Compute span-polarized within-heterozygote 5mC polarity & diploid correlation for ALL 127 loci!
    out_rows: List[dict] = []
    for tr in solo_list:
        tid = tr["trait_id"]
        pr = pur_rows[tid]
        obs = obs_by_tid.get(tid, [])
        by_s = defaultdict(dict)
        for o in obs:
            by_s[o["sample_id"]][o["hap"]] = o

        het_flk, het_5p, het_3p = [], [], []
        dip_dos, dip_flk = [], []
        for sid, hm in by_s.items():
            if "1" in hm and "2" in hm:
                dos = hm["1"]["allele"] + hm["2"]["allele"]
                if not math.isnan(hm["1"]["m_flank_1500"]) and not math.isnan(hm["2"]["m_flank_1500"]):
                    dip_dos.append(dos)
                    dip_flk.append(0.5 * (hm["1"]["m_flank_1500"] + hm["2"]["m_flank_1500"]))
                if dos == 1:
                    # Span-polarize against HPRC R2/R3 hap1/hap2 phase switch!
                    sp1, sp2 = hm["1"]["outer_span"], hm["2"]["outer_span"]
                    if abs(sp1 - sp2) >= 180:
                        o1 = hm["1"] if sp1 > sp2 else hm["2"]
                        o0 = hm["2"] if sp1 > sp2 else hm["1"]
                    else:
                        sp1i, sp2i = hm["1"]["asm_span"], hm["2"]["asm_span"]
                        if abs(sp1i - sp2i) >= 180:
                            o1 = hm["1"] if sp1i > sp2i else hm["2"]
                            o0 = hm["2"] if sp1i > sp2i else hm["1"]
                        else:
                            o1 = hm["1"] if hm["1"]["allele"] == 1 else hm["2"]
                            o0 = hm["2"] if hm["1"]["allele"] == 1 else hm["1"]
                    if not math.isnan(o1["m_flank_1500"]) and not math.isnan(o0["m_flank_1500"]):
                        het_flk.append(o1["m_flank_1500"] - o0["m_flank_1500"])
                    if not math.isnan(o1["m_5p_500"]) and not math.isnan(o0["m_5p_500"]):
                        het_5p.append(o1["m_5p_500"] - o0["m_5p_500"])
                    if not math.isnan(o1["m_3p_500"]) and not math.isnan(o0["m_3p_500"]):
                        het_3p.append(o1["m_3p_500"] - o0["m_3p_500"])

        p_het_flk = stats.wilcoxon(het_flk)[1] if len(het_flk) >= 6 and any(abs(x) > 1e-8 for x in het_flk) else float("nan")
        p_het_5p = stats.wilcoxon(het_5p)[1] if len(het_5p) >= 6 and any(abs(x) > 1e-8 for x in het_5p) else float("nan")
        p_het_3p = stats.wilcoxon(het_3p)[1] if len(het_3p) >= 6 and any(abs(x) > 1e-8 for x in het_3p) else float("nan")
        rho_dip = p_dip = float("nan")
        if len(dip_dos) >= 15 and len(set(dip_dos)) >= 2:
            rho_dip, p_dip = stats.spearmanr(dip_dos, dip_flk)

        bm = best_m.get(tid, {})
        r2_res = float(bm["r2_anc_resid"]) if bm.get("r2_anc_resid") not in (None, "", "NA") else float("nan")
        is_hml2 = ("LTR5_Hs" in tid) or ("HML2" in tid) or (pr["subfamily"] in ("HML-2", "LTR5_Hs")) or (int(pr.get("hml2_ltr5hs_sig", "0")) == 1)

        out_rows.append({
            "trait_id": tid,
            "chrom": tr["chrom"],
            "start": int(tr["start"]),
            "end": int(tr["end"]),
            "strand": tr["strand"],
            "family": pr["family"],
            "subfamily": pr["subfamily"],
            "is_hml2_ltr5hs": int(is_hml2),
            "purity_class": pr["purity_class"],
            "pure_elem_bp": int(pr["pure_elem_bp"]),
            "tsd": pr["tsd"],
            "af_allele1": float(tr["af_allele1"]),
            "n_het_flk": len(het_flk),
            "het_delta_flk_1500": float(np.mean(het_flk)) if het_flk else float("nan"),
            "p_het_flk": float(p_het_flk),
            "n_het_5p": len(het_5p),
            "het_delta_5p_500": float(np.mean(het_5p)) if het_5p else float("nan"),
            "p_het_5p": float(p_het_5p),
            "n_het_3p": len(het_3p),
            "het_delta_3p_500": float(np.mean(het_3p)) if het_3p else float("nan"),
            "p_het_3p": float(p_het_3p),
            "n_dip": len(dip_dos),
            "rho_dip_flk": float(rho_dip),
            "p_dip_flk": float(p_dip),
            "best_marker_vid": bm.get("best_marker_vid", "NA"),
            "r_signed": float(bm["r_signed"]) if bm.get("r_signed") not in (None, "", "NA") else float("nan"),
            "r2_anc_resid": r2_res,
            "gtex_eqtl_n_pairs": 0,
            "gtex_eqtl_top": "none",
            "gtex_sqtl_n_pairs": 0,
            "gtex_sqtl_top": "none",
            "encode_ccre_1kb": "none",
            "encode_tf_direct_top": "none",
        })

    # BH-FDR across all tested canonical solo-LTRs!
    for pcol, qcol in [("p_het_flk", "q_het_flk"), ("p_het_5p", "q_het_5p"), ("p_dip_flk", "q_dip_flk")]:
        idxs = [i for i, r in enumerate(out_rows) if not math.isnan(r[pcol])]
        qs = bh_fdr([out_rows[i][pcol] for i in idxs])
        for r in out_rows:
            r[qcol] = float("nan")
        for i, qv in zip(idxs, qs):
            out_rows[i][qcol] = qv

    # 5. Query GTEx v10 + ENCODE cCRE/TFBS for every canonical solo-LTR with either:
    #    (a) 5mC signal (p_het_flk < 0.05 or p_het_5p < 0.05 or p_dip_flk < 0.05) OR
    #    (b) strong 1KGP tag (r2_anc_resid >= 0.75) OR HML-2 LTR5_Hs!
    enrich_idxs = [
        i for i, r in enumerate(out_rows)
        if (not math.isnan(r["p_het_flk"]) and r["p_het_flk"] < 0.05)
        or (not math.isnan(r["p_het_5p"]) and r["p_het_5p"] < 0.05)
        or (not math.isnan(r["p_dip_flk"]) and r["p_dip_flk"] < 0.05)
        or (not math.isnan(r["r2_anc_resid"]) and r["r2_anc_resid"] >= 0.75)
        or r["is_hml2_ltr5hs"] == 1
    ]
    print(f"[jobC1] Enriching {len(enrich_idxs)} priority/tagged canonical solo-LTRs with GTEx v10 + ENCODE...", file=sys.stderr, flush=True)

    def _enrich_one(i: int):
        r = out_rows[i]
        eq_n = sq_n = 0
        eq_top = sq_top = "none"
        if r["best_marker_vid"] != "NA" and not math.isnan(r["r2_anc_resid"]) and r["r2_anc_resid"] >= 0.65:
            gvid = vid_to_gtex_variant_id(r["best_marker_vid"])
            gres = query_gtex_v10_eqtl_sqtl(gvid, r["r_signed"] if not math.isnan(r["r_signed"]) else 1.0)
            eq_n = gres["n_eqtl_gene_tissue_pairs"]
            sq_n = gres["n_sqtl_intron_tissue_pairs"]
            if gres["eqtl_by_gene"]:
                g0, info0 = next(iter(gres["eqtl_by_gene"].items()))
                eq_top = f"{g0}:{info0['best_tissue']}({info0['best_pval']:.1e},nes={info0['best_nes_elem_a1']:+.2f},nT={info0['n_tissues']})"
            if gres["sqtl_by_gene"]:
                g0, info0 = next(iter(gres["sqtl_by_gene"].items()))
                sq_top = f"{g0}:{info0['best_tissue']}({info0['best_pval']:.1e},nes={info0['best_nes_elem_a1']:+.2f},nT={info0['n_tissues']})"
        eres = query_ucsc_encode_regulatory(r["chrom"], r["start"], r["end"], pad=1000)
        cc = ";".join(f"{c['encode_label']}({'0bp' if c['direct_overlap'] else str(c['dist_bp'])+'bp'})" for c in eres["ccres"][:3]) or "none"
        tfs = ";".join(eres["top_tfs_direct"][:5]) or "none"
        return i, eq_n, eq_top, sq_n, sq_top, cc, tfs

    with ThreadPoolExecutor(max_workers=6) as ex:
        for i, eq_n, eq_top, sq_n, sq_top, cc, tfs in ex.map(_enrich_one, enrich_idxs):
            out_rows[i]["gtex_eqtl_n_pairs"] = eq_n
            out_rows[i]["gtex_eqtl_top"] = eq_top
            out_rows[i]["gtex_sqtl_n_pairs"] = sq_n
            out_rows[i]["gtex_sqtl_top"] = sq_top
            out_rows[i]["encode_ccre_1kb"] = cc
            out_rows[i]["encode_tf_direct_top"] = tfs

    # 6. Test the genome-wide subfamily polarity hypothesis: HML-2 LTR5_Hs vs non-HML-2 canonical solo-LTRs!
    hml2_flk = [r["het_delta_flk_1500"] for r in out_rows if r["is_hml2_ltr5hs"] == 1 and r["n_het_flk"] >= 6 and not math.isnan(r["het_delta_flk_1500"])]
    other_flk = [r["het_delta_flk_1500"] for r in out_rows if r["is_hml2_ltr5hs"] == 0 and r["n_het_flk"] >= 6 and not math.isnan(r["het_delta_flk_1500"])]
    hml2_5p = [r["het_delta_5p_500"] for r in out_rows if r["is_hml2_ltr5hs"] == 1 and r["n_het_5p"] >= 6 and not math.isnan(r["het_delta_5p_500"])]
    other_5p = [r["het_delta_5p_500"] for r in out_rows if r["is_hml2_ltr5hs"] == 0 and r["n_het_5p"] >= 6 and not math.isnan(r["het_delta_5p_500"])]

    p_mwu_flk = float(stats.mannwhitneyu(hml2_flk, other_flk, alternative="two-sided")[1]) if (len(hml2_flk) >= 3 and len(other_flk) >= 3) else float("nan")
    p_mwu_5p = float(stats.mannwhitneyu(hml2_5p, other_5p, alternative="two-sided")[1]) if (len(hml2_5p) >= 3 and len(other_5p) >= 3) else float("nan")

    # Subfamily-by-subfamily breakdown
    by_fam = defaultdict(list)
    for r in out_rows:
        if r["n_het_flk"] >= 6 and not math.isnan(r["het_delta_flk_1500"]):
            fkey = "HML-2_LTR5_Hs" if r["is_hml2_ltr5hs"] == 1 else f"{r['family']}_{r['subfamily']}"
            by_fam[fkey].append(r)

    fam_summary = {}
    for fk, lst in sorted(by_fam.items(), key=lambda kv: -len(kv[1])):
        d_flk = [x["het_delta_flk_1500"] for x in lst]
        d_5p = [x["het_delta_5p_500"] for x in lst if not math.isnan(x["het_delta_5p_500"])]
        fam_summary[fk] = {
            "n_loci_het_ge6": len(lst),
            "n_hypo_flk": sum(1 for x in d_flk if x < 0),
            "n_hyper_flk": sum(1 for x in d_flk if x > 0),
            "median_delta_flk_1500": round(float(np.median(d_flk)), 4),
            "mean_delta_flk_1500": round(float(np.mean(d_flk)), 4),
            "median_delta_5p_500": round(float(np.median(d_5p)), 4) if d_5p else None,
            "n_sig_p005_flk_or_5p": sum(1 for x in lst if (not math.isnan(x["p_het_flk"]) and x["p_het_flk"] < 0.05) or (not math.isnan(x["p_het_5p"]) and x["p_het_5p"] < 0.05)),
        }

    # Sort output by strongest epigenetic or GTEx signal
    out_rows.sort(key=lambda r: (
        min(
            r["p_het_flk"] if not math.isnan(r["p_het_flk"]) else 1.0,
            r["p_het_5p"] if not math.isnan(r["p_het_5p"]) else 1.0,
            r["p_dip_flk"] if not math.isnan(r["p_dip_flk"]) else 1.0,
        ),
        -r["gtex_eqtl_n_pairs"],
    ))

    out_tsv = os.path.join(args.outdir, "canonical_127_sololtr_epigenome_gtex_atlas.tsv")
    pcols = {"p_het_flk", "p_het_5p", "p_het_3p", "p_dip_flk", "q_het_flk", "q_het_5p", "q_dip_flk"}
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in out_rows:
            rf = dict(r)
            for k, v in r.items():
                if isinstance(v, float):
                    rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if k in pcols else f"{v:.4f}")
            w.writerow(rf)

    summary = {
        "n_canonical_sololtrs_audited": len(out_rows),
        "n_with_het_ge6_5mc": sum(1 for r in out_rows if r["n_het_flk"] >= 6),
        "n_sig_q005_het_flk_or_5p": sum(1 for r in out_rows if (not math.isnan(r["q_het_flk"]) and r["q_het_flk"] < 0.05) or (not math.isnan(r["q_het_5p"]) and r["q_het_5p"] < 0.05)),
        "n_with_gtex_eqtl": sum(1 for r in out_rows if r["gtex_eqtl_n_pairs"] > 0),
        "n_with_gtex_sqtl": sum(1 for r in out_rows if r["gtex_sqtl_n_pairs"] > 0),
        "hml2_vs_non_hml2_polarity_test": {
            "hml2_n": len(hml2_flk),
            "hml2_n_hypo_flk": sum(1 for x in hml2_flk if x < 0),
            "hml2_median_flk_1500": round(float(np.median(hml2_flk)), 4) if hml2_flk else None,
            "hml2_median_5p_500": round(float(np.median(hml2_5p)), 4) if hml2_5p else None,
            "non_hml2_n": len(other_flk),
            "non_hml2_n_hypo_flk": sum(1 for x in other_flk if x < 0),
            "non_hml2_median_flk_1500": round(float(np.median(other_flk)), 4) if other_flk else None,
            "non_hml2_median_5p_500": round(float(np.median(other_5p)), 4) if other_5p else None,
            "mwu_p_flk_1500": p_mwu_flk,
            "mwu_p_5p_500": p_mwu_5p,
        },
        "subfamily_5mc_summary": fam_summary,
        "top_25_discoveries": [
            {
                "trait_id": r["trait_id"],
                "family": r["family"],
                "subfamily": r["subfamily"],
                "is_hml2": r["is_hml2_ltr5hs"],
                "n_het_flk": r["n_het_flk"],
                "het_delta_flk": round(r["het_delta_flk_1500"], 4) if not math.isnan(r["het_delta_flk_1500"]) else None,
                "p_het_flk": r["p_het_flk"] if not math.isnan(r["p_het_flk"]) else None,
                "het_delta_5p": round(r["het_delta_5p_500"], 4) if not math.isnan(r["het_delta_5p_500"]) else None,
                "p_het_5p": r["p_het_5p"] if not math.isnan(r["p_het_5p"]) else None,
                "gtex_eqtl_top": r["gtex_eqtl_top"],
                "gtex_sqtl_top": r["gtex_sqtl_top"],
                "encode_ccre_1kb": r["encode_ccre_1kb"],
            }
            for r in out_rows[:25]
        ],
    }
    with open(os.path.join(args.outdir, "jobC1_127_sololtr_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary["hml2_vs_non_hml2_polarity_test"], indent=2), file=sys.stderr, flush=True)
    print(f"[jobC1] DONE (n_timed_out={n_timed_out}).", file=sys.stderr, flush=True)
    sys.stdout.flush()
    sys.stderr.flush()
    if n_timed_out > 0:
        os._exit(0)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
