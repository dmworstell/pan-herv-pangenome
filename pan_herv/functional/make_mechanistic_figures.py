#!/usr/bin/env python3
"""Generate 4 publication-grade 300-DPI multi-panel figures summarizing the pan_herv
mechanistic pathways, genome-wide 127-solo-LTR cis-epigenetic polarity, HML2_SCAN_00010
cardiorenal-metabolic switch, companion leads, and causal killer-test verdicts.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
import numpy as np

# Cohesive publication palette (Okabe-Ito / Nature-inspired, colorblind-safe)
C_BLUE = "#1D5B9B"       # Hypomethylation / repression / element allele
C_CRIMSON = "#C0392B"    # Hypermethylation / activation / risk
C_TEAL = "#1F8A70"       # Causal / concordant / brain splicing
C_AMBER = "#D97706"      # Enhancer / coding / pQTL
C_PURPLE = "#6D4C9E"     # Secondary / sQTL / VNTR
C_SLATE = "#5B6770"      # Neutral / null / reference
C_LIGHT_BG = "#F7F9FB"
C_GRID = "#E2E8F0"


def set_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.0,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.labelweight": "bold",
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 300,
    })


def clean_tissue(t: str) -> str:
    """Shorten verbose GTEx tissue names cleanly for figure axes."""
    reps = [
        ("Muscle_Skeletal", "Skeletal Muscle"),
        ("Adipose_Visceral_Omentum", "Visceral Adipose"),
        ("Adipose_Subcutaneous", "Subcut. Adipose"),
        ("Artery_Tibial", "Tibial Artery"),
        ("Artery_Aorta", "Aorta"),
        ("Artery_Coronary", "Coronary Artery"),
        ("Heart_Atrial_Appendage", "Heart Atrial App."),
        ("Heart_Left_Ventricle", "Heart Left Ventr."),
        ("Skin_Sun_Exposed_Lower_leg", "Skin (Sun Exp.)"),
        ("Skin_Not_Sun_Exposed_Suprapubic", "Skin (Not Sun)"),
        ("Cells_Cultured_fibroblasts", "Fibroblasts"),
        ("Cells_EBV-transformed_lymphocytes", "EBV LCLs"),
        ("Esophagus_Gastroesophageal_Junction", "Esoph. GEJ"),
        ("Esophagus_Muscularis", "Esoph. Muscularis"),
        ("Esophagus_Mucosa", "Esoph. Mucosa"),
        ("Brain_Frontal_Cortex_BA9", "Frontal Cortex (BA9)"),
        ("Brain_Cortex", "Cortex"),
        ("Brain_Hypothalamus", "Hypothalamus"),
        ("Brain_Anterior_cingulate_cortex_BA24", "Ant. Cingulate (BA24)"),
        ("Brain_Amygdala", "Amygdala"),
        ("Brain_Hippocampus", "Hippocampus"),
        ("Brain_Cerebellum", "Cerebellum"),
        ("Brain_Cerebellar_Hemisphere", "Cerebellar Hem."),
        ("Whole_Blood", "Whole Blood"),
        ("Nerve_Tibial", "Tibial Nerve"),
        ("Colon_Sigmoid", "Sigmoid Colon"),
        ("Colon_Transverse", "Transverse Colon"),
        ("Breast_Mammary_Tissue", "Breast Mammary"),
        ("Small_Intestine_Terminal_Ileum", "Small Intestine"),
        ("Minor_Salivary_Gland", "Salivary Gland"),
        ("Adrenal_Gland", "Adrenal Gland"),
        ("Pituitary", "Pituitary"),
    ]
    for a, b in reps:
        if t == a:
            return b
    return t.replace("_", " ")


def read_tsv(path: str) -> List[dict]:
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


# ==============================================================================
# FIGURE 1: 11-zone 5mC spatial spreading + 127 canonical solo-LTR polarity law
# ==============================================================================
def make_fig1(plot_data: str, out_png: str) -> bool:
    c1_tsv = os.path.join(plot_data, "canonical_127_sololtr_epigenome_gtex_atlas.tsv")
    c1_json = os.path.join(plot_data, "jobC1_127_sololtr_summary.json")
    m3_tsv = os.path.join(plot_data, "laneM3_spatial_11zone_5mc_curves.tsv")
    if not (os.path.exists(m3_tsv) and os.path.exists(c1_tsv) and os.path.exists(c1_json)):
        print("[fig1] Waiting for Job C1 outputs; skipping fig1 for now.", file=sys.stderr)
        return False

    m3_rows = read_tsv(m3_tsv)
    c1_rows = read_tsv(c1_tsv)
    c1_sum = json.load(open(c1_json))

    zone_order = [
        "up_3000_2000", "up_2000_1000", "up_1000_500", "up_500_0",
        "dn_0_500", "dn_500_1000", "dn_1000_2000", "dn_2000_3000",
    ]
    zone_x = np.array([-2.5, -1.5, -0.75, -0.25, 0.25, 0.75, 1.5, 2.5])

    by_lbl = defaultdict(dict)
    for r in m3_rows:
        if r["zone"] in zone_order and r["het_delta_5mc"] != "NA":
            by_lbl[r["label"]][r["zone"]] = (float(r["het_delta_5mc"]) * 100.0, float(r["p_het_wilcoxon"]) if r["p_het_wilcoxon"] != "NA" else 1.0, int(r["n_het_pairs"]))

    fig = plt.figure(figsize=(13.2, 5.6))
    gs = GridSpec(1, 2, width_ratios=[1.18, 1.0], wspace=0.28, left=0.07, right=0.98, top=0.88, bottom=0.14)

    # --- Panel A: 11-zone span-polarized 5mC spatial spreading ---
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.axhline(0, color="#64748B", lw=1.0, ls="--", zorder=1)
    ax1.axvspan(-0.08, 0.08, color="#CBD5E1", alpha=0.75, zorder=1)
    ax1.text(0, 44.5, "Inserted\nElement", ha="center", va="top", fontsize=7.6, color="#334155", fontweight="bold")

    curve_specs = [
        ("LTR5_Hs_chr4_platelet", "LTR5_Hs chr4 (Platelet, solo-LTR)", C_BLUE, "o", "-"),
        ("HML2_1p31.1b_SLC44A5", "HML-2 1p31.1b (SLC44A5, provirus)", "#0284C7", "s", "-"),
        ("L1HS_chr13_intergenic_FIRE", "L1HS chr13 (5' UTR antisense notch)", C_TEAL, "^", "--"),
        ("LTR2_chr3_HERVE_hyper5mC", "HERV-E LTR2 chr3 (CFAP91, solo-LTR)", C_CRIMSON, "D", "-"),
        ("L1HS_chr6_129Mb_hyper5mC", "L1HS chr6 (KRAB/NuRD dome)", C_AMBER, "v", "--"),
    ]
    for key, label, col, mk, ls in curve_specs:
        zmap = by_lbl.get(key, {})
        xs, ys, sigs = [], [], []
        for x, z in zip(zone_x, zone_order):
            if z in zmap:
                xs.append(x)
                ys.append(zmap[z][0])
                sigs.append(zmap[z][1] < 0.05)
        if not xs:
            continue
        ax1.plot(xs, ys, color=col, lw=2.0, ls=ls, label=label, zorder=3)
        for x, y, s in zip(xs, ys, sigs):
            ax1.scatter(
                [x], [y], color=col if s else "white", edgecolor=col,
                marker=mk, s=46 if s else 34, lw=1.5, zorder=4,
            )

    ax1.annotate("5'-face valley\n(−41.5%, P=1.2e-4)", xy=(-0.25, -41.5), xytext=(-2.35, -44.0),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.1), fontsize=8.0, color=C_BLUE, fontweight="bold")
    ax1.annotate("Symmetric ±1 kb\nNuRD/TRIM22 dome\n(+38.5%, P=1.3e-4)", xy=(-0.75, 38.5), xytext=(-2.94, 33.0),
                 arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.1), fontsize=7.8, color=C_CRIMSON, fontweight="bold")

    ax1.set_xlim(-3.0, 3.0)
    ax1.set_ylim(-50, 48)
    ax1.set_xlabel("Distance from Inserted Element Boundary (kb, Element 5' → 3')")
    ax1.set_ylabel("Within-Heterozygote Δ5mC (Present − Empty, %)")
    ax1.set_title("A. Span-Polarized PacBio 5mC Spreading Around Polymorphic Insertions")
    ax1.grid(axis="y", color=C_GRID, lw=0.7)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor=C_GRID, fontsize=7.6)
    ax1.text(0.015, 0.03, "Filled markers: paired Wilcoxon P < 0.05", transform=ax1.transAxes, fontsize=7.4, color="#475569", style="italic")

    # --- Panel B: Genome-wide 127 canonical solo-LTR 5'-500bp subfamily polarity ---
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axhline(0, color="#64748B", lw=1.0, ls="--", zorder=1)

    groups = defaultdict(list)
    for r in c1_rows:
        n_het = int(r["n_het_5p"]) if r.get("n_het_5p") not in (None, "", "NA") else 0
        if n_het < 6 or r.get("het_delta_5p_500") in (None, "", "NA"):
            continue
        val = float(r["het_delta_5p_500"]) * 100.0
        pv = float(r["p_het_5p"]) if r.get("p_het_5p") not in (None, "", "NA") else 1.0
        is_hml2 = int(r.get("is_hml2_ltr5hs", "0")) == 1
        fam = r.get("family", "")
        sub = r.get("subfamily", "")
        if is_hml2:
            g = "HML-2\n(LTR5_Hs)"
        elif fam in ("HERV-E", "ERV1", "HERV-ClassI") or "LTR2" in sub:
            g = "ERV1 /\nHERV-E"
        elif "MaLR" in fam or "THE1" in sub or "MLT" in sub:
            g = "MaLR\n(THE1/MLT)"
        else:
            g = "Other\nERVs"
        groups[g].append((val, pv, r["trait_id"]))

    g_order = [g for g in ["HML-2\n(LTR5_Hs)", "ERV1 /\nHERV-E", "MaLR\n(THE1/MLT)", "Other\nERVs"] if len(groups[g]) > 0]
    g_colors = {
        "HML-2\n(LTR5_Hs)": C_BLUE,
        "ERV1 /\nHERV-E": C_CRIMSON,
        "MaLR\n(THE1/MLT)": C_AMBER,
        "Other\nERVs": C_SLATE,
    }
    rng = np.random.default_rng(14)
    label_targets = {
        "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT": ("LTR5_Hs chr4\n(−42.3%)", (0.14, -0.5), "left"),
        "HML2_SCAN_00003::HML2SCAN::HML2_SOLO_LTR": ("HML2 chr1 (−9.8%)", (0.18, -1.2), "left"),
        "POLYLTR_LTR36_chr18_4813632::SOLOLTR::PRESENT": ("LTR36 chr18 (+39.8%, DLGAP1)", (0.18, 0.5), "left"),
        "POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT": ("LTR2 chr3 (+31.4%, CFAP91)", (0.20, 2.2), "left"),
        "POLYLTR_MER4D1_chr14_33821198::SOLOLTR::PRESENT": ("MER4D1 (+28.8%)", (0.18, -1.6), "left"),
        "POLYLTR_LTR10F_chr3_70894250::SOLOLTR::PRESENT": ("LTR10F (+12.5%)", (0.18, -0.5), "left"),
    }
    for idx_g, g in enumerate(g_order):
        pts = groups[g]
        vals = np.array([x[0] for x in pts])
        pvs = np.array([x[1] for x in pts])
        col = g_colors[g]
        jit = rng.uniform(-0.14, 0.14, size=len(vals))
        if len(vals) >= 3:
            q25, med, q75 = np.percentile(vals, [25, 50, 75])
            ax2.vlines(idx_g, q25, q75, color=col, lw=5.0, alpha=0.25, zorder=2)
            ax2.hlines(med, idx_g - 0.26, idx_g + 0.26, color=col, lw=2.5, zorder=4)
        else:
            med = float(np.median(vals))
            ax2.hlines(med, idx_g - 0.24, idx_g + 0.24, color=col, lw=2.5, zorder=4)
        for j, (v, p, tid) in zip(jit, pts):
            xp = idx_g + j
            ax2.scatter([xp], [v], color=col if p < 0.05 else "white", edgecolor=col, s=48 if p < 0.05 else 30, lw=1.3, alpha=0.93, zorder=3)
            if tid in label_targets:
                txt, (dx, dy), ha = label_targets[tid]
                ax2.text(xp + dx, v + dy, txt, fontsize=7.0, color=col, fontweight="bold", va="center", ha=ha)

    # Annotate exact dynamic MWU polarity statistics from Job C1 cleanly in lower right!
    from scipy import stats as sp_stats
    pt = c1_sum.get("hml2_vs_non_hml2_polarity_test", {})
    p_flk = pt.get("mwu_p_flk_1500")
    p_5p = pt.get("mwu_p_5p_500")
    h_5p_vals = [x[0] for x in groups["HML-2\n(LTR5_Hs)"]]
    e_5p_vals = [x[0] for x in groups["ERV1 /\nHERV-E"]]
    h_5p_hypo = sum(1 for v in h_5p_vals if v < -1e-6)
    h_5p_nz = sum(1 for v in h_5p_vals if abs(v) > 1e-6)
    p_sign_h = float(sp_stats.binomtest(h_5p_hypo, h_5p_nz).pvalue) if h_5p_nz else 1.0
    p_mwu_he = float(sp_stats.mannwhitneyu(h_5p_vals, e_5p_vals, alternative="two-sided")[1])
    stat_box = (
        f"127 Canonical Solo-LTR Polarity Law:\n"
        f"• HML-2 5' hypo: {h_5p_hypo}/{h_5p_nz} non-zero (sign P={p_sign_h:.3f})\n"
        f"• ERV1/HERV-E 5' hyper: {sum(1 for v in e_5p_vals if v > 0)}/{len(e_5p_vals)} (med +{np.median(e_5p_vals):.1f}%)\n"
        f"• HML-2 vs ERV1/HERV-E: MWU P = {p_mwu_he:.1e}\n"
        f"• HML-2 vs all non-HML-2: P={p_5p:.3f} (5') / {p_flk:.3f} (±1.5k)"
    )
    ax2.text(0.98, 0.03, stat_box, transform=ax2.transAxes, va="bottom", ha="right", fontsize=7.3,
             bbox=dict(boxstyle="round,pad=0.38", facecolor=C_LIGHT_BG, edgecolor="#CBD5E1"))
    print(f"[fig1] EXACT POLARITY STATS: HML2={h_5p_hypo}/{h_5p_nz} (sign P={p_sign_h:.4f}), ERV1/HERVE={sum(1 for v in e_5p_vals if v > 0)}/{len(e_5p_vals)} (med={np.median(e_5p_vals):.2f}%), MWU HML2 vs ERV1/HERVE P={p_mwu_he:.3e}", file=sys.stderr)

    xlabels = [f"{g}\n(n={len(groups[g])})" for g in g_order]
    ax2.set_xticks(range(len(g_order)))
    ax2.set_xticklabels(xlabels, fontsize=8.0)
    ax2.set_xlim(-0.55, len(g_order) - 0.35)
    ax2.set_ylim(-48, 46)
    ax2.set_ylabel("5'-Proximal (500 bp) Within-Het Δ5mC (%)")
    ax2.set_title("B. Genome-Wide Subfamily Polarity (127 Canonical Solo-LTRs)")
    ax2.grid(axis="y", color=C_GRID, lw=0.7)

    fig.suptitle("Opposing Cis-Epigenetic Polarity of Polymorphic Human Retroelements", fontsize=12.5, fontweight="bold", y=0.97)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"[fig1] Saved {out_png}", file=sys.stderr)
    return True


# ==============================================================================
# FIGURE 2: Flagship #1 Lead — HML2_SCAN_00010 (chr15:63.08 Mb LACTB/TPM1)
# ==============================================================================
def make_fig2(plot_data: str, ot_dir: str, out_png: str) -> None:
    m2_rows = read_tsv(os.path.join(plot_data, "laneM2_gtex_v10_eqtl_sqtl_all.tsv"))
    ot_cs = read_tsv(os.path.join(ot_dir, "jobC4_leads_opentargets_credible_sets.tsv"))

    fig = plt.figure(figsize=(14.4, 8.4))
    gs = GridSpec(2, 2, height_ratios=[0.78, 1.38], width_ratios=[1.0, 1.05], hspace=0.40, wspace=0.48, left=0.12, right=0.97, top=0.91, bottom=0.08)

    # --- Panel A (Top full width): Locus Architecture & CRISPR Design ---
    axA = fig.add_subplot(gs[0, :])
    axA.set_xlim(63.035, 63.165)
    axA.set_ylim(-1.45, 2.25)
    axA.axhline(0.0, color="#475569", lw=1.4, zorder=1)

    # Genes: TPM1 (63.043-63.072 Mb, +), LACTB (63.122-63.148 Mb visual box, +)
    gene_boxes = [
        (63.041, 63.073, "TPM1\n(↓ 11 tissues; Heart/Adipose sQTL)", C_BLUE, 0.25),
        (63.118, 63.154, "LACTB\n(↑ 16 tissues; Muscle P=2.7e-17)", C_CRIMSON, 0.25),
    ]
    for g0, g1, glbl, gcol, y0 in gene_boxes:
        rect = patches.FancyBboxPatch((g0, y0), g1 - g0, 0.56, boxstyle="round,pad=0.002", facecolor=gcol, edgecolor="none", alpha=0.90, zorder=3)
        axA.add_patch(rect)
        axA.text(0.5 * (g0 + g1), y0 + 0.28, glbl, ha="center", va="center", color="white", fontsize=8.0, fontweight="bold", zorder=4)

    # Non-ref 968-bp LTR5_Hs insertion at 63.0824 Mb
    ins_x = 63.0824
    axA.add_patch(patches.Polygon([[ins_x - 0.0022, 0.05], [ins_x + 0.0022, 0.05], [ins_x, 0.85]], closed=True, facecolor=C_AMBER, edgecolor="#92400E", lw=1.2, zorder=5))
    axA.text(ins_x, 1.24, "HML2_SCAN_00010 (Non-ref 968-bp LTR5_Hs, TSD=TTTTTC)\nWedged between AluJr & AluJb | ENCODE HDAC2 / TCF12 / YY1", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#92400E",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#FEF3C7", edgecolor="#F59E0B", lw=0.9))

    # Flanking dELS & tag SNP & CRISPR sgRNAs
    axA.scatter([63.0819], [0.0], color=C_PURPLE, s=55, zorder=6)
    axA.annotate("rs2652806 (−465 bp)\nr²_EUR=1.00, r²_AFR=0.80\nIDL & MVP eGFR Lead", xy=(63.0819, -0.05), xytext=(63.058, -1.20),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.1), fontsize=7.8, color=C_PURPLE, fontweight="bold", ha="center")
    axA.scatter([63.0831], [0.0], color=C_TEAL, marker="D", s=50, zorder=6)
    axA.annotate("ENCODE dELS (+677 bp)\nFOXA1 / FOXA2 / CEBPB / EP300", xy=(63.0831, -0.05), xytext=(63.104, -1.16),
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.1), fontsize=7.8, color=C_TEAL, fontweight="bold", ha="center")
    axA.annotate("Repeat-free SpCas9 sgRNAs\nLeft: −658 bp | Right: +394 bp", xy=(63.0828, -0.05), xytext=(63.144, -1.16),
                 arrowprops=dict(arrowstyle="->", color="#334155", lw=1.0, ls="--"), fontsize=7.7, color="#334155", ha="center")

    # Regulatory arrows from LTR5_Hs to LACTB (+) and TPM1 (-)
    axA.annotate("", xy=(63.118, 0.56), xytext=(ins_x + 0.0022, 0.72),
                 arrowprops=dict(arrowstyle="->", connectionstyle="arc3,rad=-0.16", color=C_CRIMSON, lw=1.9))
    axA.text(63.101, 0.72, "+40 kb activation (+)", color=C_CRIMSON, fontsize=7.8, fontweight="bold", ha="center")
    axA.annotate("", xy=(63.073, 0.56), xytext=(ins_x - 0.0022, 0.72),
                 arrowprops=dict(arrowstyle="-|>", connectionstyle="arc3,rad=0.20", color=C_BLUE, lw=1.9))
    axA.text(63.076, 0.90, "−10 kb (−)", color=C_BLUE, fontsize=7.8, fontweight="bold", ha="center")

    axA.set_yticks([])
    axA.spines["left"].set_visible(False)
    axA.set_xlabel("GRCh38 Chromosome 15 Position (Mb)")
    axA.set_title("A. Genomic & Cis-Regulatory Architecture of HML2_SCAN_00010 (chr15q22.2)", loc="left")

    # --- Panel B (Bottom-Left): GTEx v10 49-tissue Divergent Expression Switch ---
    axB = fig.add_subplot(gs[1, 0])
    h_rows = [r for r in m2_rows if r["lead"] == "HML2_SCAN_00010_TPM1_LACTB" and r["qtl_type"] == "eQTL" and r["gene_symbol"] in ("LACTB", "TPM1")]
    # Select top tissues by min P-value across LACTB & TPM1
    by_t = defaultdict(dict)
    for r in h_rows:
        by_t[r["tissue"]][r["gene_symbol"]] = (float(r["nes_elem_allele1"]), float(r["pval"]))

    # Rank tissues: pick top 9 LACTB tissues + top 7 TPM1 tissues (deduplicated)
    lactb_t = sorted([t for t, d in by_t.items() if "LACTB" in d], key=lambda t: by_t[t]["LACTB"][1])[:8]
    tpm1_t = sorted([t for t, d in by_t.items() if "TPM1" in d], key=lambda t: by_t[t]["TPM1"][1])[:7]
    sel_t = []
    for t in lactb_t + tpm1_t:
        if t not in sel_t:
            sel_t.append(t)
    # Sort by LACTB NES minus TPM1 NES so positive LACTB is on top, negative TPM1 on bottom
    sel_t.sort(key=lambda t: (by_t[t].get("LACTB", (0.0, 1.0))[0] - by_t[t].get("TPM1", (0.0, 1.0))[0]))

    y_pos = np.arange(len(sel_t))
    axB.axvline(0, color="#64748B", lw=1.0, ls="--", zorder=1)
    for i, t in enumerate(sel_t):
        d = by_t[t]
        if "LACTB" in d:
            nes, pv = d["LACTB"]
            sz = min(130, max(28, -math.log10(max(pv, 1e-25)) * 7.0))
            axB.hlines(i + 0.14, 0, nes, color=C_CRIMSON, lw=1.8, alpha=0.8)
            axB.scatter([nes], [i + 0.14], color=C_CRIMSON, s=sz, zorder=4, label="LACTB (eQTL)" if i == len(sel_t) - 1 else "")
        if "TPM1" in d:
            nes, pv = d["TPM1"]
            sz = min(130, max(28, -math.log10(max(pv, 1e-25)) * 7.0))
            axB.hlines(i - 0.14, 0, nes, color=C_BLUE, lw=1.8, alpha=0.8)
            axB.scatter([nes], [i - 0.14], color=C_BLUE, marker="s", s=sz, zorder=4, label="TPM1 (eQTL)" if i == 0 else "")

    axB.set_yticks(y_pos)
    axB.set_yticklabels([clean_tissue(t) for t in sel_t], fontsize=7.9)
    axB.set_ylim(-2.1, len(sel_t) - 0.3)
    axB.set_xlabel("GTEx v10 Effect Size (NES, LTR5_Hs Present vs Empty)")
    axB.set_title("B. Divergent Tissue-Specific Switch (LACTB ↑ vs TPM1 ↓)", loc="left")
    axB.grid(axis="x", color=C_GRID, lw=0.7)
    h_leg = [
        plt.Line2D([0], [0], marker="o", color=C_CRIMSON, lw=1.8, markersize=6, label="LACTB ↑ (16 GTEx tissues; Muscle P=2.7e-17)"),
        plt.Line2D([0], [0], marker="s", color=C_BLUE, lw=1.8, markersize=6, label="TPM1 ↓ (11 GTEx tissues; Artery P=9.8e-16)"),
    ]
    axB.legend(handles=h_leg, loc="lower right", frameon=True, facecolor="white", edgecolor=C_GRID, fontsize=7.2)

    # --- Panel C (Bottom-Right): Open Targets v4 Cardiorenal-Metabolic PheWAS & Coloc ---
    axC = fig.add_subplot(gs[1, 1])
    # Curate non-redundant distinct top clinical/biomarker traits from actual jobC4 output
    gwas_h = [r for r in ot_cs if r["lead_name"] == "HML2_SCAN_00010" and r["studyType"] == "gwas"]
    pick_specs = [
        ("eGFR (creatinine + cystatin C, UKB)", lambda r: "creatinine, cystatin c" in r["trait"].lower() and r["pval_str"] == "3.60e-36", C_TEAL, "H4(TPM1)=0.994"),
        ("Cystatin C levels (UKB, n=390k)", lambda r: "30720" in r["trait"] and r["pval_str"] == "1.36e-31", C_TEAL, "H4(CTSV)=0.992"),
        ("Chol. / Total Lipids in IDL % (UKB)", lambda r: r["trait"] == "Cholesterol to Total Lipids in IDL percentage" and r["pval_str"] == "6.46e-25", C_CRIMSON, "PIP=0.42 ★Lead"),
        ("Cholesteryl Esters in IDL % (UKB)", lambda r: r["trait"] == "Cholesteryl Esters to Total Lipids in IDL percentage" and r["pval_str"] == "5.75e-23", C_CRIMSON, "H4(eGFR)=0.999"),
        ("Triglycerides / Lipids in IDL % (UKB)", lambda r: r["trait"] == "Triglycerides to Total Lipids in IDL percentage" and r["pval_str"] == "4.79e-21", C_CRIMSON, "PIP=0.38 ★Lead"),
        ("Creatinine max (MVP 19%-AFR multi-anc.)", lambda r: "creatinine (maximum" in r["trait"].lower(), C_PURPLE, "PIP=0.33 ★Lead"),
        ("eGFR mean (MVP 19%-AFR multi-anc.)", lambda r: "egfr, mean" in r["trait"].lower(), C_PURPLE, "PIP=0.33 ★Lead"),
        ("Phospholipids / Lipids in IDL % (UKB)", lambda r: r["trait"] == "Phospholipids to Total Lipids in IDL percentage" and "afr" in r["ancestry"].lower(), C_CRIMSON, "H4(TPM1)=0.994"),
        ("Triglyceride levels (Multi-anc.)", lambda r: r["trait"] == "Triglyceride levels", C_AMBER, "H4(TPM1)=0.967"),
        ("Circulating CTSV pQTL (UKB-PPP)", lambda r: "ctsv" in r["trait"].lower(), C_SLATE, "H4(IDL)=0.989"),
        ("Serum Apolipoprotein A (UKB)", lambda r: "apolipoprotein a" in r["trait"].lower(), C_AMBER, "H4(CTSV)=0.954"),
        ("Pulse pressure (UKB)", lambda r: r["trait"] == "Pulse pressure", C_BLUE, "H4(Adip.TPM1)=0.983"),
    ]
    phe_bars = []
    for lbl, fn, col, note in pick_specs:
        m = [r for r in gwas_h if fn(r)]
        if m:
            pnum = float(m[0]["pval_num"])
            phe_bars.append((lbl, -math.log10(max(pnum, 1e-300)), col, note))

    phe_bars = phe_bars[::-1]
    yc = np.arange(len(phe_bars))
    for i, (lbl, nlp, col, note) in enumerate(phe_bars):
        axC.barh(i, nlp, color=col, height=0.66, alpha=0.88, edgecolor="none")
        axC.text(nlp + 0.55, i, note, va="center", ha="left", fontsize=7.4, color="#1E293B", fontweight="bold" if "★" in note else "normal")

    axC.axvline(-math.log10(5e-8), color="#64748B", lw=1.0, ls="--")
    axC.set_yticks(yc)
    axC.set_yticklabels([x[0] for x in phe_bars], fontsize=7.8)
    axC.set_xlim(0, 49.5)
    axC.set_xlabel("GWAS Association Strength (−log10 P, Open Targets v4)")
    axC.set_title("C. Cardiorenal-Metabolic PheWAS & QTL Colocalization (H4)", loc="left")
    axC.grid(axis="x", color=C_GRID, lw=0.7)

    fig.suptitle("Flagship Lead #1: Polymorphic HML-2 Solo-LTR (chr15:63.08 Mb) Orchestrates a LACTB/TPM1 Cardiorenal-Metabolic Hub", fontsize=12.0, fontweight="bold", y=0.97)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"[fig2] Saved {out_png}", file=sys.stderr)


# ==============================================================================
# FIGURE 3: 4-Panel Companion Mechanistic Leads (PNMA8B, chr4 Platelet, LTR2, 19q13)
# ==============================================================================
def make_fig3(plot_data: str, out_png: str) -> None:
    m2_rows = read_tsv(os.path.join(plot_data, "laneM2_gtex_v10_eqtl_sqtl_all.tsv"))
    m2_json = json.load(open(os.path.join(plot_data, "laneM2_mechanistic_summary.json")))

    fig = plt.figure(figsize=(14.0, 8.8))
    gs = GridSpec(2, 2, hspace=0.40, wspace=0.46, left=0.14, right=0.96, top=0.91, bottom=0.08)

    # --- Panel A: CURATED_PNMA8B Brain/Hypothalamus expression + Q9ULN7 coding map ---
    axA = fig.add_subplot(gs[0, 0])
    pnma_tissues = [
        ("Frontal Cortex (BA9)", 92.25, C_TEAL),
        ("Cortex", 90.23, C_TEAL),
        ("Hypothalamus (Circadian)", 63.30, C_CRIMSON),
        ("Ant. Cingulate (BA24)", 51.53, C_TEAL),
        ("Amygdala", 33.61, C_TEAL),
        ("EBV LCLs (MAGE)", 0.059, C_SLATE),
    ][::-1]
    ya = np.arange(len(pnma_tissues))
    axA.barh(ya, [x[1] for x in pnma_tissues], color=[x[2] for x in pnma_tissues], height=0.62, alpha=0.9)
    for i, (_, val, _) in enumerate(pnma_tissues):
        axA.text(val + 1.8, i, f"{val:.2f} TPM" if val < 1 else f"{val:.1f} TPM", va="center", fontsize=7.8, fontweight="bold")
    axA.set_yticks(ya)
    axA.set_yticklabels([x[0] for x in pnma_tissues], fontsize=8.0)
    axA.set_xlim(0, 122)
    axA.set_xlabel("GTEx v10 Median Expression (TPM)")
    axA.set_title("A. CURATED_PNMA8B: Brain/Hypothalamus Chronotype Lead", loc="left")
    axA.grid(axis="x", color=C_GRID, lw=0.7)
    axA.text(0.98, 0.06,
             "Chronotype GWAS (n=450k): P = 5.0e-10\n"
             "Frontal Cortex eQTL Coloc: H4 = 0.996\n"
             "Coding Haplotype (Q9ULN7, 635→637 aa):\n"
             "• p.Gly163Ser → PKA/PKC/AKT site\n"
             "• +GR @ aa 564 → RGG/RG PRMT repeat\n"
             "• p.Ala618Ser (C-term disordered)",
             transform=axA.transAxes, ha="right", va="bottom", fontsize=7.2,
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#F0FDF4", edgecolor="#86EFAC"))

    # --- Panel B: LTR5_Hs chr4:119.34 Mb Platelet / Arterial PDE5A & C4orf3 ---
    axB = fig.add_subplot(gs[0, 1])
    c4_rows = [r for r in m2_rows if r["lead"] == "LTR5_Hs_chr4_platelet"]
    c4_rows.sort(key=lambda r: float(r["pval"]))
    # Curate representative strongest hit per mechanistic target (blood + arteries + splicing)
    curated_c4 = [
        ("GTF2IP12", "eQTL", "Whole_Blood"),
        ("SEPTIN7P14", "eQTL", "Nerve_Tibial"),
        ("C4orf3", "eQTL", "Whole_Blood"),
        ("C4orf3", "eQTL", "Artery_Aorta"),
        ("C4orf3", "eQTL", "Artery_Tibial"),
        ("PDE5A", "sQTL", "Artery_Tibial"),
        ("PDE5A", "sQTL", "Artery_Aorta"),
        ("KLHL2P1", "eQTL", "Whole_Blood"),
        ("USP53", "sQTL", None),
    ]
    best_c4 = []
    for g_want, qt_want, t_want in curated_c4:
        matches = [r for r in c4_rows if r["gene_symbol"] == g_want and r["qtl_type"] == qt_want and (t_want is None or r["tissue"] == t_want)]
        if matches:
            r = matches[0]
            lbl_g = "C4orf3/ARLN" if g_want == "C4orf3" else g_want
            best_c4.append((f"{lbl_g} ({qt_want})\n{clean_tissue(r['tissue'])}", -math.log10(max(float(r["pval"]), 1e-120)), float(r["nes_elem_allele1"]), qt_want))
    best_c4.sort(key=lambda x: x[1])
    yb = np.arange(len(best_c4))
    cols_b = [C_PURPLE if x[3] == "sQTL" else (C_CRIMSON if x[2] > 0 else C_BLUE) for x in best_c4]
    axB.barh(yb, [x[1] for x in best_c4], color=cols_b, height=0.64, alpha=0.88)
    for i, (_, nlp, nes, qt) in enumerate(best_c4):
        axB.text(nlp + 1.5, i, f"NES {nes:+.2f}", va="center", fontsize=7.4, color="#1E293B")
    axB.set_yticks(yb)
    axB.set_yticklabels([x[0] for x in best_c4], fontsize=7.3)
    axB.set_xlim(0, max([x[1] for x in best_c4] + [20]) * 1.28)
    axB.set_xlabel("GTEx v10 Significance (−log10 P)")
    axB.set_title("B. LTR5_Hs chr4 (−41.5% 5mC, Platelet P=1.6e-25)", loc="left")
    axB.grid(axis="x", color=C_GRID, lw=0.7)
    axB.text(0.98, 0.05, "Red: eQTL ↑ | Blue: eQTL ↓ | Purple: sQTL\n+ MAGE indep. USP53 P_cond=2.6e-5",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.3", facecolor=C_LIGHT_BG, edgecolor="#CBD5E1"))

    # --- Panel C: HERV-E LTR2 chr3:119.70 Mb CFAP91 Pan-Tissue Repression ---
    axC = fig.add_subplot(gs[1, 0])
    l2_rows = [r for r in m2_rows if r["lead"] == "LTR2_chr3_HERVE_5mC" and r["gene_symbol"] == "CFAP91" and r["qtl_type"] == "eQTL"]
    l2_rows.sort(key=lambda r: float(r["pval"]))
    top_l2 = l2_rows[:10][::-1]
    yc = np.arange(len(top_l2))
    axC.barh(yc, [float(r["nes_elem_allele1"]) for r in top_l2], color=C_BLUE, height=0.64, alpha=0.88)
    axC.axvline(0, color="#475569", lw=1.0)
    for i, r in enumerate(top_l2):
        nes = float(r["nes_elem_allele1"])
        pv = float(r["pval"])
        axC.text(nes + 0.03, i, f"P={pv:.1e}", va="center", ha="left", fontsize=7.1, color="white", fontweight="bold")
    axC.set_yticks(yc)
    axC.set_yticklabels([clean_tissue(r["tissue"]) for r in top_l2], fontsize=7.8)
    axC.set_xlim(min([float(r["nes_elem_allele1"]) for r in top_l2] + [-1.0]) * 1.18, 0.06)
    axC.set_ylim(-2.2, len(top_l2) - 0.3)
    axC.set_xlabel("GTEx v10 CFAP91 Effect Size (NES, LTR2 Present vs Empty)")
    axC.set_title("C. HERV-E LTR2 chr3: +38.5% Dome → CFAP91 Silencing", loc="left")
    axC.grid(axis="x", color=C_GRID, lw=0.7)
    axC.text(0.02, 0.03, "32 GTEx tissues | ENCODE CHD4/MTA2/GATAD2B/TRIM22 | 79 bp from dELS (E2G=0.795)",
             transform=axC.transAxes, ha="left", va="bottom", fontsize=6.9,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF2F2", edgecolor="#FCA5A5"))

    # --- Panel D: HML-2 19q13.12 ZNF585A Terminal-Exon PolyA Trap ---
    axD = fig.add_subplot(gs[1, 1])
    z_rows = [r for r in m2_rows if r["lead"] == "HML2_19q13.12_ZNF585A" and r["gene_symbol"] == "ZNF585A" and r["qtl_type"] == "sQTL"]
    by_zt = {}
    for r in z_rows:
        t = r["tissue"]
        pv = float(r["pval"])
        if t not in by_zt or pv < float(by_zt[t]["pval"]):
            by_zt[t] = r
    top_z = sorted(by_zt.values(), key=lambda r: float(r["pval"]))[:10][::-1]
    yd = np.arange(len(top_z))
    nlps = [-math.log10(max(float(r["pval"]), 1e-220)) for r in top_z]
    axD.barh(yd, nlps, color=C_PURPLE, height=0.64, alpha=0.88)
    for i, nlp in enumerate(nlps):
        axD.text(nlp + 2.8, i, f"10^−{int(round(nlp))}", va="center", fontsize=7.4, color="#3B0764", fontweight="bold")
    axD.set_yticks(yd)
    axD.set_yticklabels([clean_tissue(r["tissue"]) for r in top_z], fontsize=7.8)
    axD.set_xlim(0, max(nlps + [20]) * 1.48)
    axD.set_xlabel("GTEx v10 ZNF585A sQTL Significance (−log10 P)")
    axD.set_title("D. HML-2 19q13.12: ZNF585A PolyA Trap (Height P=1e-32)", loc="left")
    axD.grid(axis="x", color=C_GRID, lw=0.7)
    axD.text(0.98, 0.05,
             "Kinnex Long-Read BAM:\n"
             "TSS (−58 kb) → provirus →\n"
             "polyA trap at +3,303 bp\n"
             "(+ ROSMAP DLPFC 1e-94)",
             transform=axD.transAxes, ha="right", va="bottom", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#F5F3FF", edgecolor="#C4B5FD"))

    fig.suptitle("Diverse Cis-Regulatory & Coding Mechanisms Across Top Multi-Omic Retroelement Leads", fontsize=12.2, fontweight="bold", y=0.97)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"[fig3] Saved {out_png}", file=sys.stderr)


# ==============================================================================
# FIGURE 4: Direct Causation, VNTR Dose-Response, & Honest Killer-Test Verdicts
# ==============================================================================
def make_fig4(plot_data: str, ot_dir: str, out_png: str) -> None:
    disc_rows = read_tsv(os.path.join(plot_data, "laneA", "laneA_discordant_donors_mage59.tsv"))
    vntr_rows = read_tsv(os.path.join(plot_data, "jobC3_vntr_donor_table.tsv"))
    vntr_json = json.load(open(os.path.join(plot_data, "jobC3_vntr_and_hml2_crispr_summary.json")))
    hml3_rows = read_tsv(os.path.join(plot_data, "jobC2_hml3_chr15_1753_replication.tsv"))
    hml3_json = json.load(open(os.path.join(plot_data, "jobC2_hml3_summary.json")))
    ot_json = json.load(open(os.path.join(ot_dir, "jobC4_opentargets_killertests_summary.json")))

    fig = plt.figure(figsize=(14.4, 9.0))
    gs = GridSpec(2, 2, hspace=0.40, wspace=0.38, left=0.15, right=0.96, top=0.91, bottom=0.08)

    # --- Panel A: HML-2 1p31.1b (SLC44A5) 9/9 Discordant Donors Direct Proof ---
    axA = fig.add_subplot(gs[0, 0])
    d1p = [
        r for r in disc_rows
        if r["label"] == "HML2_1p31.1b_SLC44A5"
        and r["snp_vid"] == "1:75384081:G:A"
        and r["concordant_mean_at_elem_dos"] != "NA"
        and r["concordant_mean_at_snp_dos"] != "NA"
    ]
    if d1p:
        d1p.sort(key=lambda r: float(r["y_cov_resid"]))
        ya = np.arange(len(d1p))
        for i, r in enumerate(d1p):
            y_obs = float(r["y_cov_resid"])
            m_el = float(r["concordant_mean_at_elem_dos"])
            m_sn = float(r["concordant_mean_at_snp_dos"])
            axA.plot([m_el, m_sn], [i, i], color="#CBD5E1", lw=2.2, zorder=1)
            axA.scatter([m_el], [i], color=C_TEAL, marker="s", s=54, zorder=3, label="Expected if Provirus Causal" if i == 0 else "")
            axA.scatter([m_sn], [i], color=C_SLATE, marker="x", s=54, lw=1.8, zorder=3, label="Expected if Tag-SNP Causal" if i == 0 else "")
            axA.scatter([y_obs], [i], color=C_CRIMSON, marker="o", s=62, edgecolor="white", lw=0.7, zorder=4, label="Observed Discordant Donor" if i == 0 else "")
        axA.set_yticks(ya)
        axA.set_yticklabels([f"{r['sample_id']} ({r['superpop']}: P={r['elem_dos']}, S={r['snp_aligned_dos']})" for r in d1p], fontsize=7.5)
        axA.axvline(0, color="#94A3B8", lw=0.8, ls=":")
        axA.set_xlabel("Covariate-Adjusted SLC44A5 Expression (Residual)")
        axA.set_title("A. HML-2 1p31.1b Direct Proof: 9/9 Discordant Donors Track Provirus", loc="left")
        axA.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=C_GRID, fontsize=7.2)
        axA.text(0.03, 0.96, "Binomial P = 0.0039 (9/9)\nJoint P_cond = 1.9e-7 vs SNP 0.67\nGEUVADIS non-MAGE: P = 3.0e-5",
                 transform=axA.transAxes, va="top", fontsize=7.4, fontweight="bold", color=C_TEAL,
                 bbox=dict(boxstyle="round,pad=0.32", facecolor="#ECFDF5", edgecolor="#6EE7B7"))
        axA.grid(axis="x", color=C_GRID, lw=0.7)

    # --- Panel B: POLYLTR_LTR10A 57-bp CACCTG VNTR Continuous Dose-Response ---
    axB = fig.add_subplot(gs[0, 1])
    g_col = {"0": C_CRIMSON, "1": C_AMBER, "2": C_BLUE}
    g_lbl = {"0": "rs2537856 G/G (long risk)", "1": "rs2537856 G/A (het)", "2": "rs2537856 A/A (short)"}
    all_x, all_y = [], []
    for gval in ("0", "1", "2"):
        xs_m, ys_m, xs_g, ys_g = [], [], [], []
        for r in vntr_rows:
            if r["rs2537856_alt"] != gval:
                continue
            xkb = float(r["donor_span_delta_bp"]) / 1000.0
            if r["mage_znf554"] != "NA":
                xs_m.append(xkb); ys_m.append(float(r["mage_znf554"]))
                all_x.append(xkb); all_y.append(float(r["mage_znf554"]))
            elif r["geuv_znf554_rint"] != "NA":
                xs_g.append(xkb); ys_g.append(float(r["geuv_znf554_rint"]))
                all_x.append(xkb); all_y.append(float(r["geuv_znf554_rint"]))
        if xs_m:
            axB.scatter(xs_m, ys_m, color=g_col[gval], marker="o", s=42, alpha=0.88, edgecolor="white", lw=0.5, label=g_lbl[gval])
        if xs_g:
            axB.scatter(xs_g, ys_g, color=g_col[gval], marker="^", s=40, alpha=0.72, edgecolor="white", lw=0.5)

    # Regression trendline across MAGE+GEUVADIS
    if len(all_x) >= 10:
        slope, intercept = np.polyfit(all_x, all_y, 1)
        xline = np.linspace(min(all_x), max(all_x), 100)
        axB.plot(xline, slope * xline + intercept, color="#1E293B", lw=1.6, ls="--", zorder=2)

    # Highlight NA19099 intermediate allele
    na19 = [r for r in vntr_rows if r["sample_id"] == "NA19099"]
    if na19 and na19[0]["geuv_znf554_rint"] != "NA":
        nx = float(na19[0]["donor_span_delta_bp"]) / 1000.0
        ny = float(na19[0]["geuv_znf554_rint"])
        axB.annotate("NA19099\n(−433/−189 bp\nintermediate)", xy=(nx, ny), xytext=(-0.98, -1.05),
                     arrowprops=dict(arrowstyle="->", color="#1E293B", lw=1.1), fontsize=7.3, fontweight="bold")

    m_t = vntr_json["vntr_continuous_dose_audit"]["mage59_continuous_tests"]["ZNF554_vntr_len_kb"]
    g_t = vntr_json["vntr_continuous_dose_audit"]["geuvadis51_continuous_tests"]["ZNF554_vntr_len_kb"]
    axB.set_xlabel("Diploid VNTR Length Shift (kb; r=0.95 with CACCTG/ZEB1 motifs)")
    axB.set_ylabel("ZNF554 Expression (Inverse-Normal)")
    axB.set_title("B. LTR10A-Adjacent 57-bp VNTR Beats rs2537856 on ZNF554", loc="left")
    axB.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=C_GRID, fontsize=7.2)
    axB.text(0.03, 0.05,
             f"Circles: MAGE (n=59) | Triangles: GEUVADIS (n=51)\n"
             f"MAGE: P={m_t['vntr_marg_p']:.1e} (ΔAIC={m_t['delta_aic_vntr_minus_snp']:.1f} vs SNP)\n"
             f"VNTR|SNP P={m_t['vntr_given_rs2537856_p']:.3f} vs SNP|VNTR P={m_t['rs2537856_given_vntr_p']:.2f}\n"
             f"GEUVADIS: P={g_t['vntr_marg_p']:.1e}",
             transform=axB.transAxes, va="bottom", fontsize=7.2,
             bbox=dict(boxstyle="round,pad=0.32", facecolor=C_LIGHT_BG, edgecolor="#CBD5E1"))
    axB.grid(color=C_GRID, lw=0.6)

    # --- Panel C: HERV-W / NRCAM Killer Test (Open Targets v4 PIPs) ---
    axC = fig.add_subplot(gs[1, 0])
    # Exact verified PIPs from jobC4_opentargets_killertests_summary.json & jobC4_target_supplement.json
    studies = [
        ("Circ. NRCAM\nGWAS (n=58k)", 0.000, 0.8236, 0.000),
        ("UKB-PPP EUR\npQTL (n=34k)", 0.0213, 0.1565, 0.0236),
        ("MAGE LCL\neQTL (n=731)", 0.000, 0.0788, 0.1327),
        ("IBDverse\nPlasma Cell", 0.000, 0.0833, 0.000),
        ("GTEx v10\nColon eQTL", 0.000, 0.0478, 0.0316),
        ("CommonMind\nDLPFC sQTL★", 0.1863, 0.0068, 0.0060),
    ]
    xc = np.arange(len(studies))
    w = 0.26
    axC.bar(xc - w, [s[1] for s in studies], width=w, color=C_TEAL, label="HERV-W gag FS (7:108340388)")
    axC.bar(xc,     [s[2] for s in studies], width=w, color=C_CRIMSON, label="rs12056165 (7:108339051)")
    axC.bar(xc + w, [s[3] for s in studies], width=w, color=C_SLATE, label="rs66526866 (7:108321010)")
    for i, (_, p1, p2, p3) in enumerate(studies):
        mx = max(p1, p2, p3)
        if i == 0:
            axC.text(i, p2 + 0.02, "0.824", ha="center", fontsize=7.4, fontweight="bold", color=C_CRIMSON)
        elif i == 5:
            axC.text(i - w, p1 + 0.02, "0.186\n(27×)", ha="center", fontsize=7.4, fontweight="bold", color=C_TEAL)

    axC.set_xticks(xc)
    axC.set_xticklabels([s[0] for s in studies], fontsize=7.5)
    axC.set_ylim(0, 0.96)
    axC.set_ylabel("Fine-Mapping Posterior Probability (PIP)")
    axC.set_title("C. HERV-W / NRCAM Killer Test: Expression Ruled Out, Brain sQTL Specific", loc="left")
    axC.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=C_GRID, fontsize=7.3)
    axC.grid(axis="y", color=C_GRID, lw=0.7)

    # --- Panel D: HML-3 chr15 Intact vs Intact_FS_End Honest Replication Verdict ---
    axD = fig.add_subplot(gs[1, 1])
    pick_h3 = [
        ("Mandage Discovery (HPRC, n=211)", "Mandage2017_EBV", "DISCOVERY_HPRC", C_AMBER),
        ("Mandage Indep. ALL (non-HPRC, n=1,542)", "Mandage2017_EBV", "INDEPENDENT_NON_HPRC_ALL", C_SLATE),
        ("Mandage Indep. AFR (n=443)", "Mandage2017_EBV", "INDEP_NON_HPRC_AFR", C_SLATE),
        ("Mandage Indep. EUR (n=372)", "Mandage2017_EBV", "INDEP_NON_HPRC_EUR", C_SLATE),
        ("Mandage Indep. EAS (n=338)", "Mandage2017_EBV", "INDEP_NON_HPRC_EAS", C_SLATE),
        ("Houldcroft Discovery (HPRC, n=64)", "Houldcroft2014_EBV", "DISCOVERY_HPRC", C_AMBER),
        ("Houldcroft Indep. ALL (non-HPRC, n=599)", "Houldcroft2014_EBV", "INDEPENDENT_NON_HPRC_ALL", C_CRIMSON),
    ]
    h3_map = {(r["cohort"], r["subset"]): r for r in hml3_rows if r["predictor"] == "RIDGE_IMPUTED_INTACT_VS_FS_END"}
    plot_h3 = []
    for lbl, coh, sub, col in pick_h3:
        r = h3_map.get((coh, sub))
        if r:
            b = float(r["beta_rank_int"])
            se = float(r["se"])
            pv = float(r["pval_ols"])
            n = int(r["n"])
            plot_h3.append((lbl.split(" (")[0] + f" (n={n})", b, se, pv, col))

    plot_h3 = plot_h3[::-1]
    yd = np.arange(len(plot_h3))
    axD.axvline(0, color="#334155", lw=1.1, ls="--", zorder=1)
    for i, (lbl, b, se, pv, col) in enumerate(plot_h3):
        axD.errorbar(b, i, xerr=1.96 * se, fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=3.5, markersize=6.5, zorder=3)
        axD.text(b + 1.96 * se + 0.03, i, f"P={pv:.3g}", va="center", ha="left", fontsize=7.4, color="#1E293B", fontweight="bold" if pv < 0.05 else "normal")

    axD.set_yticks(yd)
    axD.set_yticklabels([x[0] for x in plot_h3], fontsize=7.6)
    axD.set_xlim(-0.56, 0.88)
    axD.set_ylim(-2.1, len(plot_h3) - 0.4)
    axD.set_xlabel("EBV Copy Number Effect (β ± 95% CI, Ridge-Imputed Intact Dosage)")
    axD.set_title("D. HML-3 chr15: Solved Genotyping, Fails Replication", loc="left")
    cv = hml3_json["validation"]["ridge_5fold_cv"]
    axD.text(0.02, 0.03,
             f"Multiallelic mod-3 + Ridge CV: r={cv['cv_r']:.3f}, R²={cv['cv_r2']:.3f}, Acc={cv['cv_rounded_dosage_acc']*100:.1f}%\n"
             f"Verdict: Discovery false positive (Indep. n=1,542 P=0.997; qPCR flips sign)",
             transform=axD.transAxes, va="bottom", ha="left", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.30", facecolor="#FEF2F2", edgecolor="#FCA5A5"))
    axD.grid(axis="x", color=C_GRID, lw=0.7)

    fig.suptitle("Causal Fine-Mapping & Independent Replication Verdicts Across Prioritized Candidates", fontsize=12.2, fontweight="bold", y=0.97)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"[fig4] Saved {out_png}", file=sys.stderr)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Generate 4 publication-grade mechanistic figures.")
    ap.add_argument("--plot-data", required=True)
    ap.add_argument("--ot-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--only", default="all", help="Comma-separated subset of 1,2,3,4 or all")
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    set_pub_style()
    wanted = {"1", "2", "3", "4"} if args.only == "all" else set(args.only.split(","))

    if "1" in wanted:
        make_fig1(args.plot_data, os.path.join(args.outdir, "fig1_epigenetic_polarity_127sololtr.png"))
    if "2" in wanted:
        make_fig2(args.plot_data, args.ot_dir, os.path.join(args.outdir, "fig2_hml2_scan_00010_cardiometabolic.png"))
    if "3" in wanted:
        make_fig3(args.plot_data, os.path.join(args.outdir, "fig3_multiomic_leads_pnma8b_platelet_ltr2_19q13.png"))
    if "4" in wanted:
        make_fig4(args.plot_data, args.ot_dir, os.path.join(args.outdir, "fig4_causation_replication_killertests.png"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
