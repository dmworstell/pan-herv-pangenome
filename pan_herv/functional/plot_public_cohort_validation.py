#!/usr/bin/env python3
"""
Generate publication-grade 300-DPI 4-panel figure:
  fig5_public_cohort_clinical_validation.png

Summarizes real-data biobank validation across Broad CMDKP (n up to 3.74M),
FinnGen R12 (n=500,348), Open Targets v4 95% credible sets, GTEx v10 peak audits,
and Pax 1KGP 30x (n=368 HPRC & n=2,111 full 1KGP EUR/AFR/EAS) trans-ancestry LD.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np


OUT_FIG = Path(
    "/Users/Daniel/.gemini/antigravity/brain/b76dcc58-4c90-4338-b9df-dcaf3f32b265"
    "/fig5_public_cohort_clinical_validation.png"
)


def main() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
    })

    fig = plt.figure(figsize=(18.2, 14.0), dpi=300, facecolor="white")
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.05, 1.0],
        width_ratios=[1.0, 1.10],
        hspace=0.31,
        wspace=0.28,
        left=0.135, right=0.975, top=0.912, bottom=0.055,
    )

    fig.suptitle(
        "Public Biobank Validation & Trans-Ancestry Fine-Mapping of Polymorphic Retroelement Leads",
        fontsize=16.5, fontweight="bold", y=0.968, color="#111827",
    )
    fig.text(
        0.5, 0.938,
        "Broad CMDKP/HugeAMP (n up to 3.74M)  |  FinnGen R12 (n = 500,348)  |  Open Targets v4 95% Credible Sets  |  GTEx v10 & 1KGP 30x LD (EUR=633, AFR=893, EAS=585)",
        ha="center", fontsize=10.5, color="#4B5563",
    )

    # =========================================================================
    # PANEL A: HML2_SCAN_00010 (chr15:63.08 Mb) Protective Cardiorenal Profile
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    a_items = [
        ("Creatinine (1.07M)", 3.27e-44, "↓ -0.0051", "Renal"),
        ("eGFR crea (3.41M)", 3.87e-38, "↑ +0.0054", "Renal"),
        ("Cystatin C (438k)", 6.13e-36, "↓ -0.0230", "Renal"),
        ("eGFR crea+cys (407k)", 1.27e-35, "↑ +0.0273", "Renal"),
        ("Triglycerides (2.95M)", 2.05e-33, "↓ -0.0132", "Lipid"),
        ("HDL Chol. (2.62M)", 9.63e-33, "↑ +0.0120", "Lipid"),
        ("Platelet Vol. (1.81M)", 2.34e-27, "↓ -0.0174", "Heme/BP"),
        ("ApoA1 (399k)", 4.02e-17, "↑ +0.0167", "Lipid"),
        ("Systolic BP (3.38M)", 4.20e-14, "↓ -0.0101", "Heme/BP"),
        ("Clinical CKD (458k)*", 2.71e-05, "↓ -0.0204", "Clinical"),
        ("FinnGen Statin (500k)", 7.65e-04, "↓ -0.0183", "Clinical"),
        ("FinnGen HTN (500k)", 2.67e-03, "↓ -0.0167", "Clinical"),
        ("Clinical CAD (1.36M)", 4.72e-03, "↓ -0.0130", "Clinical"),
    ]
    a_items = a_items[::-1]
    cat_colors = {
        "Renal": "#0F766E",
        "Lipid": "#1D4ED8",
        "Heme/BP": "#4F46E5",
        "Clinical": "#D97706",
    }
    y_a = np.arange(len(a_items))
    vals_a = [-math.log10(x[1]) for x in a_items]
    cols_a = [cat_colors[x[3]] for x in a_items]

    axA.barh(y_a, vals_a, height=0.68, color=cols_a, alpha=0.90, edgecolor="#1F2937", linewidth=0.5, zorder=2)
    axA.axvline(-math.log10(5e-8), color="#DC2626", linestyle="--", linewidth=1.1, zorder=1)
    axA.text(-math.log10(5e-8) + 0.5, len(a_items) - 0.15, "P=5e-8", color="#DC2626", fontsize=7.9, fontweight="bold", va="bottom", ha="left")

    for i, (lbl, pv, dir_str, cat) in enumerate(a_items):
        v = -math.log10(pv)
        axA.text(
            v + 0.75, i, f"{dir_str}  (P={pv:.1e})", va="center", ha="left", fontsize=8.0, color="#111827",
            bbox=dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none", alpha=0.88), zorder=3,
        )

    axA.set_yticks(y_a)
    axA.set_yticklabels([x[0] for x in a_items], fontsize=8.6)
    axA.set_ylim(-0.6, len(a_items) + 0.25)
    axA.set_xlim(0, 62)
    axA.set_xlabel("-log10(P)  [All 13/13 polarized to HML2_SCAN_00010 PRESENT = protective]", fontsize=9.2, fontweight="bold")
    axA.set_title("A. HML2_SCAN_00010 (chr15:63.08 Mb): Uniform Cardiorenal Protection", fontsize=11.5, fontweight="bold", loc="left", pad=8)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.grid(axis="x", linestyle=":", alpha=0.4)

    leg_a = [mpatches.Patch(color=c, label=k) for k, c in cat_colors.items()]
    axA.legend(handles=leg_a, loc="lower right", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=8.2, title="Trait Domain", title_fontsize=8.3)
    axA.text(
        0.99, 0.32,
        "*Clinical CKD replicates in:\n  MVP AA (P=0.025, b=-0.029)\n  MVP HS (P=0.044, b=-0.043)\n  MVP EU (P=0.034, b=-0.014)\n  CKDGen (P=0.005, b=-0.026)",
        transform=axA.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFFBEB", edgecolor="#F59E0B", linewidth=0.9),
        color="#78350F",
    )

    # =========================================================================
    # PANEL B: chr15:63.05-63.14 Mb TPM1 vs LACTB Separation + Credible-Set PIP
    # =========================================================================
    gsB = gs[0, 1].subgridspec(2, 1, height_ratios=[1.05, 1.0], hspace=0.52)
    axB1 = fig.add_subplot(gsB[0, 0])
    axB2 = fig.add_subplot(gsB[1, 0])

    # Top: Regional Peak Separation (4 markers x 4 traits)
    markers = [
        "TPM1-AS (-23 kb)\nrs4238372\nr² EUR=.49 AFR=.29",
        "TPM1 Visc (-11 kb)\nrs8519\nr² EUR=.79 AFR=.18",
        "HML2_00010 (0 kb)\nrs2652806 [TAG]\nr² EUR=1.0 AFR=.80",
        "LACTB #1 (+57.5 kb)\nrs56318679\nr² EUR=.22 AFR=.04",
    ]
    t_crea = [-math.log10(1.43e-26), -math.log10(2.51e-33), -math.log10(3.27e-44), -math.log10(8.27e-3)]
    t_tg   = [-math.log10(3.40e-48), -math.log10(1.19e-31), -math.log10(2.05e-33), -math.log10(1.69e-9)]
    t_lact = [14.0, 15.1, -math.log10(2.68e-17), -math.log10(3.75e-55)]
    t_ckd  = [-math.log10(1.50e-4), -math.log10(3.39e-2), -math.log10(2.71e-5), -math.log10(0.829)]

    x_m = np.arange(len(markers))
    w = 0.24
    axB1.bar(x_m - w, t_crea, width=w, label="Creatinine (CMDKP)", color="#0F766E", edgecolor="#1F2937", linewidth=0.45)
    axB1.bar(x_m,     t_tg,   width=w, label="Triglycerides (CMDKP)", color="#1D4ED8", edgecolor="#1F2937", linewidth=0.45)
    axB1.bar(x_m + w, t_lact, width=w, label="LACTB Muscle eQTL (GTEx)", color="#9CA3AF", edgecolor="#1F2937", linewidth=0.45)

    # Highlight HML2 peak & LACTB null CKD/CAD
    axB1.annotate("CKD P=2.7e-5\nCAD P=0.0047", xy=(2 - w, t_crea[2]), xytext=(1.28, 53.5),
                  fontsize=7.6, fontweight="bold", color="#0F766E",
                  arrowprops=dict(arrowstyle="->", color="#0F766E", lw=0.9))
    axB1.annotate("CKD P=0.83 (NULL)\nCAD P=0.82 (NULL)\nSuccinylcarn. 4e-104", xy=(3 + w, t_lact[3]), xytext=(2.15, 58.0),
                  fontsize=7.2, fontweight="bold", color="#991B1B",
                  bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.7),
                  arrowprops=dict(arrowstyle="->", color="#991B1B", lw=0.9))

    axB1.set_xticks(x_m)
    axB1.set_xticklabels(markers, fontsize=7.8)
    axB1.set_ylim(0, 78)
    axB1.set_ylabel("-log10(P)", fontsize=8.8, fontweight="bold")
    axB1.set_title("B. chr15 Regional Peak Separation (LACTB Ruled Out) & Trans-Ancestry CS PIP Lock", fontsize=11.2, fontweight="bold", loc="left", pad=8)
    axB1.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=7.2)
    axB1.spines["top"].set_visible(False)
    axB1.spines["right"].set_visible(False)
    axB1.grid(axis="y", linestyle=":", alpha=0.4)

    # Bottom: Cumulative PIP inside the <=2kb, r2_EUR=1.0, r2_AFR>=0.75 HML2 core
    cs_rows = [
        ("IDL Cholesterol (6.5e-25)", 0.9526, 0.9526),
        ("IDL Triglycerides (4.8e-21)", 0.9213, 0.9516),
        ("TPM1 Adipose tuQTL (5.1e-15)", 0.9048, 0.9500),
        ("eGFR Meta (3.6e-36)", 0.9051, 0.9664),
        ("MVP 19%-AFR Creatinine", 0.8658, 0.9523),
        ("MVP 19%-AFR eGFR", 0.8625, 0.9508),
        ("TPM1 DLPFC eQTL (8.7e-11)", 0.8495, 0.9500),
    ][::-1]
    y_b2 = np.arange(len(cs_rows))
    core_pip = [r[1] for r in cs_rows]
    rest_pip = [max(0.0, r[2] - r[1]) for r in cs_rows]
    axB2.barh(y_b2, core_pip, height=0.64, color="#0F766E", label="<=2 kb of HML2 & r²_EUR=1.0 & r²_AFR>=0.75")
    axB2.barh(y_b2, rest_pip, left=core_pip, height=0.64, color="#D1D5DB", label="Other 95% CS variants")
    for i, (lbl, cp, tp) in enumerate(cs_rows):
        pct = 100.0 * cp / tp
        axB2.text(tp + 0.015, i, f"{cp:.3f} / {tp:.3f} ({pct:.1f}%)", va="center", fontsize=8.0, fontweight="bold", color="#111827")
    axB2.set_yticks(y_b2)
    axB2.set_yticklabels([r[0] for r in cs_rows], fontsize=8.2)
    axB2.set_xlim(0, 1.35)
    axB2.set_xlabel("Cumulative 95% Credible-Set Posterior Probability (PIP)", fontsize=8.8, fontweight="bold")
    axB2.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=7.7)
    axB2.spines["top"].set_visible(False)
    axB2.spines["right"].set_visible(False)
    axB2.grid(axis="x", linestyle=":", alpha=0.4)

    # =========================================================================
    # PANEL C: LTR5_Hs chr4:119.34 Mb (-42.3% 5mC, ARLN/PDE5A) Cardiovascular & Blood
    # =========================================================================
    axC = fig.add_subplot(gs[1, 0])
    c_items = [
        ("Platelet Count (2.26M, 100% CS)", 1.18e-40, "↑ +0.0175", "Blood"),
        ("Plateletcrit (854k, 84% CS)", 2.86e-22, "↑ +0.0180", "Blood"),
        ("ARLN Aorta eQTL (r²_AFR=.99)", 8.63e-17, "↑ Aortic", "QTL"),
        ("WBC Count (2.36M, -373bp)", 2.78e-16, "↑ +0.0113", "Blood"),
        ("Diastolic BP (3.74M)", 1.16e-14, "↑ +0.0095", "BP"),
        ("Clinical CAD Meta (1.46M)*", 5.04e-12, "↑ +0.0281", "CAD/MI"),
        ("Aragam 2022 CAD (714k)", 1.97e-10, "↑ +0.0288", "CAD/MI"),
        ("FinnGen Athero. (500k)", 8.64e-08, "↑ +0.0392", "CAD/MI"),
        ("Systolic BP (3.72M)", 1.27e-07, "↑ +0.0063", "BP"),
        ("Clinical MI Meta (487k)", 2.50e-07, "↑ +0.0252", "CAD/MI"),
        ("FinnGen IHD (500k)", 5.07e-07, "↑ +0.0326", "CAD/MI"),
        ("FinnGen Statin Rx (500k)", 2.84e-06, "↑ +0.0243", "CAD/MI"),
        ("East Asian BBJ CAD (131k)", 7.60e-03, "↑ +0.0262", "CAD/MI"),
    ][::-1]
    c_cols_map = {
        "Blood": "#2563EB",
        "QTL": "#7C3AED",
        "BP": "#D97706",
        "CAD/MI": "#BE123C",
    }
    y_c = np.arange(len(c_items))
    vals_c = [-math.log10(x[1]) for x in c_items]
    cols_c = [c_cols_map[x[3]] for x in c_items]
    axC.barh(y_c, vals_c, height=0.68, color=cols_c, alpha=0.90, edgecolor="#1F2937", linewidth=0.5, zorder=2)
    axC.axvline(-math.log10(5e-8), color="#DC2626", linestyle="--", linewidth=1.1, zorder=1)
    axC.text(-math.log10(5e-8) + 0.5, len(c_items) - 0.15, "P=5e-8", color="#DC2626", fontsize=7.9, fontweight="bold", va="bottom", ha="left")
    for i, (lbl, pv, dir_str, cat) in enumerate(c_items):
        v = -math.log10(pv)
        axC.text(
            v + 0.65, i, f"{dir_str}  (P={pv:.1e})", va="center", ha="left", fontsize=7.9, color="#111827",
            bbox=dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none", alpha=0.88), zorder=3,
        )

    axC.set_yticks(y_c)
    axC.set_yticklabels([x[0] for x in c_items], fontsize=8.4)
    axC.set_ylim(-0.6, len(c_items) + 0.25)
    axC.set_xlim(0, 56)
    axC.set_xlabel("-log10(P)  [Polarized to LTR5_Hs PRESENT: -42.3% 5'-face 5mC valley]", fontsize=9.0, fontweight="bold")
    axC.set_title("C. LTR5_Hs chr4:119.34 Mb: Co-Flagship Platelet, BP & Clinical CAD/MI Risk", fontsize=11.4, fontweight="bold", loc="left", pad=8)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.grid(axis="x", linestyle=":", alpha=0.4)

    leg_c = [mpatches.Patch(color=c, label=k) for k, c in c_cols_map.items()]
    axC.legend(handles=leg_c, loc="lower right", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=8.1)
    axC.text(
        0.99, 0.28,
        "*rs1814813 (r²_ALL=1.0 with LTR5_Hs)\n beats -95kb FinnGen CAD lead rs13139045\n on CAD (5.0e-12 vs 6.2e-12), MI, DBP & Plt.\n AFR LD: locked to Plt/ARLN (r²=.99-1.0),\n decouples from -95kb CAD (r²_AFR=.20).",
        transform=axC.transAxes, ha="right", va="bottom", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF1F2", edgecolor="#BE123C", linewidth=0.9),
        color="#881337",
    )

    # =========================================================================
    # PANEL D: Confounder-Audited Verdict Matrix Across All 8 Validated Leads
    # =========================================================================
    axD = fig.add_subplot(gs[1, 1])
    axD.axis("off")
    axD.set_title("D. Confounder & GCTA-COJO Conditional Verdict Scorecard (1KGP n=2,111)", fontsize=11.3, fontweight="bold", loc="left", pad=8)

    table_rows = [
        ("HML2_SCAN_00010\nchr15:63.08 Mb (TPM1)", "20-kb 5mC/FIRE\nTPM1 tuQTL 95% CS", "Crea 3.3e-44; eGFR 3.9e-38\nCKD 2.7e-5 (AA/HS/EU)", "LACTB r²_AFR=.04\n(CKD/CAD NULL)", "TIER 1: LOCKED\n(86-100% CS PIP)", "#DCFCE7", "#166534"),
        ("LTR5_Hs chr4:119.34\nARLN / PDE5A", "-42.3% 5'-face 5mC\nKinnex P=1.7e-4", "Plt 1.2e-40; CAD 5.0e-12\nFG Athero 8.6e-8; EA CAD", "COJO CAD P_c=2.8e-8\nDBP null (P_c=0.88)", "TIER 1: CO-FLAGSHIP\n(100% Plt CS + CAD)", "#DCFCE7", "#166534"),
        ("HML2_SCAN_00008\nchr12:123.58 Mb (DDX55)", "-3.8% 5mC; Kinnex\nDDX55 48t; TMED2 #10", "HDL 1.2e-19 (2.62M)\nWHRadjBMI 4.4e-8", "CCDC92/ZNF664 r²=.002\nCOJO HDL P_c=9.3e-22", "TIER 2: INDEPENDENT\nSECONDARY HDL LOCUS", "#DBEAFE", "#1E40AF"),
        ("POLYLTR_MLT1A1\nchr2:159.99 Mb (PLA2R1)", "ENCODE dELS (0bp)\nPLA2R1 sQTL #1 peak", "MN 2.3e-33 (OR 1.50)\nBMI 3.6e-7; FG 2.5e-7", "COJO MN P_c=4.2e-6*\nPlatCrit null (0.12)", "TIER 2: SECONDARY\nMN MODIFIER (EU+EA)", "#DBEAFE", "#1E40AF"),
        ("HML-2 19q13.12\nZNF585A polyA trap", "Kinnex 3'-trunc.\nP=2.5e-5 (AF 57%)", "Height 5.6e-57 (2.02M)\nFG 8.1e-24; eGFR 1.0e-18", "Direct structural\npolyA termination", "TIER 2: REPLICATED\nTRANSCRIPT TRAP", "#DBEAFE", "#1E40AF"),
        ("CURATED_PNMA8B\nchr19:46.49 Mb capsid", "p.Gly163Ser + long\ncapsid; Kinnex 3e-4", "Chronotype 3.7e-8 (1.24M)\nPNMA8B brain eQTL 98% CS", "Chrono PIP .88 on\nrs145624414 (r²=.65)", "TIER 2: BRAIN eQTL\n(TEST BOTH IN LAB)", "#FEF3C7", "#92400E"),
        ("POLYLTR_LTR36\nchr18:4.81 Mb (DLGAP1)", "+39.8% 5mC dome\non CTCF-only (0bp)", "Mono 9.8e-11; Hb 6.3e-9\nCAD 1.9e-3; Stroke 1.9e-3", "DLGAP1 peak -9kb\n(gap 30.1 log10)", "TIER 3: EPIGENETIC\nCTCF BARRIER LEAD", "#FEF3C7", "#92400E"),
        ("HML2_SCAN_00020\nchr6:160.85 Mb (LPA)", "-6.1% 5mC; Hi-C TAD\ninsulation +0.265", "Lp(a) 9.3e-150 (b=+0.06)\nLDL 4.0e-7; CAD 1.4e-3", "rs10455872 r²=.013\nLPA KIV-2 caution!", "CAVEAT: NEEDS KIV-2\nCONDITIONAL AUDIT", "#FEE2E2", "#991B1B"),
    ]

    col_x = [0.00, 0.215, 0.405, 0.620, 0.805]
    col_w = [0.210, 0.185, 0.210, 0.180, 0.195]
    headers = ["Locus / Target", "Local Epigenome/RNA", "Public Biobank Replication", "Confounder Audit", "Pre-Wet-Lab Verdict"]

    # Header bar
    y_top = 0.96
    row_h = 0.107
    for j, h in enumerate(headers):
        rect = mpatches.FancyBboxPatch(
            (col_x[j], y_top - 0.055), col_w[j], 0.052,
            boxstyle="round,pad=0.003", facecolor="#1F2937", edgecolor="none",
            transform=axD.transAxes,
        )
        axD.add_patch(rect)
        axD.text(col_x[j] + col_w[j]/2, y_top - 0.029, h, transform=axD.transAxes,
                 ha="center", va="center", fontsize=8.0, fontweight="bold", color="white")

    for i, (loc, epi, bio, conf, verd, bg, fg) in enumerate(table_rows):
        y0 = y_top - 0.065 - (i + 1) * row_h
        row_bg = "#F9FAFB" if i % 2 == 0 else "#FFFFFF"
        vals = [loc, epi, bio, conf, verd]
        for j, txt in enumerate(vals):
            fc = bg if j == 4 else row_bg
            ec = fg if j == 4 else "#E5E7EB"
            lw = 0.9 if j == 4 else 0.5
            rect = mpatches.FancyBboxPatch(
                (col_x[j], y0 + 0.006), col_w[j], row_h - 0.010,
                boxstyle="round,pad=0.003", facecolor=fc, edgecolor=ec, linewidth=lw,
                transform=axD.transAxes,
            )
            axD.add_patch(rect)
            axD.text(
                col_x[j] + col_w[j]/2, y0 + row_h/2 + 0.001, txt,
                transform=axD.transAxes, ha="center", va="center",
                fontsize=7.05 if j < 4 else 7.1,
                fontweight="bold" if j in (0, 4) else "normal",
                color=fg if j == 4 else "#111827",
                linespacing=1.22,
            )

    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Saved {OUT_FIG}")


if __name__ == "__main__":
    main()
