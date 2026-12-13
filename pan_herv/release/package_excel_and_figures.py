#!/usr/bin/env python3
"""Package the Pan-HERV & Human Retroelement Population Genetic Variation Reference (v1.0).

Takes the Pax-generated tables/, genomic_tracks/, and reference_build_summary.json and creates:
  1. Styled 12-sheet Excel workbook: PanHERV_Pangenome_Reference_v1.0.xlsx
  2. Two 300-DPI Reference Overview Figures (figR1 + figR2) + copies of mechanistic Figures 1-4
  3. Publication-grade README.md, SCHEMA_DATA_DICTIONARY.md, CITATION.cff, DATA_LICENSE.md
  4. Cryptographic MD5SUMS and SHA256SUMS across all release files
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
from scipy import stats
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from pan_herv.functional.make_mechanistic_figures import (
    C_AMBER,
    C_BLUE,
    C_CRIMSON,
    C_GRID,
    C_LIGHT_BG,
    C_PURPLE,
    C_SLATE,
    C_TEAL,
    set_pub_style,
)

SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
SP_COLORS = {
    "AFR": "#C0392B",
    "AMR": "#D97706",
    "EAS": "#1F8A70",
    "EUR": "#1D5B9B",
    "SAS": "#6D4C9E",
}

SHEET_SPECS = [
    ("01_Cohort_377_Donors", "01_cohort_377_donors.tsv", "377 HPRC R2+R3 donors: superpopulation, sex, cohort overlaps, and diploid Pfam-intact retroelement burdens"),
    ("02_Master_Locus_Catalog", "02_master_locus_catalog_GRCh38.tsv", "All assayed GRCh38 primary + HPRC R3 net-new retroelement & solo-LTR loci with structural presence frequencies"),
    ("03_Polymorphic_PopGen", "03_polymorphic_traits_popgen_754hap.tsv", "All 2,489 polymorphic traits: 5-superpopulation AFs, Hudson F_ST, exact autosomal HWE, 1KGP tag-SNPs, and functional flags"),
    ("04_ORF_Intactness", "04_orf_intactness_by_locus_GRCh38.tsv", "16,013 Pfam-verified ATG-initiated ORF locus-features across all HERVs, LINE-1 ORF1/ORF2, and domesticated Metaviridae"),
    ("05_Ref_Disrupted_Rescued", "05_ref_disrupted_rescued_orfs_GRCh38.tsv", "GRCh38-disrupted or reference-absent ORFs restored to Pfam-verified intact coding state in human pangenome haplotypes"),
    ("06_LINE1_RC_Catalog", "06_line1_replication_competent_catalog.tsv", "Dedicated LINE-1 ORF1 + ORF2 intactness and dual-intact replication-competent (RC) population genetics catalog"),
    ("07_SoloLTR_217_Atlas", "07_polymorphic_sololtr_217_purified_atlas.tsv", "All 217 polymorphic solo-LTR candidates purified into 127 canonical solo-LTRs vs 40 VNTRs + 5mC polarity, GTEx v10, and ENCODE"),
    ("08_HML2_Updated_377", "08_hml2_updated_377donor_reference.tsv", "Direct 377-donor / 754-haplotype HPRC R2+R3 update to the 292-donor HML-2 reference (including non-reference HML2_SCAN loci)"),
    ("09_GWAS_QTL_Atlas", "09_tagsnps_gwas_qtl_functional_atlas.tsv", "Unified GOLD-LD (r2>=0.8) GWAS Catalog (P<5e-8), MAGE fine-mapped eQTL/sQTL, and direct MAGE cis-eQTL atlas"),
    ("10_Epigenome_Atlas", "10_epigenome_fire_5mc_hic_kinnex_atlas.tsv", "Significant Fiber-seq FIRE chromatin accessibility, PacBio 5mC methylation, Hi-C TAD insulation, and Kinnex RNA hits"),
    ("11_Validated_Leads", "11_validated_mechanistic_leads_summary.tsv", "Curated synthesis of flagship mechanistic leads, Open Targets v4 colocalizations, and honest killer-test verdicts"),
]


def _parse_cell(val: str):
    if val in ("", "NA", "None", None):
        return None
    try:
        if "." not in val and "e" not in val.lower():
            return int(val)
    except ValueError:
        pass
    try:
        fv = float(val)
        if not math.isnan(fv) and not math.isinf(fv):
            return fv
    except ValueError:
        pass
    return val


def build_excel_workbook(release_dir: str, summary: dict) -> str:
    """Create styled 12-sheet PanHERV_Pangenome_Reference_v1.0.xlsx."""
    wb = openpyxl.Workbook()
    ws0 = wb.active
    ws0.title = "00_README_and_Schema"

    title_font = Font(name="Calibri", size=15, bold=True, color="FFFFFF")
    sec_font = Font(name="Calibri", size=11, bold=True, color="1B365D")
    hdr_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    bold_font = Font(name="Calibri", size=10, bold=True, color="1E293B")
    body_font = Font(name="Calibri", size=10, color="1E293B")

    navy_fill = PatternFill("solid", fgColor="1B365D")
    sub_fill = PatternFill("solid", fgColor="E2E8F0")
    zebra_fill = PatternFill("solid", fgColor="F8FAFC")

    ws0.merge_cells("A1:E1")
    ws0["A1"] = "Pan-HERV & Human Retroelement Population Genetic Variation Reference (v1.0, GRCh38)"
    ws0["A1"].font = title_font
    ws0["A1"].fill = navy_fill
    ws0["A1"].alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws0.row_dimensions[1].height = 30

    meta_rows = [
        ("Release Version", "v1.0 (Souped-up pan-retroelement expansion of HERV-K(HML-2) Pangenome Reference v0.5.0)"),
        ("Reference Assembly", "GRCh38 (all coordinates 0-based/1-based documented in SCHEMA_DATA_DICTIONARY.md; VCF 1-based, BED 0-based)"),
        ("Cohort Composition", f"{summary['n_donors']} donors / {summary['n_haplotypes']} phased haplotypes (HPRC R2 + R3 Verkko v2.3.2): " + ", ".join(f"{k}={summary['superpop_counts'].get(k, 0)}" for k in SUPERPOPS)),
        ("Total Assayed Loci", f"{summary['n_master_loci']:,} loci (HERVs, LTR-retrotransposons/Metaviridae, LINE-1, polymorphic solo-LTRs, R3 net-new SVs)"),
        ("Pfam-Verified Coding ORFs", f"{summary['n_clean_pfam_orf_features']:,} ATG-initiated Pfam-verified locus-feature rows ({summary['n_ref_disrupted_rescued_orfs']:,} GRCh38-disrupted/absent ORFs rescued in donor haplotypes)"),
        ("Replication-Competent LINE-1", f"{summary['n_line1_pfam_loci']:,} LINE-1 coding loci ({summary['n_line1_full_dual_intact_rc']:,} full-length dual-intact ORF1p>=300aa + ORF2p>=1100aa)"),
        ("Polymorphic Functional Panel", f"{summary['n_polymorphic_traits']:,} polymorphic traits (Median global F_ST = {summary['median_global_Fst']}, 95th pct = {summary['p95_global_Fst']}, max = {summary['max_global_Fst']})"),
        ("Purified Solo-LTR Atlas", f"{summary['n_sololtr_audited']} polymorphic candidates purified into {summary['n_sololtr_canonical']} sequence-verified canonical solo-LTRs (with 5mC polarity + GTEx v10 + ENCODE)"),
        ("Companion Genomic Tracks", "genomic_tracks/pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz (.tbi) & pan_herv_v1.0_all_loci_GRCh38.bed.gz (.tbi)"),
        ("Full Per-Haplotype Catalog", "tables/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz (8.73M haplotype-level Pfam-verified intact ORF rows; archived on Pax & linked in README)"),
    ]
    row_i = 3
    ws0[f"A{row_i}"] = "Archive Metadata & Upgrade Summary"
    ws0[f"A{row_i}"].font = sec_font
    row_i += 1
    for k, v in meta_rows:
        ws0[f"A{row_i}"] = k
        ws0[f"A{row_i}"].font = bold_font
        ws0[f"B{row_i}"] = v
        ws0[f"B{row_i}"].font = body_font
        ws0.merge_cells(start_row=row_i, start_column=2, end_row=row_i, end_column=5)
        row_i += 1

    row_i += 1
    ws0[f"A{row_i}"] = "Workbook Sheet Directory"
    ws0[f"A{row_i}"].font = sec_font
    row_i += 1
    for c_i, htxt in enumerate(["Sheet Name", "Source TSV", "Rows", "Columns", "Description"], start=1):
        cell = ws0.cell(row=row_i, column=c_i, value=htxt)
        cell.font = hdr_font
        cell.fill = navy_fill
    row_i += 1
    dir_start_row = row_i

    tables_dir = os.path.join(release_dir, "tables")
    for sname, fname, desc in SHEET_SPECS:
        fpath = os.path.join(tables_dir, fname)
        with open(fpath, "r") as f:
            reader = list(csv.reader(f, delimiter="\t"))
        hdr = reader[0] if reader else []
        data = reader[1:] if len(reader) > 1 else []

        # Populate directory entry on sheet 0
        ws0.cell(row=dir_start_row, column=1, value=sname).font = bold_font
        ws0.cell(row=dir_start_row, column=2, value=f"tables/{fname}").font = body_font
        ws0.cell(row=dir_start_row, column=3, value=len(data)).font = body_font
        ws0.cell(row=dir_start_row, column=4, value=len(hdr)).font = body_font
        ws0.cell(row=dir_start_row, column=5, value=desc).font = body_font
        dir_start_row += 1

        # Create data sheet
        ws = wb.create_sheet(title=sname)
        ws.append(hdr)
        for ci in range(1, len(hdr) + 1):
            c = ws.cell(row=1, column=ci)
            c.font = hdr_font
            c.fill = navy_fill
            c.alignment = Alignment(horizontal="center", vertical="center")
        ws.row_dimensions[1].height = 22
        ws.freeze_panes = "A2"

        max_lens = [len(h) for h in hdr]
        for r_idx, row_vals in enumerate(data, start=2):
            parsed = [_parse_cell(v) for v in row_vals]
            ws.append(parsed)
            if len(data) <= 500 and r_idx % 2 == 1:
                for ci in range(1, len(hdr) + 1):
                    ws.cell(row=r_idx, column=ci).fill = zebra_fill
            if r_idx <= 200:
                for ci, raw_v in enumerate(row_vals[: len(max_lens)]):
                    if len(raw_v) > max_lens[ci]:
                        max_lens[ci] = len(raw_v)

        if hdr:
            ws.auto_filter.ref = f"A1:{get_column_letter(len(hdr))}{max(1, len(data) + 1)}"
            for ci, ml in enumerate(max_lens, start=1):
                ws.column_dimensions[get_column_letter(ci)].width = min(46, max(11, ml + 3))

    for col_i, w_val in [(1, 28), (2, 44), (3, 12), (4, 12), (5, 76)]:
        ws0.column_dimensions[get_column_letter(col_i)].width = w_val

    xlsx_path = os.path.join(release_dir, "PanHERV_Pangenome_Reference_v1.0.xlsx")
    wb.save(xlsx_path)
    print(f"[pkg] Wrote {xlsx_path}", file=sys.stderr)
    return xlsx_path


def make_reference_overview_figures(release_dir: str, summary: dict, art_dir: Optional[str] = None) -> Tuple[str, str]:
    """Generate figR1 (catalog, F_ST, taggability) and figR2 (superpop burdens + L1HS diversity)."""
    set_pub_style()
    tdir = os.path.join(release_dir, "tables")
    fdir = os.path.join(release_dir, "figures")
    os.makedirs(fdir, exist_ok=True)

    with open(os.path.join(tdir, "01_cohort_377_donors.tsv")) as f:
        cohort = list(csv.DictReader(f, delimiter="\t"))
    with open(os.path.join(tdir, "03_polymorphic_traits_popgen_754hap.tsv")) as f:
        popgen = list(csv.DictReader(f, delimiter="\t"))
    with open(os.path.join(tdir, "04_orf_intactness_by_locus_GRCh38.tsv")) as f:
        orfs = list(csv.DictReader(f, delimiter="\t"))
    with open(os.path.join(tdir, "06_line1_replication_competent_catalog.tsv")) as f:
        l1_cat = list(csv.DictReader(f, delimiter="\t"))

    # ==========================================================================
    # FIGURE R1: Whole-Pangenome Reference Landscape (Composition, F_ST, 1KGP Taggability)
    # ==========================================================================
    fig = plt.figure(figsize=(15.6, 5.8))
    gs = GridSpec(1, 3, width_ratios=[1.02, 1.22, 1.05], wspace=0.44, left=0.125, right=0.97, top=0.84, bottom=0.17)

    # Panel A: Pfam-verified ORF features by retroelement family
    axA = fig.add_subplot(gs[0, 0])
    fam_counts = Counter()
    for r in orfs:
        ec, fam, sub = r["element_class"], r["family"], r["subfamily"]
        if ec == "NonLTR_Retrotransposon_LINE1":
            fam_counts["LINE-1 (ORF1/ORF2)"] += 1
        elif fam == "HERV-K" and sub in ("HML-2", "LTR5_Hs"):
            fam_counts["HERV-K (HML-2)"] += 1
        elif fam == "HERV-K":
            fam_counts["HERV-K (Other HML)"] += 1
        elif fam == "HERV-H":
            fam_counts["HERV-H"] += 1
        elif fam == "HERV-L":
            fam_counts["HERV-L"] += 1
        elif fam == "HERV-E":
            fam_counts["HERV-E"] += 1
        elif fam == "HERV-W":
            fam_counts["HERV-W"] += 1
        elif "HERV9" in fam:
            fam_counts["HERV-9 / 9NC"] += 1
        elif ec == "LTR_Retrotransposon_Metaviridae":
            fam_counts["Metaviridae (PNMA/RTL)"] += 1
        else:
            fam_counts["Other HERVs / ERVs"] += 1

    fam_order = [k for k, _ in fam_counts.most_common()][::-1]
    ya = np.arange(len(fam_order))
    cols_a = [C_TEAL if "LINE-1" in k else (C_CRIMSON if "HML-2" in k else (C_PURPLE if "Metaviridae" in k else C_BLUE)) for k in fam_order]
    vals_a = [fam_counts[k] for k in fam_order]
    axA.barh(ya, vals_a, color=cols_a, height=0.66, alpha=0.9)
    axA.set_xscale("log")
    for i, v in enumerate(vals_a):
        axA.text(v * 1.12, i, f"{v:,}", va="center", ha="left", fontsize=7.5, fontweight="bold", color="#1E293B")
    axA.set_yticks(ya)
    axA.set_yticklabels(fam_order, fontsize=7.8)
    axA.set_xlim(8, max(vals_a) * 3.8)
    axA.set_xlabel("Pfam-Verified ATG-ORF Features (log scale)")
    axA.set_title("A. Coding Retroelement Catalog (16,013 ORFs)", loc="left")
    axA.grid(axis="x", color=C_GRID, lw=0.7)

    # Panel B: Global Hudson F_ST across Trait Categories
    axB = fig.add_subplot(gs[0, 1])
    cat_labels = {
        "HERV_PROVIRUS_STRUCTURAL": "HERV\nProvirus SV",
        "POLYMORPHIC_SOLO_LTR": "Polymorphic\nSolo-LTR",
        "HERV_ORF_RESTORED": "HERV\nRestored ORF",
        "HERV_ORF_POLYMORPHIC_LOSS": "HERV\nORF Loss",
        "LINE1_INTACT_POLY": "LINE-1\nIntact Poly",
        "LINE1_ORF_RESTORED": "LINE-1\nRestored ORF",
    }
    cat_order = [
        "HERV_PROVIRUS_STRUCTURAL", "POLYMORPHIC_SOLO_LTR", "HERV_ORF_RESTORED",
        "HERV_ORF_POLYMORPHIC_LOSS", "LINE1_INTACT_POLY", "LINE1_ORF_RESTORED",
    ]
    cat_cols = [C_CRIMSON, C_AMBER, C_BLUE, "#0284C7", C_TEAL, "#10B981"]
    rng = np.random.default_rng(42)
    for idx_c, cat in enumerate(cat_order):
        fsts = np.array([float(r["global_Fst"]) for r in popgen if r["trait_category"] == cat and r["global_Fst"] != "NA"])
        if len(fsts) == 0:
            continue
        col = cat_cols[idx_c]
        q25, med, q75 = np.percentile(fsts, [25, 50, 75])
        axB.vlines(idx_c, q25, q75, color=col, lw=6.0, alpha=0.35, zorder=2)
        axB.hlines(med, idx_c - 0.25, idx_c + 0.25, color=col, lw=2.4, zorder=4)
        # Subsample up to 120 points for crisp jitter visibility, always including top 10
        top_idx = np.argsort(fsts)[-10:]
        other_idx = np.setdiff1d(np.arange(len(fsts)), top_idx)
        if len(other_idx) > 90:
            other_idx = rng.choice(other_idx, size=90, replace=False)
        show_v = fsts[np.concatenate([other_idx, top_idx])]
        jit = rng.uniform(-0.18, 0.18, size=len(show_v))
        axB.scatter(idx_c + jit, show_v, color=col, s=11, alpha=0.45, edgecolor="none", zorder=3)

    axB.axhline(0.15, color="#64748B", lw=0.9, ls="--")
    axB.text(5.45, 0.165, "High F_ST (0.15)", ha="right", va="bottom", fontsize=7.2, color="#475569", style="italic")
    axB.annotate("HERV-H chrX\n(F_ST=0.84)", xy=(2.0, 0.84), xytext=(0.45, 0.78),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9), fontsize=7.1, fontweight="bold", color=C_BLUE)
    axB.annotate("L1PA2 chrX\n(F_ST=0.65)", xy=(5.0, 0.646), xytext=(3.35, 0.66),
                 arrowprops=dict(arrowstyle="->", color="#10B981", lw=0.9), fontsize=7.1, fontweight="bold", color="#047857")
    axB.set_xticks(range(len(cat_order)))
    axB.set_xticklabels([cat_labels[c] for c in cat_order], fontsize=7.1)
    axB.set_ylim(-0.02, 0.90)
    axB.set_ylabel("Global Hudson F_ST (5 Superpopulations)")
    axB.set_title("B. Population Differentiation Across 2,489 Traits", loc="left")
    axB.grid(axis="y", color=C_GRID, lw=0.7)

    # Panel C: 1KGP 30x Short-Read Tag-SNP Imputability by Category
    axC = fig.add_subplot(gs[0, 2])
    tier_defs = [
        ("GOLD (r²≥0.8)", lambda t: "GOLD" in t or t == "GOLD_08", C_TEAL),
        ("SILVER (0.5–0.8)", lambda t: "SILVER" in t or "MOD" in t, C_AMBER),
        ("WEAK / Long-Read Only", lambda t: not ("GOLD" in t or t == "GOLD_08" or "SILVER" in t or "MOD" in t), C_CRIMSON),
    ]
    yc = np.arange(len(cat_order))
    cat_order_rev = cat_order[::-1]
    lefts = np.zeros(len(cat_order_rev))
    for t_lbl, t_fn, t_col in tier_defs:
        pcts = []
        for cat in cat_order_rev:
            sub = [r for r in popgen if r["trait_category"] == cat]
            n_t = max(1, len(sub))
            # Classify directly from numeric tag_r2_anc_resid for exact transparency!
            cnt = 0
            for r in sub:
                r2s = r["tag_r2_anc_resid"]
                r2v = float(r2s) if r2s not in ("NA", "", None) else 0.0
                if "GOLD" in t_lbl and r2v >= 0.80:
                    cnt += 1
                elif "SILVER" in t_lbl and 0.50 <= r2v < 0.80:
                    cnt += 1
                elif "WEAK" in t_lbl and r2v < 0.50:
                    cnt += 1
            pcts.append(100.0 * cnt / n_t)
        pcts_arr = np.array(pcts)
        axC.barh(yc, pcts_arr, left=lefts, color=t_col, height=0.62, alpha=0.88, label=t_lbl)
        for i, (p, lf) in enumerate(zip(pcts_arr, lefts)):
            if p >= 13:
                axC.text(lf + 0.5 * p, i, f"{p:.0f}%", va="center", ha="center", color="white", fontsize=7.3, fontweight="bold")
        lefts += pcts_arr

    axC.set_yticks(yc)
    axC.set_yticklabels([cat_labels[c].replace("\n", " ") for c in cat_order_rev], fontsize=7.7)
    axC.set_xlim(0, 100)
    axC.set_xlabel("% of Polymorphic Traits by 1KGP 30× Tag LD")
    axC.set_title("C. Short-Read Tagging Gap (1KGP 30×)", loc="left")
    axC.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=3, frameon=False, fontsize=7.2)

    fig.suptitle(f"Pan-HERV & Retroelement Reference v1.0: {summary['n_donors']} Donors (754 Haplotypes), {summary['n_master_loci']:,} Loci, {summary['n_polymorphic_traits']:,} Polymorphic Traits", fontsize=12.0, fontweight="bold", y=0.96)
    r1_path = os.path.join(fdir, "figR1_panherv_reference_landscape.png")
    fig.savefig(r1_path, dpi=300)
    plt.close(fig)

    # ==========================================================================
    # FIGURE R2: Per-Donor Superpopulation Burdens + Active L1HS/L1PA2 Landscape
    # ==========================================================================
    fig2 = plt.figure(figsize=(15.0, 6.6))
    gs2 = GridSpec(2, 3, width_ratios=[1.0, 1.0, 1.38], hspace=0.46, wspace=0.36, left=0.07, right=0.93, top=0.88, bottom=0.11)

    burden_specs = [
        (0, 0, "diploid_pfam_herv_orfs", "A1. Diploid Pfam-Intact HERV ORFs", "Intact HERV ORFs / Donor"),
        (0, 1, "diploid_pfam_line1_orfs", "A2. Diploid Pfam-Intact LINE-1 ORFs", "Intact LINE-1 ORFs / Donor"),
        (1, 0, "poly_herv_provirus_burden", "A3. Polymorphic HERV Proviruses", "Poly HERV Proviruses / Donor"),
        (1, 1, "poly_l1_both_intact_burden", "A4. Poly Dual-Intact LINE-1 (ORF1+2)", "Poly Dual-Intact L1 / Donor"),
    ]
    rng2 = np.random.default_rng(9)
    for r_i, c_i, col_k, tit, ylab in burden_specs:
        ax = fig2.add_subplot(gs2[r_i, c_i])
        sp_vals = []
        for idx_s, sp in enumerate(SUPERPOPS):
            vs = np.array([float(r[col_k]) for r in cohort if r["superpopulation"] == sp and r[col_k] not in ("NA", "")])
            sp_vals.append(vs)
            col = SP_COLORS[sp]
            q25, med, q75 = np.percentile(vs, [25, 50, 75])
            ax.vlines(idx_s, q25, q75, color=col, lw=5.5, alpha=0.30, zorder=2)
            ax.hlines(med, idx_s - 0.28, idx_s + 0.28, color=col, lw=2.3, zorder=4)
            jit = rng2.uniform(-0.18, 0.18, size=len(vs))
            ax.scatter(idx_s + jit, vs, color=col, s=11, alpha=0.55, edgecolor="none", zorder=3)
        kw_p = float(stats.kruskal(*[v for v in sp_vals if len(v) > 0])[1])
        ax.set_xticks(range(len(SUPERPOPS)))
        ax.set_xticklabels(SUPERPOPS, fontsize=8.0)
        ax.set_ylabel(ylab, fontsize=8.1)
        ax.set_title(tit, loc="left", fontsize=9.2)
        ax.text(0.97, 0.95, f"KW P={kw_p:.1e}", transform=ax.transAxes, ha="right", va="top", fontsize=7.3, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1"))
        if col_k == "diploid_pfam_line1_orfs":
            ax.text(0.03, 0.04, "Two bands: XX vs XY (chrX L1)", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.8, color="#475569", style="italic")
        ax.grid(axis="y", color=C_GRID, lw=0.6)

    # Panel B (Right full height): Active Full-Length Dual-Intact LINE-1 (L1HS/L1PA2) AF_AFR vs AF_EUR
    axR = fig2.add_subplot(gs2[:, 2])
    rc_pts = []
    for r in l1_cat:
        if r["rc_tier"] == "FULL_DUAL_INTACT_RC" and r["AF_AFR"] != "NA" and r["AF_EUR"] != "NA":
            rc_pts.append((
                float(r["AF_AFR"]),
                float(r["AF_EUR"]),
                float(r["global_Fst"]) if r["global_Fst"] != "NA" else 0.0,
                r["subfamily"],
                r["locus_id"],
                r["gencode_v41_gene"],
            ))
    axR.plot([0, 1], [0, 1], color="#94A3B8", lw=1.0, ls="--", zorder=1)
    if rc_pts:
        xs = np.array([p[0] for p in rc_pts])
        ys = np.array([p[1] for p in rc_pts])
        cs = np.array([p[2] for p in rc_pts])
        is_hs = np.array([p[3] == "L1HS" for p in rc_pts])
        sc = axR.scatter(xs[~is_hs], ys[~is_hs], c=cs[~is_hs], cmap="viridis", vmin=0, vmax=0.45, marker="s", s=34, alpha=0.78, edgecolor="white", lw=0.4, label=f"L1PA2/other RC (n={int((~is_hs).sum())})", zorder=3)
        sc2 = axR.scatter(xs[is_hs], ys[is_hs], c=cs[is_hs], cmap="viridis", vmin=0, vmax=0.45, marker="o", s=46, alpha=0.92, edgecolor="#0F172A", lw=0.5, label=f"L1HS RC (n={int(is_hs.sum())})", zorder=4)
        cb = fig2.colorbar(sc2, ax=axR, fraction=0.046, pad=0.03)
        cb.set_label("Global Hudson F_ST", fontsize=8.2)
        # Annotate top 3 most differentiated L1HS RC loci cleanly with zero overlap!
        top_rc = sorted([p for p in rc_pts if p[3] == "L1HS"], key=lambda p: -p[2])[:3]
        preset_offsets = [(0.11, 0.86), (0.56, 0.25), (0.64, 0.14)]
        for idx_t, (xa, xe, fst, sub, lid, g41) in enumerate(top_rc):
            if g41 and g41 != "NA":
                short = f"{g41.split(';')[0]} ({lid.split('_')[2]})"
            else:
                ch_tok = next((tok for tok in lid.split("_") if tok.startswith("chr")), "L1HS")
                short = f"Non-ref L1HS ({ch_tok})"
            tx, ty = preset_offsets[idx_t]
            axR.annotate(f"{short}\nF_ST={fst:.2f}", xy=(xa, xe), xytext=(tx, ty),
                         arrowprops=dict(arrowstyle="->", color="#1E293B", lw=0.95), fontsize=7.1, fontweight="bold",
                         bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", alpha=0.92))

    axR.set_xlim(-0.04, 1.04)
    axR.set_ylim(-0.04, 1.04)
    axR.set_xlabel("African Superpopulation Frequency (AF_AFR)")
    axR.set_ylabel("European Superpopulation Frequency (AF_EUR)")
    axR.set_title(f"B. Polymorphic Dual-Intact RC LINE-1 (n={len(rc_pts)} Loci)", loc="left")
    axR.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=C_GRID, fontsize=7.6)
    axR.grid(color=C_GRID, lw=0.6)

    fig2.suptitle("Superpopulation Retroelement Coding Burdens & Active LINE-1 Population Genetics (377 HPRC Donors)", fontsize=12.0, fontweight="bold", y=0.96)
    r2_path = os.path.join(fdir, "figR2_superpop_burdens_and_l1_diversity.png")
    fig2.savefig(r2_path, dpi=300)
    plt.close(fig2)

    if art_dir:
        shutil.copy2(r1_path, os.path.join(art_dir, os.path.basename(r1_path)))
        shutil.copy2(r2_path, os.path.join(art_dir, os.path.basename(r2_path)))
    print(f"[pkg] Saved {r1_path} and {r2_path}", file=sys.stderr)
    return r1_path, r2_path


def write_docs_and_checksums(release_dir: str, summary: dict, mech_fig_dir: Optional[str] = None) -> None:
    """Copy mechanistic figures, write README/SCHEMA/CITATION/LICENSE, and compute MD5SUMS/SHA256SUMS."""
    fdir = os.path.join(release_dir, "figures")
    os.makedirs(fdir, exist_ok=True)
    if mech_fig_dir:
        for fn in [
            "fig1_epigenetic_polarity_127sololtr.png",
            "fig2_hml2_scan_00010_cardiometabolic.png",
            "fig3_multiomic_leads_pnma8b_platelet_ltr2_19q13.png",
            "fig4_causation_replication_killertests.png",
        ]:
            src = os.path.join(mech_fig_dir, fn)
            if os.path.exists(src):
                shutil.copy2(src, os.path.join(fdir, fn))

    sp_str = ", ".join(f"{k}: {summary['superpop_counts'].get(k, 0)}" for k in SUPERPOPS)
    readme = f"""# Pan-HERV & Human Retroelement Population Genetic Variation Reference (v1.0)

A genome-wide, haplotype-resolved population genetic and multi-omic functional reference covering **all human endogenous retroviruses (HERVs), domesticated LTR retrotransposons (`Metaviridae`: `PNMA`/`RTL`/`ARC`/`PEG10`), `LINE-1` (`ORF1`/`ORF2`), and polymorphic solo-LTRs** across **{summary['n_donors']} donors ({summary['n_haplotypes']} phased haplotypes)** from Human Pangenome Reference Consortium (HPRC) Release 2 + Release 3 (`Verkko v2.3.2`).

This archive is a direct pan-retroelement expansion of the *HERV-K(HML-2) Human Pangenome Supporting Data Archive* (`v0.5.0`, 292 donors / 101 HML-2 loci).

## Upgrade Summary (`HML-2 v0.5.0` -> `Pan-HERV v1.0`)

| Dimension | HML-2 Reference (`v0.5.0`) | Pan-HERV Reference (`v1.0`) |
| :--- | :--- | :--- |
| Cohort Size | 292 donors (584 haplotypes, HPRC R2) | **{summary['n_donors']} donors ({summary['n_haplotypes']} haplotypes, HPRC R2 + R3)** |
| Superpopulation Breakdown | 97 AFR, 61 EAS, 52 AMR, 44 SAS, 38 EUR | **{sp_str}** |
| Assayed Loci (GRCh38) | 101 HML-2 loci | **{summary['n_master_loci']:,} loci** (all HERV families, Metaviridae, LINE-1, solo-LTRs, R3 net-new SVs) |
| Pfam-Verified ATG-ORFs | HML-2 `gag`/`pro`/`pol`/`env`/`rec`/`np9` | **{summary['n_clean_pfam_orf_features']:,} locus-features** (8.73M haplotype records; {summary['n_ref_disrupted_rescued_orfs']:,} GRCh38-disrupted ORFs rescued) |
| Active LINE-1 Catalog | Not included | **{summary['n_line1_pfam_loci']:,} coding L1 loci** ({summary['n_line1_full_dual_intact_rc']:,} full-length dual-intact `ORF1p`+`ORF2p` RC elements) |
| Polymorphic PopGen Panel | Per-locus structural counts | **{summary['n_polymorphic_traits']:,} traits** with 5-superpop AFs, Hudson `F_ST`, exact autosomal HWE, and 1KGP 30x tag-SNPs |
| Solo-LTR Purity & 5mC | HML-2 solo-LTR counts | **{summary['n_sololtr_audited']} audited -> {summary['n_sololtr_canonical']} canonical solo-LTRs** with PacBio 5mC polarity, GTEx v10, and ENCODE |
| Genomic Tracks | TSV/Excel only | **Tabix-indexed phased VCF 4.2** (`377` donors) + **color-coded UCSC/IGV BED9** |

## Directory Contents

- `PanHERV_Pangenome_Reference_v1.0.xlsx`: Styled 12-sheet Excel workbook containing all core summary tables (`00_README_and_Schema` through `11_Validated_Leads`).
- `tables/`: Machine-readable TSVs matching all 11 workbook tables, plus compressed raw matrices (`haplotype_genotypes_754.tsv.gz`, `donor_dosage_377.tsv.gz`, `best_marker_snps_per_trait.tsv.gz`). The full 50 MB haplotype-level Pfam ORF matrix (`pan_herv_clean_pfam_orfs_GRCh38.tsv.gz`, 8,730,996 rows) is archived alongside on Tufts Pax (`/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/`).
- `genomic_tracks/`:
  - `pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz` (`.tbi`): Phased VCF 4.2 (`bcftools`-validated) across all 377 donors with superpopulation AFs, `F_ST`, `HWE_P`, `TAG_SNP`, `TAG_R2`, and `GWAS_GOLD` in `INFO`.
  - `pan_herv_v1.0_all_loci_GRCh38.bed.gz` (`.tbi`): Color-coded BED9 track (crimson = polymorphic HML-2, blue = other polymorphic HERVs, teal = polymorphic LINE-1, amber = polymorphic solo-LTR, purple = domesticated Metaviridae, grey = fixed/monomorphic).
- `figures/`: Six 300-DPI publication figures (`figR1`, `figR2`, and mechanistic `fig1`–`fig4`).
- `SCHEMA_DATA_DICTIONARY.md`: Column-by-column definitions and statistical estimators.
- `MD5SUMS` & `SHA256SUMS`: Cryptographic integrity manifest for every file in this release.
"""
    with open(os.path.join(release_dir, "README.md"), "w") as f:
        f.write(readme)

    schema = """# Schema & Statistical Data Dictionary (`Pan-HERV Reference v1.0`)

## Statistical Definitions

- **Allele Frequencies (`AF_ALL`, `AF_AFR`, `AF_AMR`, `AF_EAS`, `AF_EUR`, `AF_SAS`):** Fraction of called haplotypes carrying `allele1` (`1` = intact/restored ORF, insertion present, or solo-LTR present, as specified in `allele1_def`).
- **Global & Pairwise `F_ST` (`global_Fst`, `max_pairwise_Fst`, `max_Fst_pair`):** Bhatia et al. (2013) unbiased Hudson `F_ST` estimator, computed across superpopulations with `>= 10` called haplotypes and floored at `0.0`. `global_Fst` uses the ratio of mean pairwise numerators to mean pairwise denominators across all 10 superpopulation pairs.
- **Hardy-Weinberg Equilibrium (`HWE_P_autosome`):** Exact autosomal two-sided HWE p-value via the Wigginton, Cutler & Abecasis (2005) algorithm (`chr1`–`chr22` with `>= 20` diploid donors). `NA` on sex chromosomes.
- **1KGP Tag-SNP LD (`best_1kgp_tag_vid`, `tag_r_signed`, `tag_r2_anc_resid`, `tag_r2_AFR`, `tag_r2_EUR`):** Best cis-window (`±250 kb`) variant in the 1000 Genomes Project 30x high-coverage phased panel (`n = 368` overlapping HPRC donors). `tag_r2_anc_resid` controls for superpopulation ancestry confounding. `GOLD` denotes `r²_anc_resid >= 0.80`.
- **Pfam-Verified ATG-ORF Calling (`clean_v2`):** Every coding ORF requires an in-frame `ATG` start codon, Pfam-A HMM domain confirmation (`hmmscan`), removal of flanking host-gene bleed-through (`78,240` records filtered), deduplication of collapsed `hg002v1` records, and exact 5'-truncation reclassification (`389` LINE-1 loci).
- **Solo-LTR Purity (`purity_class`):** Exact present-vs-empty haplotype diff alignment separating verified canonical solo-LTRs (`CANONICAL_SOLO_LTR_HIGH`, `CANONICAL_SOLO_LTR_LIKELY`; `127/217`) from LTR-adjacent VNTRs (`40`), large SVs/proviruses (`32`), short indels (`13`), and complex rearrangements (`5`).
- **Coordinates:** All TSV tables and BED9 intervals use GRCh38 (`start` 0-based/BED-like, `end` 1-based); VCF 4.2 uses standard 1-based `POS` with `INFO/END`.
"""
    with open(os.path.join(release_dir, "SCHEMA_DATA_DICTIONARY.md"), "w") as f:
        f.write(schema)

    citation = """cff-version: 1.2.0
message: "If you use this reference catalog or genomic tracks, please cite the Pan-HERV & Human Retroelement Pangenome Reference."
title: "Pan-HERV & Human Retroelement Population Genetic Variation Reference (v1.0)"
version: "1.0.0"
date-released: "2026-12-12"
authors:
  - family-names: "Worstell"
    given-names: "Daniel"
license: "CC-BY-4.0"
keywords:
  - human endogenous retroviruses
  - HERV
  - HML-2
  - LINE-1
  - pangenome
  - HPRC
  - population genetics
  - structural variation
"""
    with open(os.path.join(release_dir, "CITATION.cff"), "w") as f:
        f.write(citation)

    lic = """Original analysis code in pan_herv is released under the MIT License.
Original derived reference tables, genomic tracks (VCF/BED), and figures in PanHERV_Retroelement_Pangenome_Reference_v1.0 are released under Creative Commons Attribution 4.0 International (CC BY 4.0).
Underlying assemblies and functional datasets retain their respective source licenses (HPRC Release 2/3, 1000 Genomes Project 30x, MAGE, GTEx v10, ENCODE, Open Targets Platform v4, HPRC Epigenome, Fiber-seq FIRE).
"""
    with open(os.path.join(release_dir, "DATA_LICENSE.md"), "w") as f:
        f.write(lic)

    # Compute MD5SUMS & SHA256SUMS over all release files (excluding the sum files themselves)
    rel_files = []
    for root, _, files in os.walk(release_dir):
        for fn in sorted(files):
            if fn in ("MD5SUMS", "SHA256SUMS") or fn.startswith("."):
                continue
            full = os.path.join(root, fn)
            rel_files.append((os.path.relpath(full, release_dir), full))
    rel_files.sort()

    md5_lines, sha_lines = [], []
    for rel, full in rel_files:
        h_md5 = hashlib.md5()
        h_sha = hashlib.sha256()
        with open(full, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h_md5.update(chunk)
                h_sha.update(chunk)
        md5_lines.append(f"{h_md5.hexdigest()}  {rel}\n")
        sha_lines.append(f"{h_sha.hexdigest()}  {rel}\n")

    with open(os.path.join(release_dir, "MD5SUMS"), "w") as f:
        f.writelines(md5_lines)
    with open(os.path.join(release_dir, "SHA256SUMS"), "w") as f:
        f.writelines(sha_lines)
    print(f"[pkg] Wrote docs and checksums for {len(rel_files)} files.", file=sys.stderr)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Package Excel workbook, overview figures, docs, and checksums for Pan-HERV Reference v1.0.")
    ap.add_argument("--release-dir", required=True)
    ap.add_argument("--mech-fig-dir", default="")
    ap.add_argument("--artifact-dir", default="")
    args = ap.parse_args(argv)

    summary = json.load(open(os.path.join(args.release_dir, "reference_build_summary.json")))
    build_excel_workbook(args.release_dir, summary)
    make_reference_overview_figures(args.release_dir, summary, art_dir=args.artifact_dir or None)
    write_docs_and_checksums(args.release_dir, summary, mech_fig_dir=args.mech_fig_dir or None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
