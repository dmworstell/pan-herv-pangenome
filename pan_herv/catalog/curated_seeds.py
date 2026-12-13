"""Curated HERV family/subfamily and coding-locus metadata registry.

IMPORTANT: This module stores ONLY verified taxonomic, RepeatMasker, domain,
and biological metadata. It NEVER stores hardcoded or guessed genomic base-pair
coordinates. Exact 0-based half-open reference coordinates MUST be populated
programmatically from authoritative GENCODE/RefSeq GTF, UCSC RepeatMasker,
RetroTector, gEVE, or verified local locus tables (e.g. ``hml2_loci.tsv``).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Set, Tuple

from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_LTR,
)

RETROVIRAL_CLASS_I = "Class_I"
RETROVIRAL_CLASS_II = "Class_II"
RETROVIRAL_CLASS_III = "Class_III"
RETROVIRAL_CLASS_TY3_GYPSY = "Ty3_Gypsy_Metaviridae"
RETROVIRAL_CLASS_NONLTR_LINE1 = "NonLTR_LINE1"


@dataclass(frozen=True)
class FamilySpec:
    """RepeatMasker and taxonomic specification for a HERV family/subfamily."""

    key: str
    family: str
    subfamily: str
    element_class: str
    retroviral_class: str
    ltr_names: Tuple[str, ...]
    int_names: Tuple[str, ...]
    expected_domains: Tuple[str, ...]
    notes: str = ""


@dataclass(frozen=True)
class CuratedGeneSpec:
    """Coordinate-free metadata for a curated coding HERV or domesticated Metaviridae gene."""

    gene_symbol: str
    aliases: Tuple[str, ...]
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str
    ref_state: str
    expected_domains: Tuple[str, ...]
    ltr_rmsk_names: Tuple[str, ...] = ()
    int_rmsk_names: Tuple[str, ...] = ()
    known_segdup_risk: bool = False
    notes: str = ""


# --- Major HERV families & subfamilies (RepeatMasker LTR + internal names) ---
HERV_FAMILY_REGISTRY: Dict[str, FamilySpec] = {
    # Class II (Betaretrovirus-like): HERV-K (HML-1 through HML-10)
    "HML-1": FamilySpec(
        key="HML-1",
        family="HERV-K",
        subfamily="HML-1",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("LTR14A", "LTR14B"),
        int_names=("HERVK14-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Betaretrovirus-like HERV-K(HML-1) lineage; mostly degraded coding frames.",
    ),
    "HML-2": FamilySpec(
        key="HML-2",
        family="HERV-K",
        subfamily="HML-2",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("LTR5_Hs", "LTR5A", "LTR5B", "LTR5"),
        int_names=("HERVK-int",),
        expected_domains=("gag", "pro", "pol", "env", "rec", "np9"),
        notes=(
            "Youngest human-specific HERV lineage; Type I (292-bp env deletion -> Np9) "
            "and Type II (full env -> Rec); multiple insertionally and ORF-polymorphic loci."
        ),
    ),
    "HML-3": FamilySpec(
        key="HML-3",
        family="HERV-K",
        subfamily="HML-3",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("MER9", "MER9a1", "MER9a2", "MER9a3", "MER9B", "LTR3", "LTR3A", "LTR3B"),
        int_names=("HERVK9-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="HERV-K(HML-3) lineage; abundant in catarrhines with rare partial gag/pol/env ORFs.",
    ),
    "HML-4": FamilySpec(
        key="HML-4",
        family="HERV-K",
        subfamily="HML-4",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("LTR13", "LTR13A"),
        int_names=("HERVK13-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="HERV-K(HML-4) lineage (HERV-K-T47D-related).",
    ),
    "HML-5": FamilySpec(
        key="HML-5",
        family="HERV-K",
        subfamily="HML-5",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=(
            "LTR22", "LTR22A", "LTR22B", "LTR22B1", "LTR22B2",
            "LTR22C", "LTR22C0", "LTR22C2", "LTR22E",
        ),
        int_names=("HERVK22-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Oldest HERV-K(HML-5) clade; retains scattered partial pol/gag ORFs.",
    ),
    "HML-6": FamilySpec(
        key="HML-6",
        family="HERV-K",
        subfamily="HML-6",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("LTR3", "LTR3A", "LTR3B"),
        int_names=("HERVK3-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="HERV-K(HML-6) lineage; includes transcribed/coding candidates such as ERVK3-1.",
    ),
    "HML-7": FamilySpec(
        key="HML-7",
        family="HERV-K",
        subfamily="HML-7",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("MER11D",),
        int_names=("HERVK11D-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Small HERV-K(HML-7) lineage closely related to HML-8.",
    ),
    "HML-8": FamilySpec(
        key="HML-8",
        family="HERV-K",
        subfamily="HML-8",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("MER11A", "MER11B", "MER11C"),
        int_names=("HERVK11-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="HERV-K(HML-8) lineage; MER11 LTRs have notable regulatory activity.",
    ),
    "HML-9": FamilySpec(
        key="HML-9",
        family="HERV-K",
        subfamily="HML-9",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("LTR14C",),
        int_names=("HERVK14C-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="HERV-K(HML-9) lineage; small provirus count.",
    ),
    "HML-10": FamilySpec(
        key="HML-10",
        family="HERV-K",
        subfamily="HML-10",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        ltr_names=("LTR14",),
        int_names=("HERVKC4-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="HERV-K(HML-10) / HERV-K(C4) lineage; includes polymorphic MHC C4 copy-number locus.",
    ),
    # Class I (Gammaretrovirus / Epsilonretrovirus-like)
    "HERV-W": FamilySpec(
        key="HERV-W",
        family="HERV-W",
        subfamily="HERVW",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR17",),
        int_names=("HERV17-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I family encoding Syncytin-1 (ERVW-1) plus many LINE-1-mobilized processed pseudogenes.",
    ),
    "HERV-H": FamilySpec(
        key="HERV-H",
        family="HERV-H",
        subfamily="HERVH",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR7", "LTR7A", "LTR7B", "LTR7C", "LTR7Y", "LTR7up1", "LTR7up2"),
        int_names=("HERVH-int", "HERVH48-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Abundant Class I lineage highly active in pluripotent stem cells; retains several long env/pol ORFs.",
    ),
    "HERV-E": FamilySpec(
        key="HERV-E",
        family="HERV-E",
        subfamily="HERVE",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR2", "LTR2B", "LTR2C"),
        int_names=("HERVE-int", "HERVE_a-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I lineage including tumor-associated CT-RCC HERV-E and multiple partial/intact ORFs.",
    ),
    "HERV-FRD": FamilySpec(
        key="HERV-FRD",
        family="HERV-FRD",
        subfamily="HERVFRD",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("MER50", "MER50B", "MER50C"),
        int_names=("MER50I", "HERVFRD-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I family encoding Syncytin-2 (ERVFRD-1), a conserved immunosuppressive placental fusogen.",
    ),
    "HERV-R": FamilySpec(
        key="HERV-R",
        family="HERV-R",
        subfamily="HERVR",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR15",),
        int_names=("ERV3-16A3_I", "HERV3-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I lineage including ERV3-1 (placental/ubiquitous full-length env with known population stop polymorphism).",
    ),
    "HERV-Fb1": FamilySpec(
        key="HERV-Fb1",
        family="HERV-Fb1",
        subfamily="HERVFb1",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR48", "LTR48B"),
        int_names=("HERVH48-int", "HERVFH21-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I family encoding Suppressyn (ERVH48-1), a truncated env acting as an ASCT2 receptor antagonist.",
    ),
    "HERV-Fc1": FamilySpec(
        key="HERV-Fc1",
        family="HERV-Fc1",
        subfamily="HERVFc1",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("MER4", "MER4A", "MER4B", "HERVFC1_LTR", "HERVFC2_LTR"),
        int_names=("HERVFC1", "HERVFC2", "HERVFC1-int", "HERVFC2-int", "MER4-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I lineage encoding full-length env at ERVFC1-1 (Xq21.33) and gag-bearing proviruses.",
    ),
    "HERV-T": FamilySpec(
        key="HERV-T",
        family="HERV-T",
        subfamily="HERVT",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR6A", "LTR6B"),
        int_names=("HERVS71-int",),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I HERV-T/HERV-S71 lineage; includes domesticated ancestral env (ERVT / hsaHTenv).",
    ),
    "HERV-V": FamilySpec(
        key="HERV-V",
        family="HERV-V",
        subfamily="HERVV",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("MER66", "MER66A", "MER66B", "MER66C", "MER66D"),
        int_names=("HERVV-int", "MER66-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I lineage encoding tandem placental env paralogs ERVV-1 and ERVV-2 in a 19q13.41 duplication.",
    ),
    "HERV-P(b)": FamilySpec(
        key="HERV-P(b)",
        family="HERV-P(b)",
        subfamily="HERVPb",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR10", "LTR10B", "LTR10B1", "LTR10B2", "LTR10C", "LTR10D", "LTR10E", "LTR10G"),
        int_names=("HERVP71A-int", "HERVPB-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I HERV-P(b) lineage encoding ERVPABLB (envPb1).",
    ),
    "HERV-I": FamilySpec(
        key="HERV-I",
        family="HERV-I",
        subfamily="HERVI",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("LTR10A", "LTR10F"),
        int_names=("HERVI-int", "HERVIP10F-int", "HERVIP10FH-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I HERV-I / HERV-IP10F lineage.",
    ),
    "HERV-MER34": FamilySpec(
        key="HERV-MER34",
        family="HERV-MER34",
        subfamily="MER34",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        ltr_names=("MER34", "MER34A", "MER34B", "MER34C", "MER34D"),
        int_names=("MER34-int", "HERVMER34-int"),
        expected_domains=("gag", "pro", "pol", "env"),
        notes="Class I MER34 family encoding ERVMER34-1 (HEMO), a shed placental/stem-cell env protein.",
    ),
    # Class III (Spumaretrovirus-like)
    "HERV-L": FamilySpec(
        key="HERV-L",
        family="HERV-L",
        subfamily="HERVL",
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_III,
        ltr_names=(
            "MLT2A1", "MLT2A2", "MLT2B1", "MLT2B2", "MLT2B3",
            "MLT2B4", "MLT2B5", "MLT2C1", "MLT2C2", "MLT2D", "MLT2E", "MLT2F",
        ),
        int_names=(
            "HERVL-int", "HERVL18-int", "HERVL32-int",
            "HERVL40-int", "HERVL66-int", "HERVL74-int",
        ),
        expected_domains=("gag", "pro", "pol"),
        notes="Class III spumaretrovirus-like HERV-L lineage; canonically lacks env.",
    ),
}


# --- Curated coding HERVs and domesticated Metaviridae genes (NO coordinates!) ---
CURATED_CODING_GENES: Dict[str, CuratedGeneSpec] = {
    # Named coding HERV loci (Retroviridae)
    "ERVW-1": CuratedGeneSpec(
        gene_symbol="ERVW-1",
        aliases=("ERVWE1", "SYNCYTIN1", "SYNCYTIN-1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-W",
        subfamily="HERVW",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("LTR17",),
        int_rmsk_names=("HERV17-int",),
        notes="Syncytin-1 placental trophoblast fusogen (7q21.2); high purifying selection.",
    ),
    "ERVFRD-1": CuratedGeneSpec(
        gene_symbol="ERVFRD-1",
        aliases=("ERVFRDE1", "SYNCYTIN2", "SYNCYTIN-2"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-FRD",
        subfamily="HERVFRD",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("MER50",),
        int_rmsk_names=("MER50I", "HERVFRD-int"),
        notes="Syncytin-2 placental fusogen with immunosuppressive domain (6p24.2).",
    ),
    "ERV3-1": CuratedGeneSpec(
        gene_symbol="ERV3-1",
        aliases=("ERV3", "ERVR", "HERV-R"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-R",
        subfamily="HERVR",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("LTR15",),
        int_rmsk_names=("ERV3-16A3_I", "HERV3-int"),
        notes="HERV-R env with documented ~1% homozygous premature stop polymorphism in humans.",
    ),
    "ERVH48-1": CuratedGeneSpec(
        gene_symbol="ERVH48-1",
        aliases=("SUPYN", "SUPPRESSYN", "HERV-Fb1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-Fb1",
        subfamily="HERVFb1",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("LTR48", "LTR48B"),
        int_rmsk_names=("HERVH48-int",),
        notes="Suppressyn; truncated HERV-Fb1 env restricting ASCT2-mediated fusion and retroviral entry.",
    ),
    "ERVFC1-1": CuratedGeneSpec(
        gene_symbol="ERVFC1-1",
        aliases=("ENVFC1", "HERV-Fc1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-Fc1",
        subfamily="HERVFc1",
        ref_state="provirus",
        expected_domains=("gag", "env"),
        ltr_rmsk_names=("MER4",),
        int_rmsk_names=("HERVFC1", "HERVFC1-int"),
        notes="Full-length HERV-Fc1 env locus on Xq21.33.",
    ),
    "ERVV-1": CuratedGeneSpec(
        gene_symbol="ERVV-1",
        aliases=("ENVV1", "HERV-V1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-V",
        subfamily="HERVV",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("MER66",),
        int_rmsk_names=("HERVV-int",),
        known_segdup_risk=True,
        notes="Placental HERV-V1 env in 19q13.41 tandem segmental duplication with ERVV-2.",
    ),
    "ERVV-2": CuratedGeneSpec(
        gene_symbol="ERVV-2",
        aliases=("ENVV2", "HERV-V2"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-V",
        subfamily="HERVV",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("MER66",),
        int_rmsk_names=("HERVV-int",),
        known_segdup_risk=True,
        notes="Placental HERV-V2 env paralog in 19q13.41 tandem segmental duplication with ERVV-1.",
    ),
    "ERVPABLB": CuratedGeneSpec(
        gene_symbol="ERVPABLB",
        aliases=("ERVPB1", "ENVPB1", "ERVP(b)-1", "ENVP(b)1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-P(b)",
        subfamily="HERVPb",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("LTR10",),
        int_rmsk_names=("HERVP71A-int",),
        notes="HERV-P(b) envPb1 fusogenic envelope locus (14q32.12).",
    ),
    "ERVT": CuratedGeneSpec(
        gene_symbol="ERVT",
        aliases=("ERVS71-1", "ENVT", "HSAHTENV"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-T",
        subfamily="HERVT",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("LTR6A", "LTR6B"),
        int_rmsk_names=("HERVS71-int",),
        notes="Domesticated ancestral HERV-T env (19q13.2) implicated in receptor-mediated restriction.",
    ),
    "ERVMER34-1": CuratedGeneSpec(
        gene_symbol="ERVMER34-1",
        aliases=("HEMO", "MER34-1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_I,
        family="HERV-MER34",
        subfamily="MER34",
        ref_state="provirus",
        expected_domains=("env",),
        ltr_rmsk_names=("MER34",),
        int_rmsk_names=("MER34-int", "HERVMER34-int"),
        notes="HEMO (human endogenous MER34 ORF); secreted/shed env expressed in placenta and stem cells.",
    ),
    "ERVK-6": CuratedGeneSpec(
        gene_symbol="ERVK-6",
        aliases=("HERVK108", "HERV-K108", "ERVK6"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        known_segdup_risk=True,
        notes="HML-2 7p22.1a (Type II); part of tandem duplicated 7p22.1 provirus pair with ERVK-7.",
    ),
    "ERVK-7": CuratedGeneSpec(
        gene_symbol="ERVK-7",
        aliases=("ERVK7", "HERV-K(HML-2.HOM)"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        known_segdup_risk=True,
        notes="HML-2 7p22.1b (Type II); tandemly duplicated partner of ERVK-6.",
    ),
    "ERVK-9": CuratedGeneSpec(
        gene_symbol="ERVK-9",
        aliases=("HERVK109", "HERV-K109", "ERVK9"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 6q14.1 (Type II); retains intact gag/env in reference.",
    ),
    "ERVK-10": CuratedGeneSpec(
        gene_symbol="ERVK-10",
        aliases=("HERVK107", "HERV-K107", "ERVK10"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "np9"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 5q33.3 (Type I).",
    ),
    "ERVK-11": CuratedGeneSpec(
        gene_symbol="ERVK-11",
        aliases=("ERVK11", "HERV-K(3q27.2)"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "np9"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 3q27.2 (Type I); retains intact gag/pro/pol ORFs.",
    ),
    "ERVK-18": CuratedGeneSpec(
        gene_symbol="ERVK-18",
        aliases=("HERVK18", "HERV-K18", "ERVK18"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "np9"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 1q23.3 intronic CD48 provirus (Type I); encodes polymorphic env alleles.",
    ),
    "ERVK-19": CuratedGeneSpec(
        gene_symbol="ERVK-19",
        aliases=("ERVK19", "HERV-K(C19)"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 19q11/19q12 (Type II); coding env/rec locus.",
    ),
    "ERVK-21": CuratedGeneSpec(
        gene_symbol="ERVK-21",
        aliases=("HERVK119", "HERV-K119", "ERVK21"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 12q14.1 (Type II); intact env/rec and polymorphic in human populations.",
    ),
    "ERVK-24": CuratedGeneSpec(
        gene_symbol="ERVK-24",
        aliases=("HERVK101", "HERV-K101", "ERVK24"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "np9"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 22q11.21 (Type I); retains gag/pro/pol ORFs.",
    ),
    "ERVK-25": CuratedGeneSpec(
        gene_symbol="ERVK-25",
        aliases=("HERVK118", "HERV-K118", "ERVK25"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 11q22.1 (Type II); insertionally polymorphic (solo-LTR in CHM13/GRCh38 reference).",
    ),
    "ERVK-28": CuratedGeneSpec(
        gene_symbol="ERVK-28",
        aliases=("HERVK113", "HERV-K113", "ERVK28"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class=RETROVIRAL_CLASS_II,
        family="HERV-K",
        subfamily="HML-2",
        ref_state="provirus",
        expected_domains=("gag", "pro", "pol", "env", "rec"),
        ltr_rmsk_names=("LTR5_Hs",),
        int_rmsk_names=("HERVK-int",),
        notes="HML-2 19p12b (HERV-K113, Type II); young insertionally polymorphic full-length provirus.",
    ),
    # Domesticated Metaviridae (Ty3/gypsy) LTR-retrotransposon gag genes: PNMA family
    "PNMA1": CuratedGeneSpec(
        gene_symbol="PNMA1",
        aliases=("MA1",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA1",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae Ty3/gypsy gag gene; paraneoplastic Ma antigen 1.",
    ),
    "PNMA2": CuratedGeneSpec(
        gene_symbol="PNMA2",
        aliases=("MA2", "MM2"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA2",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae Ty3/gypsy gag gene; forms immunogenic virus-like capsids.",
    ),
    "PNMA3": CuratedGeneSpec(
        gene_symbol="PNMA3",
        aliases=("MA3",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA3",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae Ty3/gypsy gag gene (Xq28).",
    ),
    "MOAP1": CuratedGeneSpec(
        gene_symbol="MOAP1",
        aliases=("PNMA4", "MAP-1"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="MOAP1",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Modulator of apoptosis 1 (alias PNMA4); domesticated Metaviridae Ty3/gypsy gag gene.",
    ),
    "PNMA5": CuratedGeneSpec(
        gene_symbol="PNMA5",
        aliases=("MA5",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA5",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae Ty3/gypsy gag gene (Xq28).",
    ),
    "PNMA6A": CuratedGeneSpec(
        gene_symbol="PNMA6A",
        aliases=("MA6", "PNMA6C"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA6A",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        known_segdup_risk=True,
        notes="Domesticated Metaviridae gag gene within Xq28 inverted-repeat segmental duplication.",
    ),
    "PNMA6E": CuratedGeneSpec(
        gene_symbol="PNMA6E",
        aliases=("PNMA6E_HUMAN",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA6E",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        known_segdup_risk=True,
        notes="Domesticated Metaviridae gag gene in Xq28 PNMA6 segmental duplication cluster.",
    ),
    "PNMA6F": CuratedGeneSpec(
        gene_symbol="PNMA6F",
        aliases=("PNMA6F_HUMAN",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA6F",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        known_segdup_risk=True,
        notes="Domesticated Metaviridae gag gene in Xq28 PNMA6 segmental duplication cluster.",
    ),
    "PNMA8A": CuratedGeneSpec(
        gene_symbol="PNMA8A",
        aliases=("PNMAL1",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA8A",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae Ty3/gypsy gag gene (formerly PNMAL1).",
    ),
    "PNMA8B": CuratedGeneSpec(
        gene_symbol="PNMA8B",
        aliases=("PNMAL2",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA8B",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae Ty3/gypsy gag gene (formerly PNMAL2).",
    ),
    "PNMA8C": CuratedGeneSpec(
        gene_symbol="PNMA8C",
        aliases=(),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="PNMA8C",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae Ty3/gypsy gag gene (19q13.32).",
    ),
    "ZCCHC12": CuratedGeneSpec(
        gene_symbol="ZCCHC12",
        aliases=("SIZN1", "PNMA7A"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="ZCCHC12",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="PNMA-clade domesticated Metaviridae Ty3/gypsy gag-derived zinc-finger gene (Xq24).",
    ),
    "ZCCHC18": CuratedGeneSpec(
        gene_symbol="ZCCHC18",
        aliases=("SIZN2", "PNMA7B"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="ZCCHC18",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="PNMA-clade domesticated Metaviridae Ty3/gypsy gag-derived gene (Xq22.2).",
    ),
    "CCDC8": CuratedGeneSpec(
        gene_symbol="CCDC8",
        aliases=("3M3",),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="CCDC8",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="PNMA-related domesticated Metaviridae gag gene associated with 3-M syndrome.",
    ),
    "LDOC1": CuratedGeneSpec(
        gene_symbol="LDOC1",
        aliases=("MAR7", "RTL7", "SIRH7"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="PNMA",
        subfamily="LDOC1",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae Ty3/gypsy gag gene (Xq27.1; bridges PNMA/MART clades).",
    ),
    # Domesticated Metaviridae (Ty3/gypsy): SIRH / RTL (Sushi-ichi related) family
    "PEG10": CuratedGeneSpec(
        gene_symbol="PEG10",
        aliases=("SIRH1", "EDR", "MAR2", "RTL2", "MEF3L"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="PEG10",
        ref_state="host_gene",
        expected_domains=("gag", "pro", "pol", "capsid"),
        notes="Imprinted domesticated Metaviridae gag-pol gene with conserved -1 programmed ribosomal frameshift.",
    ),
    "RTL1": CuratedGeneSpec(
        gene_symbol="RTL1",
        aliases=("SIRH2", "PEG11", "MAR1", "HUR1"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL1",
        ref_state="host_gene",
        expected_domains=("gag", "pro", "pol", "capsid"),
        notes="Paternally expressed domesticated Metaviridae gag-pol gene (14q32.2 imprinted cluster).",
    ),
    "RTL3": CuratedGeneSpec(
        gene_symbol="RTL3",
        aliases=("SIRH9", "ZCCHC5", "MAR3"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL3",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae gag-derived gene (SIRH9 / ZCCHC5).",
    ),
    "RTL4": CuratedGeneSpec(
        gene_symbol="RTL4",
        aliases=("SIRH11", "ZCCHC16", "MAR4"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL4",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae gag gene (SIRH11 / ZCCHC16) involved in cognition/microglia.",
    ),
    "RTL5": CuratedGeneSpec(
        gene_symbol="RTL5",
        aliases=("SIRH8", "RGAG4", "MAR5"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL5",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae gag gene (SIRH8 / RGAG4).",
    ),
    "RTL6": CuratedGeneSpec(
        gene_symbol="RTL6",
        aliases=("SIRH3", "LDOC1L", "MAR6"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL6",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae gag gene (SIRH3 / LDOC1L; microglial pathogen-clearance protein).",
    ),
    "RTL8A": CuratedGeneSpec(
        gene_symbol="RTL8A",
        aliases=("SIRH5", "FAM127B", "MAR8A"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL8A",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        known_segdup_risk=True,
        notes="Domesticated Metaviridae gag gene in Xq26.3 tandem repeat cluster (RTL8A/B/C).",
    ),
    "RTL8B": CuratedGeneSpec(
        gene_symbol="RTL8B",
        aliases=("SIRH4", "FAM127C", "MAR8B"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL8B",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        known_segdup_risk=True,
        notes="Domesticated Metaviridae gag gene in Xq26.3 tandem repeat cluster (RTL8A/B/C).",
    ),
    "RTL8C": CuratedGeneSpec(
        gene_symbol="RTL8C",
        aliases=("SIRH6", "FAM127A", "MAR8C"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL8C",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        known_segdup_risk=True,
        notes="Domesticated Metaviridae gag gene in Xq26.3 tandem repeat cluster (RTL8A/B/C).",
    ),
    "RTL9": CuratedGeneSpec(
        gene_symbol="RTL9",
        aliases=("SIRH10", "RGAG1", "MAR9"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL9",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="X-linked domesticated Metaviridae gag gene (SIRH10 / RGAG1; fungal defense in microglia).",
    ),
    "RTL10": CuratedGeneSpec(
        gene_symbol="RTL10",
        aliases=("SIRH12", "BOP", "C20orf118", "MAR10"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="SIRH_RTL",
        subfamily="RTL10",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Domesticated Metaviridae gag gene (20q11.21; BH3-only protein / SIRH12).",
    ),
    # Domesticated Metaviridae (Ty3/gypsy): ARC
    "ARC": CuratedGeneSpec(
        gene_symbol="ARC",
        aliases=("ARG3.1", "HARC"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class=RETROVIRAL_CLASS_TY3_GYPSY,
        family="ARC",
        subfamily="ARC",
        ref_state="host_gene",
        expected_domains=("gag", "capsid"),
        notes="Activity-regulated cytoskeleton-associated protein; domesticated Ty3/gypsy capsid forming RNA-transfer capsids.",
    ),
    # Domesticated Non-LTR LINE-1 ORF1p host gene
    "L1TD1": CuratedGeneSpec(
        gene_symbol="L1TD1",
        aliases=("ECAT11", "FLJ10884"),
        element_class=ELEMENT_CLASS_LINE1,
        retroviral_class=RETROVIRAL_CLASS_NONLTR_LINE1,
        family="LINE-1_Domesticated",
        subfamily="L1TD1",
        ref_state="host_gene",
        expected_domains=("orf1p",),
        notes="Domesticated LINE-1 ORF1p-derived stem-cell pluripotency & cancer-associated RNA-binding protein (1p31.3).",
    ),
}


# --- Reverse lookup indexes built deterministically at import time ---
_RMSK_LOOKUP: Dict[str, Tuple[str, str, str, str, bool]] = {}
_CURATED_GENE_LOOKUP: Dict[str, CuratedGeneSpec] = {}
_FAMILY_SPEC_INDEX: Dict[str, List[FamilySpec]] = {}


def _build_indexes() -> None:
    # Priority order ensures unambiguous internal mappings take precedence over shared names
    # (e.g. HERVH48-int -> HERV-Fb1, LTR3 -> HML-6 in LTR-only queries).
    preferred_order = [
        "HML-2", "HML-1", "HML-6", "HML-3", "HML-4", "HML-5",
        "HML-7", "HML-8", "HML-9", "HML-10",
        "HERV-W", "HERV-Fb1", "HERV-H", "HERV-E", "HERV-FRD",
        "HERV-R", "HERV-Fc1", "HERV-T", "HERV-V", "HERV-P(b)",
        "HERV-I", "HERV-MER34", "HERV-L",
    ]
    ordered_keys = [k for k in preferred_order if k in HERV_FAMILY_REGISTRY]
    for k in HERV_FAMILY_REGISTRY:
        if k not in ordered_keys:
            ordered_keys.append(k)

    for key in ordered_keys:
        spec = HERV_FAMILY_REGISTRY[key]
        for alias_key in (spec.key, spec.family, spec.subfamily):
            norm = alias_key.upper()
            _FAMILY_SPEC_INDEX.setdefault(norm, [])
            if spec not in _FAMILY_SPEC_INDEX[norm]:
                _FAMILY_SPEC_INDEX[norm].append(spec)
        # Register internal names first so dual-use names like HERVFC1 resolve as internal
        for name in spec.int_names:
            norm_name = name.upper()
            if norm_name not in _RMSK_LOOKUP:
                _RMSK_LOOKUP[norm_name] = (
                    spec.element_class,
                    spec.retroviral_class,
                    spec.family,
                    spec.subfamily,
                    False,
                )
        for name in spec.ltr_names:
            norm_name = name.upper()
            if norm_name not in _RMSK_LOOKUP:
                _RMSK_LOOKUP[norm_name] = (
                    spec.element_class,
                    spec.retroviral_class,
                    spec.family,
                    spec.subfamily,
                    True,
                )

    for spec in CURATED_CODING_GENES.values():
        _CURATED_GENE_LOOKUP[spec.gene_symbol.upper()] = spec
        for alias in spec.aliases:
            _CURATED_GENE_LOOKUP.setdefault(alias.upper(), spec)


_build_indexes()


def lookup_rmsk_family(
    rep_name: str,
) -> Optional[Tuple[str, str, str, str, bool]]:
    """Map a RepeatMasker ``repName`` to ``(element_class, retroviral_class, family, subfamily, is_ltr)``.

    Returns ``None`` if ``rep_name`` is not in the registered HERV/LTR-element catalog.
    """
    cleaned = (rep_name or "").strip()
    if not cleaned:
        return None
    hit = _RMSK_LOOKUP.get(cleaned.upper())
    if hit is not None:
        return hit
    # Strip trailing RepeatMasker divergence/variant suffixes like "_1" or "-int_1" if needed
    upper = cleaned.upper()
    if upper.endswith("_I") and f"{upper[:-2]}-INT" in _RMSK_LOOKUP:
        return _RMSK_LOOKUP[f"{upper[:-2]}-INT"]
    return None


def classify_rmsk_fallback(
    rep_name: str,
    rep_class: str = "",
    rep_family: str = "",
) -> Optional[Tuple[str, str, str, str, bool]]:
    """Classify a RepeatMasker record using the curated registry first, then repClass/repFamily."""
    hit = lookup_rmsk_family(rep_name)
    if hit is not None:
        return hit
    rclass = (rep_class or "").strip().upper()
    rfam = (rep_family or "").strip().upper()
    rname = (rep_name or "").strip()
    rname_u = rname.upper()
    if rclass != "LTR" and not rfam.startswith("ERV") and "GYPSY" not in rfam:
        return None

    is_int = (
        rname_u.endswith("-INT")
        or rname_u.endswith("_I")
        or rname_u.endswith("-I")
        or rname_u.endswith("INT")
        or "HERV" in rname_u
        and not ("LTR" in rname_u)
    )
    is_ltr = not is_int
    if "ERVK" in rfam:
        return (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", rname, is_ltr)
    if "ERV1" in rfam:
        return (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-ClassI", rname, is_ltr)
    if "ERVL" in rfam:
        return (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_III, "HERV-L", rname, is_ltr)
    if "GYPSY" in rfam:
        return (ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, "Gypsy_LTR", rname, is_ltr)
    if rclass == "LTR":
        return (ELEMENT_CLASS_OTHER_LTR, "Unknown", rfam or "LTR_Other", rname, is_ltr)
    return None


def lookup_curated_gene(symbol_or_alias: str) -> Optional[CuratedGeneSpec]:
    """Return the ``CuratedGeneSpec`` for an HGNC symbol or registered alias (case-insensitive)."""
    cleaned = (symbol_or_alias or "").strip()
    if not cleaned:
        return None
    return _CURATED_GENE_LOOKUP.get(cleaned.upper())


def resolve_family_specs(family_queries: Optional[Iterable[str]]) -> List[FamilySpec]:
    """Resolve user-supplied family/subfamily names (e.g. 'HERV-K', 'HML-2', 'HERV-W') to specs."""
    if not family_queries:
        return []
    seen_keys: Set[str] = set()
    resolved: List[FamilySpec] = []
    for raw in family_queries:
        token = raw.strip()
        if not token:
            continue
        upper = token.upper()
        matches = _FAMILY_SPEC_INDEX.get(upper)
        if not matches:
            # Tolerate hyphen-less variants like HML2, HERVW, HERVK, HERVH
            compact = upper.replace("-", "").replace("_", "")
            matches = [
                spec
                for spec in HERV_FAMILY_REGISTRY.values()
                if compact in {
                    spec.key.upper().replace("-", ""),
                    spec.family.upper().replace("-", ""),
                    spec.subfamily.upper().replace("-", ""),
                }
            ]
        for spec in matches:
            if spec.key not in seen_keys:
                seen_keys.add(spec.key)
                resolved.append(spec)
    return resolved


def is_nested_te_repeat(rep_name: str, rep_class: str = "", rep_family: str = "") -> bool:
    """Return True if a RepeatMasker entry is a non-LTR TE (Alu, LINE-1, SVA, etc.) that can nest in ERVs."""
    rclass = (rep_class or "").strip().upper()
    rfam = (rep_family or "").strip().upper()
    rname = (rep_name or "").strip().upper()
    if rclass in {"SINE", "LINE", "RETROPOSON"}:
        return True
    if any(tok in rfam for tok in ("ALU", "L1", "L2", "SVA", "MIR", "CR1", "RTE")):
        return True
    if rname.startswith(("ALU", "L1", "L2", "FLAM", "FRAM", "SVA", "HAL1")):
        return True
    return False
