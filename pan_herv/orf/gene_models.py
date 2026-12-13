"""Curated gene-model overlay for functional HERVs and domesticated Metaviridae genes.

Preserves exact biological boundaries—multi-exon splicing (e.g., HML-2 ``rec`` / ``np9``,
HML-6 ``rec``), programmed ``-1`` ribosomal frameshifts (HML-2 Gag-Pro-Pol and ``PEG10``
RF1/RF2), Type-I Delta292 positive-control caveats, and known polymorphic stop controls
(``ERV3-1`` p.R393* / rs140702765)—alongside family-agnostic 6-frame/HMMER calling.

Pure Python 3.9+ standard library implementation.
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from pan_herv.orf.orf_caller import (
    ORF_STATUS_ABSENT,
    ORF_STATUS_DISRUPTED_FRAMESHIFT,
    ORF_STATUS_DISRUPTED_STOP,
    ORF_STATUS_INTACT,
    ORF_STATUS_NOT_EVALUABLE,
    ORF_STATUS_TRUNCATED,
    TRANSLATION_COMPETENT_STATUSES,
    ORFEvaluation,
    assess_intrinsic_orf,
    clean_dna,
    evaluate_feature_orf,
    read_fasta,
    reverse_complement,
    translate_dna,
)
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    LocusRecord,
    atomic_write_tsv,
)

# Canonical eukaryotic/retroviral -1 slippery heptamers (X_XXY_YYZ).
DEFAULT_SLIPPERY_HEPTAMERS: Tuple[str, ...] = (
    "GGGAAAC",  # PEG10 RF1/RF2, HML-2 Gag->Pro
    "TTTAAAC",  # HML-2 Pro->Pol, Betaretrovirus
    "AAAAAAC",  # MMTV / Betaretrovirus / Ty3-gypsy
    "GGGTTTT",
    "TTTTTTA",
    "GGGAAGT",
)

# Canonical splice-site dinucleotide pairs (donor, acceptor) in transcript orientation.
CANONICAL_SPLICE_PAIRS = frozenset({
    ("GT", "AG"),
    ("GC", "AG"),
    ("AT", "AC"),
})

# HML-2 KCON reference coordinates (0-based half-open; carried forward from orf_analysis.py).
HML2_TYPE1_DELETION_RANGE: Tuple[int, int] = (6501, 6793)  # exact 292-nt Delta292 deletion
HML2_TYPE2_REC_EXONS: Tuple[Tuple[int, int], ...] = ((6450, 6711), (8410, 8467))
HML2_TYPE1_NP9_EXONS: Tuple[Tuple[int, int], ...] = ((6450, 6494), (8118, 8299))


# --- Dataclasses defining curated gene models ---

@dataclass(frozen=True)
class ProgrammedFrameshiftSpec:
    """Specification of a biological programmed ribosomal frameshift junction."""
    junction_name: str               # e.g. "PEG10_RF1_RF2", "HML2_gag_pro", "HML2_pro_pol"
    upstream_feature: str            # e.g. "RF1" or "gag"
    downstream_feature: str          # e.g. "RF2" or "pro"
    shift: int = -1                  # -1 (standard retroviral/PEG10) or +1
    slippery_motifs: Tuple[str, ...] = DEFAULT_SLIPPERY_HEPTAMERS
    upstream_range: Optional[Tuple[int, int]] = None      # optional 0-based (start, end)
    downstream_range: Optional[Tuple[int, int]] = None    # optional 0-based (start, end)
    slip_site_end_coord: Optional[int] = None             # optional 0-based end of heptamer in frame 0
    notes: str = ""


@dataclass(frozen=True)
class CuratedFeatureSpec:
    """One coding feature belonging to a curated gene or proviral model."""
    feature_name: str                # gag | pro | pol | env | rec | np9 | capsid | RF1 | RF2 | RF1_RF2
    expected_aa_len: int
    min_aa_len_floor: int = 100
    is_spliced: bool = False
    relative_exons: Tuple[Tuple[int, int], ...] = ()  # 0-based half-open reference exons if fixed
    require_start_codon: bool = True
    accessed_by_frameshift: Optional[str] = None      # junction_name if translated via programmed shift
    notes: str = ""


@dataclass(frozen=True)
class CuratedGeneModel:
    """Structured biological model for a functional HERV or domesticated Metaviridae gene."""
    model_id: str
    gene_symbol: str
    aliases: Tuple[str, ...]
    element_class: str               # HERV_Retroviridae | LTR_Retrotransposon_Metaviridae
    retroviral_class: str            # Class_I | Class_II | Class_III | Ty3_Gypsy_Metaviridae
    family: str
    subfamily: str
    cytoband: str
    features: Tuple[CuratedFeatureSpec, ...]
    programmed_frameshifts: Tuple[ProgrammedFrameshiftSpec, ...] = ()
    is_spliced_model: bool = False
    polymorphic_caveats: str = ""
    notes: str = ""

    @property
    def min_aa_len_floor(self) -> int:
        return min((f.min_aa_len_floor for f in self.features), default=100)

    def has_programmed_frameshift(self) -> bool:
        return len(self.programmed_frameshifts) > 0


# --- Curated Registry ---

def _single_feature_model(
    *,
    gene_symbol: str,
    aliases: Tuple[str, ...],
    element_class: str,
    retroviral_class: str,
    family: str,
    subfamily: str,
    cytoband: str,
    feature_name: str,
    expected_aa_len: int,
    min_aa_len_floor: int = 100,
    polymorphic_caveats: str = "",
    notes: str = "",
) -> CuratedGeneModel:
    return CuratedGeneModel(
        model_id=gene_symbol,
        gene_symbol=gene_symbol,
        aliases=aliases,
        element_class=element_class,
        retroviral_class=retroviral_class,
        family=family,
        subfamily=subfamily,
        cytoband=cytoband,
        features=(
            CuratedFeatureSpec(
                feature_name=feature_name,
                expected_aa_len=expected_aa_len,
                min_aa_len_floor=min_aa_len_floor,
                is_spliced=False,
                require_start_codon=True,
            ),
        ),
        polymorphic_caveats=polymorphic_caveats,
        notes=notes,
    )


CURATED_GENE_MODELS: Dict[str, CuratedGeneModel] = {
    # --- Coding HERV env / gag / accessory genes (HERV_Retroviridae) ---
    "ERVW-1": _single_feature_model(
        gene_symbol="ERVW-1",
        aliases=("Syncytin-1", "SYNCYTIN1", "HERV-W_7q21.2", "HERV-W_env"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-W",
        subfamily="HERVW",
        cytoband="7q21.2",
        feature_name="env",
        expected_aa_len=538,
        notes="Fusogenic placental syncytiotrophoblast envelope glycoprotein (Syncytin-1).",
    ),
    "ERVFRD-1": _single_feature_model(
        gene_symbol="ERVFRD-1",
        aliases=("Syncytin-2", "SYNCYTIN2", "HERV-FRD_6p24.1", "HERV-FRD_env"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-FRD",
        subfamily="HERVFRD",
        cytoband="6p24.1",
        feature_name="env",
        expected_aa_len=538,
        notes="Fusogenic and immunosuppressive placental envelope glycoprotein (Syncytin-2).",
    ),
    "ERV3-1": _single_feature_model(
        gene_symbol="ERV3-1",
        aliases=("HERV-R", "ERV3", "HERV-R_7q11.21", "ERV3-1_env"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-R",
        subfamily="ERV3",
        cytoband="7q11.21",
        feature_name="env",
        expected_aa_len=604,
        polymorphic_caveats=(
            "Carries common human polymorphic premature stop codon p.R393* (rs140702765) "
            "truncating the 604 aa envelope protein; serves as a natural population-level "
            "Ref_Intact_Hap_Disrupted positive control."
        ),
        notes="Conserved placental/trophoblast HERV-R envelope with known p.R393* (rs140702765) nonsense polymorphism.",
    ),
    "ERVH48-1": _single_feature_model(
        gene_symbol="ERVH48-1",
        aliases=("Suppressyn", "SUPYN", "HERV-Fb1", "HERV-Fb1_21q22.3"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-Fb",
        subfamily="HERV-Fb1",
        cytoband="21q22.3",
        feature_name="env",
        expected_aa_len=160,
        min_aa_len_floor=80,
        notes="Truncated secreted HERV-Fb1 envelope (Suppressyn) inhibiting Syncytin-1/ASCT2 fusion.",
    ),
    "ERVFC1-1": _single_feature_model(
        gene_symbol="ERVFC1-1",
        aliases=("HERV-Fc1", "HERVFC1", "HERV-Fc1_Xq21.33"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-Fc",
        subfamily="HERV-Fc1",
        cytoband="Xq21.33",
        feature_name="env",
        expected_aa_len=584,
        notes="Full-length Class-I HERV-Fc1 envelope ORF on Xq21.33.",
    ),
    "ERVV-1": _single_feature_model(
        gene_symbol="ERVV-1",
        aliases=("HERV-V1", "ERVV1", "HERV-V_19q13.41_1"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-V",
        subfamily="HERVV1",
        cytoband="19q13.41",
        feature_name="env",
        expected_aa_len=477,
        notes="Placenta-enriched HERV-V1 envelope ORF on 19q13.41.",
    ),
    "ERVV-2": _single_feature_model(
        gene_symbol="ERVV-2",
        aliases=("HERV-V2", "ERVV2", "HERV-V_19q13.41_2"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-V",
        subfamily="HERVV2",
        cytoband="19q13.41",
        feature_name="env",
        expected_aa_len=535,
        notes="Placenta-enriched HERV-V2 envelope ORF in tandem with ERVV-1 on 19q13.41.",
    ),
    "ERVPABLB": _single_feature_model(
        gene_symbol="ERVPABLB",
        aliases=("HERV-Pb1", "ERVP(b)", "HERV-Pb1_14q32.12"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-P",
        subfamily="HERV-Pb1",
        cytoband="14q32.12",
        feature_name="env",
        expected_aa_len=665,
        notes="Full-length Class-I HERV-Pb1 envelope ORF on 14q32.12.",
    ),
    "ERVT": _single_feature_model(
        gene_symbol="ERVT",
        aliases=("ERVT-1", "HERV-T", "HERV-T_19q13.11", "HERVT_env"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_I",
        family="HERV-T",
        subfamily="HERVT",
        cytoband="19q13.11",
        feature_name="env",
        expected_aa_len=626,
        notes="Conserved HERV-T envelope ORF (MCT1 receptor-interfering retroviral env).",
    ),
    "HML-2": CuratedGeneModel(
        model_id="HML-2",
        gene_symbol="HML-2",
        aliases=("HERV-K_HML-2", "HML2", "HERVK_HML2"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_II",
        family="HERV-K",
        subfamily="HML-2",
        cytoband="multi-locus",
        features=(
            CuratedFeatureSpec(
                feature_name="gag",
                expected_aa_len=666,
                min_aa_len_floor=100,
                relative_exons=((1111, 3112),),
                require_start_codon=True,
                notes="Gag structural polyprotein (KCON 1111..3112).",
            ),
            CuratedFeatureSpec(
                feature_name="pro",
                expected_aa_len=334,
                min_aa_len_floor=100,
                relative_exons=((2913, 3918),),
                require_start_codon=False,
                accessed_by_frameshift="HML2_gag_pro",
                notes="Protease-dUTPase ORF translated via -1 programmed ribosomal frameshift from gag.",
            ),
            CuratedFeatureSpec(
                feature_name="pol",
                expected_aa_len=956,
                min_aa_len_floor=100,
                relative_exons=((3878, 6749),),
                require_start_codon=False,
                accessed_by_frameshift="HML2_pro_pol",
                notes=(
                    "RT/RNase-H/Integrase ORF translated via -1 programmed frameshift from pro "
                    "(Type-II KCON 3878..6749). Type-I Delta292 deletion [6501, 6793) truncates "
                    "Pol at 6501 (~874 aa) and precludes native Pol translation."
                ),
            ),
            CuratedFeatureSpec(
                feature_name="env",
                expected_aa_len=699,
                min_aa_len_floor=100,
                relative_exons=((6450, 8550),),
                require_start_codon=True,
                notes="Envelope glycoprotein ORF (Type-II KCON 6450..8550).",
            ),
            CuratedFeatureSpec(
                feature_name="rec",
                expected_aa_len=105,
                min_aa_len_floor=60,
                is_spliced=True,
                relative_exons=HML2_TYPE2_REC_EXONS,
                require_start_codon=True,
                notes="Type-II spliced 2-exon Rec accessory ORF (KCON (6450,6711)+(8410,8467)).",
            ),
            CuratedFeatureSpec(
                feature_name="np9",
                expected_aa_len=74,
                min_aa_len_floor=50,
                is_spliced=True,
                relative_exons=HML2_TYPE1_NP9_EXONS,
                require_start_codon=True,
                notes="Type-I (Delta292) spliced 2-exon Np9 accessory ORF (Type-I KCON (6450,6494)+(8118,8299)).",
            ),
        ),
        programmed_frameshifts=(
            ProgrammedFrameshiftSpec(
                junction_name="HML2_gag_pro",
                upstream_feature="gag",
                downstream_feature="pro",
                shift=-1,
                slippery_motifs=("GGGAAAC", "AAAAAAC", "TTTAAAC"),
                upstream_range=(1111, 3112),
                downstream_range=(2913, 3918),
                notes="Class-II -1 programmed ribosomal frameshift linking Gag to Pro-dUTPase.",
            ),
            ProgrammedFrameshiftSpec(
                junction_name="HML2_pro_pol",
                upstream_feature="pro",
                downstream_feature="pol",
                shift=-1,
                slippery_motifs=("TTTAAAC", "GGGAAAC", "AAAAAAC"),
                upstream_range=(2913, 3918),
                downstream_range=(3878, 6749),
                notes="Class-II -1 programmed ribosomal frameshift linking Pro to Pol.",
            ),
        ),
        is_spliced_model=True,
        polymorphic_caveats=(
            "Type-I (Delta292, KCON [6501, 6793)) alleles lack native Pol translation and can "
            "only achieve an altered Pol-Env read-through; Type-I encodes spliced np9 whereas "
            "Type-II encodes spliced rec. Programmed -1 Gag/Pro and Pro/Pol shifts are native biology."
        ),
        notes="Canonical human-specific Class-II HERV-K (HML-2) proviral architecture.",
    ),
    "HML-6": CuratedGeneModel(
        model_id="HML-6",
        gene_symbol="HML-6",
        aliases=("HERV-K_HML-6", "HML6", "HERVK3I"),
        element_class=ELEMENT_CLASS_HERV,
        retroviral_class="Class_II",
        family="HERV-K",
        subfamily="HML-6",
        cytoband="multi-locus",
        features=(
            CuratedFeatureSpec(
                feature_name="rec",
                expected_aa_len=95,
                min_aa_len_floor=55,
                is_spliced=True,
                require_start_codon=True,
                notes="Spliced 2-exon HML-6 Rec-like accessory ORF (requires lower min_aa_len floor).",
            ),
            CuratedFeatureSpec(
                feature_name="env",
                expected_aa_len=650,
                min_aa_len_floor=100,
                is_spliced=False,
                require_start_codon=True,
                notes="HML-6 envelope ORF when intact.",
            ),
        ),
        is_spliced_model=True,
        notes="Class-II HERV-K (HML-6) group with spliced Rec accessory coding potential.",
    ),

    # --- Domesticated Metaviridae (Ty3/gypsy) gag / gag-pol genes (LTR_Retrotransposon_Metaviridae) ---
    "PNMA1": _single_feature_model(
        gene_symbol="PNMA1", aliases=("MA1",),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA1", cytoband="14q24.3",
        feature_name="capsid", expected_aa_len=353,
        notes="Domesticated Metaviridae (Ty3/gypsy) Gag-derived capsid gene PNMA1.",
    ),
    "PNMA2": _single_feature_model(
        gene_symbol="PNMA2", aliases=("MA2",),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA2", cytoband="8p21.2",
        feature_name="capsid", expected_aa_len=364,
        notes="Domesticated Metaviridae Gag-derived virus-like capsid protein PNMA2.",
    ),
    "PNMA3": _single_feature_model(
        gene_symbol="PNMA3", aliases=("MA3",),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA3", cytoband="Xq28",
        feature_name="capsid", expected_aa_len=463,
        notes="Domesticated Metaviridae Gag-derived gene PNMA3 on Xq28.",
    ),
    "MOAP1": _single_feature_model(
        gene_symbol="MOAP1", aliases=("PNMA4", "MAP-1"),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="MOAP1", cytoband="14q32.12",
        feature_name="capsid", expected_aa_len=351,
        notes="Modulator of apoptosis 1 (PNMA4), domesticated Metaviridae Gag-derived gene.",
    ),
    "PNMA5": _single_feature_model(
        gene_symbol="PNMA5", aliases=(),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA5", cytoband="Xq28",
        feature_name="capsid", expected_aa_len=448,
        notes="Domesticated Metaviridae Gag-derived gene PNMA5 on Xq28.",
    ),
    "PNMA6A": _single_feature_model(
        gene_symbol="PNMA6A", aliases=("PNMA6B",),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA6A", cytoband="Xq28",
        feature_name="capsid", expected_aa_len=399,
        polymorphic_caveats="Located within Xq28 segmental duplication / inverted repeat region; watch SEGDUP_MULTI_COPY QC.",
        notes="Domesticated Metaviridae Gag-derived gene PNMA6A on Xq28.",
    ),
    "PNMA6E": _single_feature_model(
        gene_symbol="PNMA6E", aliases=(),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA6E", cytoband="Xq28",
        feature_name="capsid", expected_aa_len=637,
        notes="Domesticated Metaviridae Gag-derived gene PNMA6E on Xq28.",
    ),
    "PNMA6F": _single_feature_model(
        gene_symbol="PNMA6F", aliases=(),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA6F", cytoband="Xq28",
        feature_name="capsid", expected_aa_len=396,
        notes="Domesticated Metaviridae Gag-derived gene PNMA6F on Xq28.",
    ),
    "PNMA8A": _single_feature_model(
        gene_symbol="PNMA8A", aliases=("PNMAL1",),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA8A", cytoband="19q13.32",
        feature_name="capsid", expected_aa_len=439,
        notes="Domesticated Metaviridae Gag-derived gene PNMA8A (PNMAL1) on 19q13.32.",
    ),
    "PNMA8B": _single_feature_model(
        gene_symbol="PNMA8B", aliases=("PNMAL2",),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA8B", cytoband="19q13.32",
        feature_name="capsid", expected_aa_len=520,
        notes="Domesticated Metaviridae Gag-derived gene PNMA8B (PNMAL2) on 19q13.32.",
    ),
    "PNMA8C": _single_feature_model(
        gene_symbol="PNMA8C", aliases=(),
        element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
        family="PNMA", subfamily="PNMA8C", cytoband="19q13.32",
        feature_name="capsid", expected_aa_len=342,
        notes="Domesticated Metaviridae Gag-derived gene PNMA8C on 19q13.32.",
    ),
    "PEG10": CuratedGeneModel(
        model_id="PEG10",
        gene_symbol="PEG10",
        aliases=("SIRH1", "RTL2", "EDR", "MAR2"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class="Ty3_Gypsy_Metaviridae",
        family="SIRH_RTL",
        subfamily="PEG10",
        cytoband="7q21.3",
        features=(
            CuratedFeatureSpec(
                feature_name="capsid",
                expected_aa_len=325,
                min_aa_len_floor=100,
                require_start_codon=True,
                notes="PEG10 RF1 Gag-like capsid protein (~325 aa).",
            ),
            CuratedFeatureSpec(
                feature_name="pro",
                expected_aa_len=383,
                min_aa_len_floor=100,
                require_start_codon=False,
                accessed_by_frameshift="PEG10_RF1_RF2",
                notes="PEG10 RF2 Pol/aspartyl-protease region translated via programmed -1 frameshift from RF1 (RF1/RF2 fusion ~708 aa).",
            ),
        ),
        programmed_frameshifts=(
            ProgrammedFrameshiftSpec(
                junction_name="PEG10_RF1_RF2",
                upstream_feature="capsid",
                downstream_feature="pro",
                shift=-1,
                slippery_motifs=("GGGAAAC",),
                notes=(
                    "Evolutionarily conserved mammalian programmed -1 ribosomal frameshift "
                    "at canonical GGGAAAC slippery heptamer + downstream pseudoknot yielding "
                    "the ~708 aa PEG10 RF1/RF2 fusion polyprotein."
                ),
            ),
        ),
        polymorphic_caveats=(
            "The RF1->RF2 shift is a conserved programmed -1 ribosomal frameshift at GGGAAAC "
            "and MUST NEVER be misclassified as a disruptive frameshift defect."
        ),
        notes="Paternally expressed imprinted Metaviridae (Sushi-ichi/Ty3-gypsy) domesticated gene.",
    ),
    "RTL1": _single_feature_model(
        gene_symbol="RTL1",
        aliases=("PEG11", "SIRH2", "MAR1"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class="Ty3_Gypsy_Metaviridae",
        family="SIRH_RTL",
        subfamily="RTL1",
        cytoband="14q32.2",
        feature_name="capsid",
        expected_aa_len=1358,
        notes="Paternally expressed intronless Metaviridae Gag-Pro-Pol-like domesticated gene RTL1 (PEG11).",
    ),
    "ARC": _single_feature_model(
        gene_symbol="ARC",
        aliases=("ARG3.1", "hArc"),
        element_class=ELEMENT_CLASS_METAVIRIDAE,
        retroviral_class="Ty3_Gypsy_Metaviridae",
        family="ARC",
        subfamily="ARC",
        cytoband="8q24.3",
        feature_name="capsid",
        expected_aa_len=396,
        notes="Neuronal activity-regulated cytoskeleton-associated Ty3/gypsy capsid protein forming RNA-transporting capsids.",
    ),
    # Non-LTR Retrotransposon LINE-1 (active L1HS ORF1p + ORF2p EN/RT and domesticated L1TD1)
    "L1HS": CuratedGeneModel(
        model_id="L1HS",
        gene_symbol="L1HS",
        aliases=("LINE-1", "L1.3", "L1RP", "L1PA1"),
        element_class=ELEMENT_CLASS_LINE1,
        retroviral_class="NonLTR_LINE1",
        family="LINE-1",
        subfamily="L1HS",
        cytoband="multi_locus",
        features=(
            CuratedFeatureSpec(
                feature_name="orf1p",
                expected_aa_len=338,
                min_aa_len_floor=250,
                notes="LINE-1 ORF1p RNA-binding chaperone protein (~338 aa; Pfam Transposase_22).",
            ),
            CuratedFeatureSpec(
                feature_name="orf2p",
                expected_aa_len=1275,
                min_aa_len_floor=900,
                notes="LINE-1 ORF2p Endonuclease (Exo_endo_phos) + Reverse Transcriptase (RVT_1) + Cys-rich domain (~1,275 aa).",
            ),
        ),
        notes="Actively mobilizing human-specific LINE-1 retrotransposon (~6.0 kb full length; bicistronic ORF1p + ORF2p).",
    ),
    "L1TD1": _single_feature_model(
        gene_symbol="L1TD1",
        aliases=("ECAT11", "FLJ10884"),
        element_class=ELEMENT_CLASS_LINE1,
        retroviral_class="NonLTR_LINE1",
        family="LINE-1_Domesticated",
        subfamily="L1TD1",
        cytoband="1p31.3",
        feature_name="orf1p",
        expected_aa_len=865,
        notes="Domesticated LINE-1 ORF1p-derived RNA-binding protein (ECAT11); stem-cell pluripotency and cancer-testis marker.",
    ),
}

# Build case-insensitive lookup index across model IDs, gene symbols, and aliases.
_MODEL_LOOKUP: Dict[str, CuratedGeneModel] = {}
for _model in CURATED_GENE_MODELS.values():
    for _token in (_model.model_id, _model.gene_symbol, *_model.aliases):
        _MODEL_LOOKUP[_token.strip().upper()] = _model


def get_gene_model(name: str) -> Optional[CuratedGeneModel]:
    """Look up a curated gene model by symbol, model_id, or alias (case-insensitive)."""
    if not name:
        return None
    return _MODEL_LOOKUP.get(name.strip().upper())


def list_gene_models(
    *,
    element_class: Optional[str] = None,
    family: Optional[str] = None,
) -> List[CuratedGeneModel]:
    """List curated gene models optionally filtered by ``element_class`` and/or ``family``."""
    out: List[CuratedGeneModel] = []
    for model in CURATED_GENE_MODELS.values():
        if element_class and model.element_class != element_class:
            continue
        if family and model.family.lower() != family.lower():
            continue
        out.append(model)
    out.sort(key=lambda m: (m.element_class, m.family, m.gene_symbol))
    return out


def match_gene_model_for_locus(locus: LocusRecord) -> Optional[CuratedGeneModel]:
    """Match a ``LocusRecord`` to its curated gene model, if any."""
    for candidate in (locus.gene_symbol, locus.subfamily, locus.family):
        if candidate:
            model = get_gene_model(candidate)
            if model is not None:
                return model
    return None


# --- Multi-exon splicing helper ---

@dataclass(frozen=True)
class SplicedCDS:
    """Result of strand-aware multi-exon CDS extraction."""
    cds_dna: str
    protein: str
    strand: str
    exons_genomic_order: Tuple[Tuple[int, int], ...]
    intron_splice_sites: Tuple[Tuple[str, str], ...]   # (donor, acceptor) per intron in transcript orientation
    canonical_splice_sites_ok: bool


def extract_spliced_cds(
    seq: str,
    exons: Sequence[Tuple[int, int]],
    *,
    strand: str = "+",
) -> SplicedCDS:
    """Extract a spliced coding sequence from 0-based half-open exon intervals.

    Parameters
    ----------
    seq:
        Genomic/locus nucleotide sequence in forward (``+``) orientation.
    exons:
        Sequence of 0-based half-open ``(start, end)`` exon coordinates relative to ``seq``.
        Exons may be passed in genomic or transcription order; they are validated for
        bounds and non-overlap, then spliced in biological 5'->3' transcription order
        (ascending genomic coordinates for ``+``; descending genomic coordinates with
        reverse complementation for ``-``).
    strand:
        ``"+"`` or ``"-"``.
    """
    if strand not in {"+", "-"}:
        raise ValueError(f"strand must be '+' or '-'; got {strand}")
    if not exons:
        raise ValueError("exons must contain at least one (start, end) interval")

    dna = clean_dna(seq, strip_gaps=True)
    seq_len = len(dna)

    sorted_exons = sorted((int(s), int(e)) for s, e in exons)
    for idx, (s, e) in enumerate(sorted_exons):
        if s < 0 or e <= s or e > seq_len:
            raise ValueError(
                f"Exon interval ({s}, {e}) out of bounds for sequence length {seq_len}"
            )
        if idx > 0 and s < sorted_exons[idx - 1][1]:
            raise ValueError(
                f"Overlapping exons: {sorted_exons[idx - 1]} and {(s, e)}"
            )

    intron_sites: List[Tuple[str, str]] = []
    if strand == "+":
        cds_parts = [dna[s:e] for s, e in sorted_exons]
        cds_dna = "".join(cds_parts)
        for idx in range(len(sorted_exons) - 1):
            intron_start = sorted_exons[idx][1]
            intron_end = sorted_exons[idx + 1][0]
            if intron_end - intron_start >= 4:
                donor = dna[intron_start : intron_start + 2]
                acceptor = dna[intron_end - 2 : intron_end]
            else:
                donor, acceptor = "", ""
            intron_sites.append((donor, acceptor))
    else:
        # Minus strand: transcription runs from highest genomic exon to lowest.
        tx_exons = list(reversed(sorted_exons))
        cds_parts = [reverse_complement(dna[s:e]) for s, e in tx_exons]
        cds_dna = "".join(cds_parts)
        for idx in range(len(tx_exons) - 1):
            upstream_exon = tx_exons[idx]      # higher genomic coords (5' of transcript)
            downstream_exon = tx_exons[idx + 1]  # lower genomic coords (3' of transcript)
            intron_lo = downstream_exon[1]
            intron_hi = upstream_exon[0]
            if intron_hi - intron_lo >= 4:
                # 5' intron donor on '-' strand is reverse complement of [intron_hi-2, intron_hi)
                donor = reverse_complement(dna[intron_hi - 2 : intron_hi])
                # 3' intron acceptor on '-' strand is reverse complement of [intron_lo, intron_lo+2)
                acceptor = reverse_complement(dna[intron_lo : intron_lo + 2])
            else:
                donor, acceptor = "", ""
            intron_sites.append((donor, acceptor))

    canonical_ok = all(pair in CANONICAL_SPLICE_PAIRS for pair in intron_sites)
    prot_full = translate_dna(cds_dna, frame=0)
    prot = prot_full[:-1] if prot_full.endswith("*") and "*" not in prot_full[:-1] else prot_full

    return SplicedCDS(
        cds_dna=cds_dna,
        protein=prot,
        strand=strand,
        exons_genomic_order=tuple(sorted_exons),
        intron_splice_sites=tuple(intron_sites),
        canonical_splice_sites_ok=canonical_ok,
    )


# --- Programmed ribosomal frameshift evaluator ---

@dataclass(frozen=True)
class ProgrammedFrameshiftResult:
    """Evaluation of a programmed ribosomal frameshift (e.g. PEG10 RF1/RF2 or HML-2 Gag-Pro-Pol)."""
    junction_name: str
    shift: int
    frameshift_is_programmed: bool   # Always True for a curated programmed-shift locus
    is_programmed_shift_intact: bool
    upstream_status: str
    downstream_status: str
    fusion_status: str               # Intact | Disrupted_Stop | Disrupted_Frameshift | Truncated | Slip_Site_Disrupted
    slip_site_found: bool
    slip_site_seq: str
    slip_site_pos: Optional[int]     # 0-based start of 7-nt slippery heptamer in oriented sequence
    upstream_protein: str
    downstream_protein: str
    fusion_protein: str
    fusion_dna: str
    ref_evaluation: Optional[ORFEvaluation] = None
    notes: str = ""


def _locate_slip_site(
    dna: str,
    upstream_start: int,
    upstream_end: int,
    downstream_start: int,
    downstream_end: int,
    *,
    shift: int,
    slippery_motifs: Sequence[str],
    explicit_slip_end: Optional[int] = None,
) -> Tuple[bool, str, Optional[int], Optional[int]]:
    """Locate a frame-compatible slippery heptamer inside the RF1/RF2 overlap window.

    Returns ``(found, heptamer_seq, heptamer_start, pre_shift_end)``.
    For a ``-1`` frameshift, ``pre_shift_end = heptamer_start + 7`` must satisfy:
      * ``(pre_shift_end - upstream_start) % 3 == 0`` (ends on an upstream codon boundary), and
      * ``(pre_shift_end + shift - downstream_start) % 3 == 0`` (re-enters exact downstream frame).
    """
    if explicit_slip_end is not None:
        if upstream_start < explicit_slip_end <= min(len(dna), upstream_end):
            hep_start = explicit_slip_end - 7
            hep_seq = dna[hep_start:explicit_slip_end] if hep_start >= 0 else ""
            motif_ok = (hep_seq in slippery_motifs) if slippery_motifs else True
            return motif_ok, hep_seq, (hep_start if hep_start >= 0 else None), explicit_slip_end

    # Search inside overlap region [max(upstream_start, downstream_start - 7), min(upstream_end, downstream_end)]
    search_lo = max(upstream_start, downstream_start - 7)
    search_hi = min(len(dna), upstream_end, downstream_end)
    if search_hi - search_lo < 7:
        return False, "", None, None

    for motif in slippery_motifs:
        m_up = motif.upper()
        pos = dna.find(m_up, search_lo, search_hi)
        while pos != -1:
            pre_end = pos + len(m_up)
            if (
                (pre_end - upstream_start) % 3 == 0
                and (pre_end + shift - downstream_start) % 3 == 0
            ):
                return True, m_up, pos, pre_end
            pos = dna.find(m_up, pos + 1, search_hi)

    # Secondary check: locate motif even if downstream_start wasn't exact codon-aligned,
    # preferring a motif whose end aligns with upstream frame 0.
    for motif in slippery_motifs:
        m_up = motif.upper()
        pos = dna.find(m_up, search_lo, search_hi)
        while pos != -1:
            pre_end = pos + len(m_up)
            if (pre_end - upstream_start) % 3 == 0:
                return True, m_up, pos, pre_end
            pos = dna.find(m_up, pos + 1, search_hi)

    return False, "", None, None


def evaluate_programmed_frameshift(
    seq: str,
    spec: ProgrammedFrameshiftSpec,
    *,
    upstream_range: Optional[Tuple[int, int]] = None,
    downstream_range: Optional[Tuple[int, int]] = None,
    slip_site_end_coord: Optional[int] = None,
    strand: str = "+",
    ref_seq: Optional[str] = None,
    require_upstream_start: bool = True,
) -> ProgrammedFrameshiftResult:
    """Evaluate a programmed ribosomal frameshift junction without miscalling it as a defect.

    Constructs the exact ribosome-shifted fusion CDS:
      ``fusion_dna = dna[up_start : pre_shift_end] + dna[pre_shift_end + shift : down_end]``
    and evaluates upstream, downstream, and fusion integrity independently.

    If ``ref_seq`` is supplied, also evaluates the haplotype fusion CDS against the
    locus reference fusion CDS using ``evaluate_feature_orf``.
    """
    if strand not in {"+", "-"}:
        raise ValueError(f"strand must be '+' or '-'; got {strand}")
    dna = clean_dna(seq, strip_gaps=True)
    if strand == "-":
        dna = reverse_complement(dna)

    up_rng = upstream_range or spec.upstream_range
    down_rng = downstream_range or spec.downstream_range
    if up_rng is None or down_rng is None:
        raise ValueError(
            f"upstream_range and downstream_range must be provided for {spec.junction_name}"
        )

    up_s, up_e = int(up_rng[0]), int(up_rng[1])
    dn_s, dn_e = int(down_rng[0]), int(down_rng[1])
    if up_s < 0 or up_e > len(dna) or dn_s < 0 or dn_e > len(dna) or up_e <= up_s or dn_e <= dn_s:
        return ProgrammedFrameshiftResult(
            junction_name=spec.junction_name,
            shift=spec.shift,
            frameshift_is_programmed=True,
            is_programmed_shift_intact=False,
            upstream_status=ORF_STATUS_NOT_EVALUABLE,
            downstream_status=ORF_STATUS_NOT_EVALUABLE,
            fusion_status=ORF_STATUS_NOT_EVALUABLE,
            slip_site_found=False,
            slip_site_seq="",
            slip_site_pos=None,
            upstream_protein="",
            downstream_protein="",
            fusion_protein="",
            fusion_dna="",
            notes="coordinates_out_of_bounds",
        )

    up_dna = dna[up_s:up_e]
    dn_dna = dna[dn_s:dn_e]

    up_intr = assess_intrinsic_orf(up_dna, require_start_codon=require_upstream_start, min_aa_len=1)
    dn_intr = assess_intrinsic_orf(dn_dna, require_start_codon=False, min_aa_len=1)

    explicit_end = slip_site_end_coord if slip_site_end_coord is not None else spec.slip_site_end_coord
    slip_found, slip_seq, slip_pos, pre_shift_end = _locate_slip_site(
        dna,
        up_s,
        up_e,
        dn_s,
        dn_e,
        shift=spec.shift,
        slippery_motifs=spec.slippery_motifs,
        explicit_slip_end=explicit_end,
    )

    if not slip_found or pre_shift_end is None:
        return ProgrammedFrameshiftResult(
            junction_name=spec.junction_name,
            shift=spec.shift,
            frameshift_is_programmed=True,
            is_programmed_shift_intact=False,
            upstream_status=up_intr.status,
            downstream_status=dn_intr.status,
            fusion_status="Slip_Site_Disrupted",
            slip_site_found=False,
            slip_site_seq=slip_seq,
            slip_site_pos=slip_pos,
            upstream_protein=up_intr.protein_to_stop,
            downstream_protein=dn_intr.protein_to_stop,
            fusion_protein="",
            fusion_dna="",
            notes=f"expected_slippery_motif_missing({','.join(spec.slippery_motifs)})",
        )

    post_shift_start = pre_shift_end + spec.shift
    if post_shift_start < 0 or post_shift_start >= dn_e:
        return ProgrammedFrameshiftResult(
            junction_name=spec.junction_name,
            shift=spec.shift,
            frameshift_is_programmed=True,
            is_programmed_shift_intact=False,
            upstream_status=up_intr.status,
            downstream_status=dn_intr.status,
            fusion_status=ORF_STATUS_NOT_EVALUABLE,
            slip_site_found=True,
            slip_site_seq=slip_seq,
            slip_site_pos=slip_pos,
            upstream_protein=up_intr.protein_to_stop,
            downstream_protein=dn_intr.protein_to_stop,
            fusion_protein="",
            fusion_dna="",
            notes="invalid_post_shift_coordinate",
        )

    pre_shift_dna = dna[up_s:pre_shift_end]
    post_shift_dna = dna[post_shift_start:dn_e]
    fusion_dna = pre_shift_dna + post_shift_dna

    fusion_intr = assess_intrinsic_orf(
        fusion_dna,
        require_start_codon=require_upstream_start,
        min_aa_len=1,
    )

    ref_eval: Optional[ORFEvaluation] = None
    if ref_seq is not None:
        ref_res = evaluate_programmed_frameshift(
            ref_seq,
            spec,
            upstream_range=up_rng,
            downstream_range=down_rng,
            slip_site_end_coord=explicit_end,
            strand=strand,
            ref_seq=None,
            require_upstream_start=require_upstream_start,
        )
        if ref_res.fusion_dna:
            ref_eval = evaluate_feature_orf(
                fusion_dna,
                ref_res.fusion_dna,
                feature_name=spec.junction_name,
                annotation_source="curated_gene_model",
                require_start_codon=require_upstream_start,
                min_aa_len=1,
            )

    is_intact = (
        slip_found
        and fusion_intr.status in TRANSLATION_COMPETENT_STATUSES
        and up_intr.status in TRANSLATION_COMPETENT_STATUSES
    )
    note_str = (
        f"programmed_{spec.shift}_shift_intact_at_{slip_seq}@{slip_pos}"
        if is_intact
        else f"programmed_{spec.shift}_shift_fusion_{fusion_intr.status}"
    )

    return ProgrammedFrameshiftResult(
        junction_name=spec.junction_name,
        shift=spec.shift,
        frameshift_is_programmed=True,
        is_programmed_shift_intact=is_intact,
        upstream_status=up_intr.status,
        downstream_status=dn_intr.status,
        fusion_status=fusion_intr.status,
        slip_site_found=slip_found,
        slip_site_seq=slip_seq,
        slip_site_pos=slip_pos,
        upstream_protein=up_intr.protein_to_stop,
        downstream_protein=dn_intr.protein_to_stop,
        fusion_protein=fusion_intr.protein_to_stop,
        fusion_dna=fusion_dna,
        ref_evaluation=ref_eval,
        notes=note_str,
    )


def evaluate_hml2_type1_pol_caveat(pol_status: str, env_status: str) -> Tuple[str, str]:
    """Enforce HML-2 Type-I (Delta292) positive-control caveat from ``orf_analysis.py``.

    A Type-I Delta292 provirus cannot produce complete native Pol. Its only positive
    translation state is an altered Pol-Env read-through when both truncated Pol and
    Env are translation-competent.
    """
    if pol_status in TRANSLATION_COMPETENT_STATUSES and env_status in TRANSLATION_COMPETENT_STATUSES:
        return ("altered_readthrough", "type1_delta292_env_readthrough")
    return ("not_compatible", "type1_delta292_env_readthrough")


# --- CLI entrypoint ---

def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Curated HERV and domesticated Metaviridae gene-model utilities.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_list = sub.add_parser("export-registry", help="Export curated gene-model registry to TSV.")
    p_list.add_argument("--output-tsv", required=True, help="Output TSV path.")
    p_list.add_argument("--element-class", choices=[ELEMENT_CLASS_HERV, ELEMENT_CLASS_METAVIRIDAE])

    p_splice = sub.add_parser("splice", help="Extract spliced CDS from a FASTA record and exon coords.")
    p_splice.add_argument("--fasta", required=True, help="Input FASTA (first record used).")
    p_splice.add_argument("--exons", required=True, help="Comma-separated 0-based start:end exons, e.g. 6450:6711,8410:8467")
    p_splice.add_argument("--strand", choices=["+", "-"], default="+")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    if args.command == "export-registry":
        models = list_gene_models(element_class=args.element_class)
        rows = [
            {
                "model_id": m.model_id,
                "gene_symbol": m.gene_symbol,
                "aliases": ";".join(m.aliases),
                "element_class": m.element_class,
                "retroviral_class": m.retroviral_class,
                "family": m.family,
                "subfamily": m.subfamily,
                "cytoband": m.cytoband,
                "features": ";".join(f"{f.feature_name}({f.expected_aa_len}aa)" for f in m.features),
                "is_spliced": str(m.is_spliced_model).lower(),
                "has_programmed_frameshift": str(m.has_programmed_frameshift()).lower(),
                "polymorphic_caveats": m.polymorphic_caveats,
                "notes": m.notes,
            }
            for m in models
        ]
        atomic_write_tsv(
            args.output_tsv,
            rows,
            (
                "model_id", "gene_symbol", "aliases", "element_class", "retroviral_class",
                "family", "subfamily", "cytoband", "features", "is_spliced",
                "has_programmed_frameshift", "polymorphic_caveats", "notes",
            ),
        )
        return 0

    if args.command == "splice":
        records = read_fasta(args.fasta)
        if not records:
            raise ValueError(f"Empty FASTA: {args.fasta}")
        exon_pairs: List[Tuple[int, int]] = []
        for token in args.exons.split(","):
            s_str, e_str = token.strip().split(":")
            exon_pairs.append((int(s_str), int(e_str)))
        res = extract_spliced_cds(records[0][1], exon_pairs, strand=args.strand)
        print(f">{records[0][0]}_spliced_aa_len={len(res.protein)}_canonical_splice={res.canonical_splice_sites_ok}")
        print(res.protein)
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
