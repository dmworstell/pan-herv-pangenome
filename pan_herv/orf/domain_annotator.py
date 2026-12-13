"""HMMER domain annotation parser/runner and nested-TE mosaic detector for pan_herv.

Pure Python 3.9+ standard library implementation with an optional subprocess wrapper
for external HMMER (``hmmscan`` / ``hmmsearch``) execution on cluster nodes.

Provides:
  * ``parse_domtblout`` and ``resolve_overlapping_hits`` for ``hmmscan`` and
    ``hmmsearch`` ``--domtblout`` tables (handling comment lines, multi-word
    descriptions, and overlapping domain resolution by best i-Evalue / bit score).
  * Curated Pfam / GyDB / gEVE HMM profile-to-feature dictionary spanning
    retroviral (``HERV_Retroviridae``) and *Metaviridae* (Ty3/gypsy) domains.
  * ``run_hmmer_scan`` subprocess wrapper that stages translated ORFs to a temp
    FASTA and fails cleanly with an informative error when HMMER is unavailable.
  * ``detect_nested_tes`` mosaic detector flagging Alu, LINE-1, SVA, and other
    nested mobile-element insertions inside ancient proviral loci.
"""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union

from pan_herv.orf.orf_caller import CalledORF, read_fasta, write_fasta
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    atomic_write_tsv,
)

DEFAULT_MAX_IEVALUE: float = 1e-5
DEFAULT_MAX_OVERLAP_FRAC: float = 0.30


# --- Curated HMM profile-to-feature dictionary (Pfam / GyDB / gEVE) ---

@dataclass(frozen=True)
class ProfileMapping:
    """Biological feature assignment for an HMM profile."""
    profile_name: str
    feature_name: str      # gag | capsid | pro | pol | env | rec | np9
    supergroup: str        # gag | pro | pol | env | accessory
    taxonomic_hint: str    # HERV_Retroviridae | LTR_Retrotransposon_Metaviridae | Shared_Retroid
    description: str = ""


CURATED_HMM_PROFILES: Dict[str, ProfileMapping] = {
    # gag / capsid
    "Gag_p10": ProfileMapping("Gag_p10", "gag", "gag", ELEMENT_CLASS_HERV, "Retroviral Gag p10 matrix/leader"),
    "Gag_p12": ProfileMapping("Gag_p12", "gag", "gag", ELEMENT_CLASS_HERV, "Retroviral Gag p12"),
    "Gag_p17": ProfileMapping("Gag_p17", "gag", "gag", ELEMENT_CLASS_HERV, "Retroviral Gag p17 matrix"),
    "Gag_p24": ProfileMapping("Gag_p24", "gag", "gag", ELEMENT_CLASS_HERV, "Retroviral Gag p24 capsid core"),
    "Gag_p30": ProfileMapping("Gag_p30", "gag", "gag", ELEMENT_CLASS_HERV, "Gammaretroviral Gag p30 core shell"),
    "Gag_MA": ProfileMapping("Gag_MA", "gag", "gag", ELEMENT_CLASS_HERV, "Retroviral Gag matrix"),
    "Retro_M": ProfileMapping("Retro_M", "gag", "gag", ELEMENT_CLASS_HERV, "Retroviral matrix protein"),
    "TLV_gag": ProfileMapping("TLV_gag", "gag", "gag", ELEMENT_CLASS_HERV, "HTLV/retroviral Gag core"),
    "zf-CCHC": ProfileMapping("zf-CCHC", "gag", "gag", "Shared_Retroid", "Nucleocapsid CCHC zinc knuckle"),
    "Retrotrans_gag": ProfileMapping(
        "Retrotrans_gag", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE,
        "Ty3/gypsy Metaviridae retrotransposon gag/capsid",
    ),
    "PNMA": ProfileMapping(
        "PNMA", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE,
        "Paraneoplastic Ma antigen (domesticated Metaviridae capsid)",
    ),
    "ARC_capsid": ProfileMapping(
        "ARC_capsid", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE,
        "Activity-regulated cytoskeleton-associated Ty3/gypsy capsid",
    ),
    "Arc": ProfileMapping(
        "Arc", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE,
        "Activity-regulated cytoskeleton-associated Metaviridae capsid (Pfam37)",
    ),
    "Arc_capsid_dom": ProfileMapping(
        "Arc_capsid_dom", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE,
        "Arc capsid domain (Pfam37)",
    ),
    "Arc_C": ProfileMapping("Arc_C", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE, "Arc C-terminal capsid domain"),
    "Arc_MA": ProfileMapping("Arc_MA", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE, "Arc matrix-like domain"),
    "Gypsy": ProfileMapping("Gypsy", "capsid", "gag", ELEMENT_CLASS_METAVIRIDAE, "Ty3/gypsy Metaviridae protein domain"),
    "Gag_spuma_N": ProfileMapping("Gag_spuma_N", "gag", "gag", ELEMENT_CLASS_HERV, "Spumaretroviral Gag N-terminal"),
    "Gag_spuma_C": ProfileMapping("Gag_spuma_C", "gag", "gag", ELEMENT_CLASS_HERV, "Spumaretroviral Gag C-terminal"),
    "Gag_FV_central": ProfileMapping("Gag_FV_central", "gag", "gag", ELEMENT_CLASS_HERV, "Foamy/spumaretroviral Gag central"),
    # pro (protease & dUTPase)
    "RVP": ProfileMapping("RVP", "pro", "pro", "Shared_Retroid", "Retroviral aspartyl protease"),
    "RVP_2": ProfileMapping("RVP_2", "pro", "pro", "Shared_Retroid", "Retroviral/retrotransposon aspartyl protease"),
    "Peptidase_A2": ProfileMapping("Peptidase_A2", "pro", "pro", "Shared_Retroid", "MEROPS A2 retropepsin"),
    "Asp_protease": ProfileMapping("Asp_protease", "pro", "pro", "Shared_Retroid", "Aspartyl protease"),
    "Spuma_A9PTase": ProfileMapping("Spuma_A9PTase", "pro", "pro", ELEMENT_CLASS_HERV, "Spumaretroviral protease"),
    "dUTPase": ProfileMapping("dUTPase", "pro", "pro", ELEMENT_CLASS_HERV, "Betaretroviral/Class-II Pro dUTPase"),
    # pol (reverse transcriptase, RNase H, integrase)
    "RVT_1": ProfileMapping("RVT_1", "pol", "pol", "Shared_Retroid", "Reverse transcriptase (RNA-dependent DNA polymerase)"),
    "RVT_2": ProfileMapping("RVT_2", "pol", "pol", "Shared_Retroid", "Reverse transcriptase family 2"),
    "RVT_3": ProfileMapping("RVT_3", "pol", "pol", "Shared_Retroid", "Reverse transcriptase family 3"),
    "RVT_N": ProfileMapping("RVT_N", "pol", "pol", "Shared_Retroid", "Reverse transcriptase N-terminal"),
    "RVT_connect": ProfileMapping("RVT_connect", "pol", "pol", "Shared_Retroid", "Reverse transcriptase connection domain"),
    "RVT_thumb": ProfileMapping("RVT_thumb", "pol", "pol", "Shared_Retroid", "Reverse transcriptase thumb domain"),
    "RNase_H": ProfileMapping("RNase_H", "pol", "pol", "Shared_Retroid", "Ribonuclease H domain"),
    "rve": ProfileMapping("rve", "pol", "pol", "Shared_Retroid", "Integrase core domain"),
    "Integrase_DNA": ProfileMapping("Integrase_DNA", "pol", "pol", "Shared_Retroid", "Integrase DNA-binding domain"),
    "Integrase_Zn": ProfileMapping("Integrase_Zn", "pol", "pol", "Shared_Retroid", "Integrase zinc-binding domain"),
    "Integrase_H2C2": ProfileMapping("Integrase_H2C2", "pol", "pol", "Shared_Retroid", "Integrase H2C2 zinc finger"),
    "IN_DBD_C": ProfileMapping("IN_DBD_C", "pol", "pol", "Shared_Retroid", "Integrase C-terminal DNA-binding domain"),
    # env (envelope / syncytin / transmembrane)
    "TLV_coat": ProfileMapping("TLV_coat", "env", "env", ELEMENT_CLASS_HERV, "Retroviral envelope transmembrane coat (TM)"),
    "Herv_env": ProfileMapping("Herv_env", "env", "env", ELEMENT_CLASS_HERV, "HERV envelope glycoprotein"),
    "HERV-K_env_2": ProfileMapping("HERV-K_env_2", "env", "env", ELEMENT_CLASS_HERV, "HERV-K envelope surface/TM domain (Pfam37)"),
    "Foamy_virus_ENV": ProfileMapping("Foamy_virus_ENV", "env", "env", ELEMENT_CLASS_HERV, "Spumaretroviral envelope glycoprotein"),
    "Env_gp70": ProfileMapping("Env_gp70", "env", "env", ELEMENT_CLASS_HERV, "Retroviral surface envelope gp70 (SU)"),
    "Syncytin": ProfileMapping("Syncytin", "env", "env", ELEMENT_CLASS_HERV, "Syncytin fusogenic retroviral envelope"),
    "GP41": ProfileMapping("GP41", "env", "env", ELEMENT_CLASS_HERV, "Retroviral transmembrane envelope GP41"),
    # accessory spliced viral proteins
    "HML2_Rec": ProfileMapping("HML2_Rec", "rec", "accessory", ELEMENT_CLASS_HERV, "HERV-K (HML-2) Type-II Rec nuclear export factor"),
    "HERV-K_REC": ProfileMapping("HERV-K_REC", "rec", "accessory", ELEMENT_CLASS_HERV, "HERV-K Rec nuclear export factor (Pfam37)"),
    "HML2_Np9": ProfileMapping("HML2_Np9", "np9", "accessory", ELEMENT_CLASS_HERV, "HERV-K (HML-2) Type-I Np9 accessory protein"),
    "HML6_Rec": ProfileMapping("HML6_Rec", "rec", "accessory", ELEMENT_CLASS_HERV, "HERV-K (HML-6) Rec accessory protein"),
    # Non-LTR LINE-1 (ORF1p RNA chaperone + ORF2p Endonuclease & Reverse Transcriptase) & retrotransposon domains
    "Transposase_22": ProfileMapping(
        "Transposase_22", "orf1p", "orf1p", ELEMENT_CLASS_LINE1,
        "LINE-1 ORF1p RNA-binding / nucleic-acid chaperone domain (also in L1TD1)",
    ),
    "Exo_endo_phos": ProfileMapping(
        "Exo_endo_phos", "orf2p_en", "orf2p", ELEMENT_CLASS_LINE1,
        "LINE-1 ORF2p apurinic/apyrimidinic endonuclease domain",
    ),
    "Exo_endo_phos_2": ProfileMapping(
        "Exo_endo_phos_2", "orf2p_en", "orf2p", ELEMENT_CLASS_LINE1,
        "LINE-1/non-LTR endonuclease-reverse transcriptase domain",
    ),
    "Exo_endo_phos_3": ProfileMapping(
        "Exo_endo_phos_3", "orf2p_en", "orf2p", ELEMENT_CLASS_LINE1,
        "Endonuclease/exonuclease/phosphatase domain",
    ),
    "Exo_endo_phos2": ProfileMapping(
        "Exo_endo_phos2", "orf2p_en", "orf2p", ELEMENT_CLASS_LINE1,
        "Endonuclease/exonuclease/phosphatase family 2",
    ),
    "zf-RVT": ProfileMapping(
        "zf-RVT", "pol", "pol", "Shared_Retroid",
        "Zinc-binding domain in reverse transcriptase (LINE/retroelement)",
    ),
    "RT_RNaseH": ProfileMapping(
        "RT_RNaseH", "pol", "pol", "Shared_Retroid",
        "RNase H-like domain in reverse transcriptase",
    ),
    "RT_RNaseH_2": ProfileMapping(
        "RT_RNaseH_2", "pol", "pol", "Shared_Retroid",
        "RNase H-like domain 2 in reverse transcriptase",
    ),
    "Peptidase_A17": ProfileMapping(
        "Peptidase_A17", "pro", "pro", "Shared_Retroid",
        "Pao/BEL retrotransposon peptidase",
    ),
    "Peptidase_A2_2": ProfileMapping(
        "Peptidase_A2_2", "pro", "pro", "Shared_Retroid",
        "Retrotransposon aspartyl peptidase",
    ),
}

# Flat profile -> canonical feature mapping for direct dictionary lookups.
HMM_PROFILE_TO_FEATURE: Dict[str, str] = {
    name: mapping.feature_name for name, mapping in CURATED_HMM_PROFILES.items()
}

# Case-insensitive index for resilient profile-name matching.
_HMM_LOWER_INDEX: Dict[str, ProfileMapping] = {
    name.lower(): mapping for name, mapping in CURATED_HMM_PROFILES.items()
}

# Common Pfam accession prefix fallback (version suffix stripped).
PFAM_ACCESSION_TO_PROFILE: Dict[str, str] = {
    "PF00607": "Gag_p24",
    "PF02093": "Gag_p30",
    "PF00540": "Gag_p17",
    "PF02337": "Gag_p10",
    "PF01140": "Gag_MA",
    "PF00098": "zf-CCHC",
    "PF03732": "Retrotrans_gag",
    "PF00077": "RVP",
    "PF08284": "RVP_2",
    "PF00692": "dUTPase",
    "PF00078": "RVT_1",
    "PF07727": "RVT_2",
    "PF13456": "RVT_3",
    "PF00075": "RNase_H",
    "PF00665": "rve",
    "PF00552": "IN_DBD_C",
    "PF00429": "TLV_coat",
    "PF00517": "GP41",
    "PF02994": "Transposase_22",
    "PF03372": "Exo_endo_phos",
    "PF14529": "Exo_endo_phos_2",
    "PF13966": "zf-RVT",
    "PF17917": "RT_RNaseH",
    "PF17919": "RT_RNaseH_2",
    "PF05380": "Peptidase_A17",
    "PF12382": "Peptidase_A2_2",
}


def classify_domain(
    profile_name: str,
    profile_accession: str = "",
) -> Optional[ProfileMapping]:
    """Resolve an HMM profile name or Pfam accession to a curated ``ProfileMapping``."""
    raw_name = (profile_name or "").strip()
    if raw_name in CURATED_HMM_PROFILES:
        return CURATED_HMM_PROFILES[raw_name]
    lower = raw_name.lower()
    if lower in _HMM_LOWER_INDEX:
        return _HMM_LOWER_INDEX[lower]

    # Try Pfam accession prefix (e.g. PF00078.27 -> PF00078)
    acc = (profile_accession or "").strip().split(".")[0].upper()
    if acc in PFAM_ACCESSION_TO_PROFILE:
        return CURATED_HMM_PROFILES[PFAM_ACCESSION_TO_PROFILE[acc]]

    # Prefix fallback for variant suffixes like PNMA_N, Syncytin_1, HML2_Rec_v2
    for key_lower, mapping in _HMM_LOWER_INDEX.items():
        if lower.startswith(key_lower + "_") or lower.startswith(key_lower + "-"):
            return mapping
    return None


# --- HMMER --domtblout parsing and overlap resolution ---

@dataclass(frozen=True)
class DomainHit:
    """One domain alignment row parsed from HMMER ``--domtblout``."""
    orf_id: str
    profile_name: str
    profile_accession: str
    orf_len: int
    profile_len: int
    full_evalue: float
    full_score: float
    domain_num: int
    domain_total: int
    c_evalue: float
    i_evalue: float
    domain_score: float
    hmm_from: int
    hmm_to: int
    ali_from: int          # 1-based inclusive start on ORF protein
    ali_to: int            # 1-based inclusive end on ORF protein
    env_from: int
    env_to: int
    accuracy: float
    description: str
    feature_name: str      # mapped retroviral/Metaviridae feature, or "unknown"
    supergroup: str        # gag | pro | pol | env | accessory | unknown
    taxonomic_hint: str    # HERV_Retroviridae | LTR_Retrotransposon_Metaviridae | Shared_Retroid | Unknown


def parse_domtblout(
    source: Union[Path, str, Iterable[str]],
    *,
    program: str = "auto",
    max_ievalue: Optional[float] = None,
    min_score: Optional[float] = None,
    curated_only: bool = False,
) -> List[DomainHit]:
    """Parse an HMMER ``hmmscan`` or ``hmmsearch`` ``--domtblout`` file or line iterable.

    Parameters
    ----------
    source:
        Path to a ``--domtblout`` file, or an already-opened iterable of lines.
    program:
        ``"hmmscan"`` (target=HMM profile, query=ORF sequence),
        ``"hmmsearch"`` (target=ORF sequence, query=HMM profile), or
        ``"auto"`` (detects from ``# Program:`` footer/header, defaulting to ``"hmmscan"``).
    max_ievalue:
        Optional upper filter on independent E-value (``i-Evalue``).
    min_score:
        Optional lower filter on domain bit score.
    curated_only:
        If True, retain only hits mapping to ``CURATED_HMM_PROFILES``.
    """
    if program not in {"auto", "hmmscan", "hmmsearch"}:
        raise ValueError(f"program must be 'auto', 'hmmscan', or 'hmmsearch'; got {program}")

    if isinstance(source, (Path, str)):
        with Path(source).open("r", encoding="utf-8") as handle:
            lines = handle.readlines()
    else:
        lines = list(source)

    detected_program = program
    if detected_program == "auto":
        detected_program = "hmmscan"
        for line in lines:
            if line.startswith("#") and "Program:" in line:
                lower = line.lower()
                if "hmmsearch" in lower:
                    detected_program = "hmmsearch"
                    break
                if "hmmscan" in lower:
                    detected_program = "hmmscan"
                    break

    hits: List[DomainHit] = []
    for raw_line in lines:
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 22)
        if len(parts) < 22:
            continue
        try:
            target_name = parts[0]
            target_acc = parts[1]
            tlen = int(parts[2])
            query_name = parts[3]
            query_acc = parts[4]
            qlen = int(parts[5])
            full_evalue = float(parts[6])
            full_score = float(parts[7])
            # parts[8] is full-seq bias
            domain_num = int(parts[9])
            domain_total = int(parts[10])
            c_evalue = float(parts[11])
            i_evalue = float(parts[12])
            domain_score = float(parts[13])
            # parts[14] is domain bias
            hmm_from = int(parts[15])
            hmm_to = int(parts[16])
            ali_from = int(parts[17])
            ali_to = int(parts[18])
            env_from = int(parts[19])
            env_to = int(parts[20])
            accuracy = float(parts[21])
            description = parts[22].strip() if len(parts) > 22 else ""
        except ValueError:
            continue

        if max_ievalue is not None and i_evalue > max_ievalue:
            continue
        if min_score is not None and domain_score < min_score:
            continue

        if detected_program == "hmmscan":
            profile_name, profile_acc, profile_len = target_name, target_acc, tlen
            orf_id, orf_len = query_name, qlen
        else:  # hmmsearch
            orf_id, orf_len = target_name, tlen
            profile_name, profile_acc, profile_len = query_name, query_acc, qlen

        mapping = classify_domain(profile_name, profile_acc)
        if curated_only and mapping is None:
            continue

        hits.append(
            DomainHit(
                orf_id=orf_id,
                profile_name=profile_name,
                profile_accession=profile_acc,
                orf_len=orf_len,
                profile_len=profile_len,
                full_evalue=full_evalue,
                full_score=full_score,
                domain_num=domain_num,
                domain_total=domain_total,
                c_evalue=c_evalue,
                i_evalue=i_evalue,
                domain_score=domain_score,
                hmm_from=hmm_from,
                hmm_to=hmm_to,
                ali_from=ali_from,
                ali_to=ali_to,
                env_from=env_from,
                env_to=env_to,
                accuracy=accuracy,
                description=description,
                feature_name=mapping.feature_name if mapping else "unknown",
                supergroup=mapping.supergroup if mapping else "unknown",
                taxonomic_hint=mapping.taxonomic_hint if mapping else "Unknown",
            )
        )
    return hits


def _interval_overlap_frac(a_start: int, a_end: int, b_start: int, b_end: int) -> float:
    """Overlap fraction normalized to the shorter 1-based inclusive interval."""
    ov = min(a_end, b_end) - max(a_start, b_start) + 1
    if ov <= 0:
        return 0.0
    len_a = max(1, a_end - a_start + 1)
    len_b = max(1, b_end - b_start + 1)
    return ov / float(min(len_a, len_b))


def resolve_overlapping_hits(
    hits: Sequence[DomainHit],
    *,
    max_ievalue: float = DEFAULT_MAX_IEVALUE,
    min_score: float = 0.0,
    max_overlap_frac: float = DEFAULT_MAX_OVERLAP_FRAC,
) -> Dict[str, List[DomainHit]]:
    """Resolve overlapping domain hits per ORF by best i-Evalue then highest bit score.

    Non-overlapping multi-domain architectures (such as ``RVT_1`` + ``RNase_H`` +
    ``rve`` across a ``pol`` ORF) are retained in N-to-C coordinate order.
    """
    by_orf: Dict[str, List[DomainHit]] = {}
    for hit in hits:
        if hit.i_evalue > max_ievalue or hit.domain_score < min_score:
            continue
        by_orf.setdefault(hit.orf_id, []).append(hit)

    resolved: Dict[str, List[DomainHit]] = {}
    for orf_id, orf_hits in by_orf.items():
        ranked = sorted(
            orf_hits,
            key=lambda h: (h.i_evalue, -h.domain_score, -(h.ali_to - h.ali_from), h.profile_name),
        )
        kept: List[DomainHit] = []
        for candidate in ranked:
            overlaps_existing = any(
                _interval_overlap_frac(candidate.ali_from, candidate.ali_to, prev.ali_from, prev.ali_to)
                > max_overlap_frac
                for prev in kept
            )
            if not overlaps_existing:
                kept.append(candidate)
        # Return resolved domains ordered along the polypeptide from N- to C-terminus.
        kept.sort(key=lambda h: (h.ali_from, h.ali_to, h.i_evalue))
        resolved[orf_id] = kept
    return resolved


@dataclass(frozen=True)
class ORFDomainSummary:
    """Collapsed domain annotation summary for one ORF."""
    orf_id: str
    primary_feature: str         # gag | capsid | pro | pol | env | rec | np9 | orf1p | orf2p | unknown
    supergroups: Tuple[str, ...]
    domain_hits_str: str         # semicolon-separated profile names in N->C order
    best_profile: str
    best_ievalue: str            # scientific-notation string or "NA"
    taxonomic_hint: str
    n_domains: int
    domain_coords_str: str = ""  # semicolon-separated profile:ali_from-ali_to in N->C order


def summarize_orf_domains(resolved_hits: Mapping[str, Sequence[DomainHit]]) -> Dict[str, ORFDomainSummary]:
    """Summarize resolved domain hits per ORF for ``ORF_RECORD_COLUMNS`` reporting."""
    summaries: Dict[str, ORFDomainSummary] = {}
    for orf_id, hits in resolved_hits.items():
        if not hits:
            summaries[orf_id] = ORFDomainSummary(
                orf_id=orf_id,
                primary_feature="unknown",
                supergroups=(),
                domain_hits_str="",
                best_profile="",
                best_ievalue="NA",
                taxonomic_hint="Unknown",
                n_domains=0,
            )
            continue

        best = min(hits, key=lambda h: (h.i_evalue, -h.domain_score))
        # Prefer curated hits over unknown hits for primary feature assignment.
        curated_hits = [h for h in hits if h.feature_name != "unknown"]
        if curated_hits:
            best_curated = min(curated_hits, key=lambda h: (h.i_evalue, -h.domain_score))
            primary_feature = best_curated.feature_name
            tax_hint = best_curated.taxonomic_hint
            # Promote full-length LINE-1 ORF2p carrying both Endonuclease and RT domains
            hit_feats = {h.feature_name for h in curated_hits}
            if "orf2p_en" in hit_feats and "pol" in hit_feats:
                primary_feature = "orf2p"
                tax_hint = ELEMENT_CLASS_LINE1
        else:
            primary_feature = "unknown"
            tax_hint = "Unknown"

        ordered_groups: List[str] = []
        for h in hits:
            if h.supergroup != "unknown" and h.supergroup not in ordered_groups:
                ordered_groups.append(h.supergroup)

        summaries[orf_id] = ORFDomainSummary(
            orf_id=orf_id,
            primary_feature=primary_feature,
            supergroups=tuple(ordered_groups),
            domain_hits_str=";".join(h.profile_name for h in hits),
            best_profile=best.profile_name,
            best_ievalue=f"{best.i_evalue:.2e}",
            taxonomic_hint=tax_hint,
            n_domains=len(hits),
            domain_coords_str=";".join(f"{h.profile_name}:{h.ali_from}-{h.ali_to}" for h in hits),
        )
    return summaries


def run_hmmer_scan(
    orfs: Union[Sequence[CalledORF], Mapping[str, str], Path, str],
    hmm_db: Path | str,
    *,
    program: str = "hmmscan",
    hmmer_bin: Optional[str] = None,
    threads: int = 1,
    max_ievalue: float = DEFAULT_MAX_IEVALUE,
    min_score: float = 0.0,
    keep_domtblout: Optional[Path | str] = None,
) -> Dict[str, List[DomainHit]]:
    """Run ``hmmscan`` or ``hmmsearch`` on translated ORFs and return resolved domain hits.

    Fails cleanly with an informative ``FileNotFoundError`` if HMMER is not installed
    or ``hmm_db`` does not exist.
    """
    if program not in {"hmmscan", "hmmsearch"}:
        raise ValueError(f"program must be 'hmmscan' or 'hmmsearch'; got {program}")

    binary_name = hmmer_bin or program
    resolved_bin = shutil.which(binary_name)
    if resolved_bin is None:
        raise FileNotFoundError(
            f"HMMER executable '{binary_name}' was not found on PATH. "
            "Install HMMER3 (e.g. `module load hmmer` or `conda install hmmer`) "
            "or parse pre-computed --domtblout files with parse_domtblout()."
        )

    db_path = Path(hmm_db)
    if not db_path.exists():
        raise FileNotFoundError(f"HMM database path does not exist: {db_path}")

    with tempfile.TemporaryDirectory(prefix="pan_herv_hmmer_") as tmp_dir:
        tmp_root = Path(tmp_dir)
        dedup_map: Optional[Dict[str, List[str]]] = None
        total_seq_count = 0

        if isinstance(orfs, (Path, str)):
            in_fasta = Path(orfs)
            if not in_fasta.exists():
                raise FileNotFoundError(f"Input ORF FASTA does not exist: {in_fasta}")
            raw_records = [(hdr.split()[0], seq.strip().upper()) for hdr, seq in read_fasta(in_fasta) if seq.strip()]
        elif isinstance(orfs, Mapping):
            raw_records = [(str(k).split()[0], str(v).strip().upper()) for k, v in orfs.items() if str(v).strip()]
        else:
            raw_records = [(orf.orf_id.split()[0], orf.protein_seq.strip().upper()) for orf in orfs if orf.protein_seq.strip()]

        if not raw_records:
            return {}
        total_seq_count = len(raw_records)

        if keep_domtblout is None:
            # Deduplicate identical protein sequences across haplotypes for 20-50x HMMER speedup,
            # while passing -Z total_seq_count to hmmsearch so E-values remain identical.
            seq_to_ids: Dict[str, List[str]] = {}
            for oid, seq in raw_records:
                seq_to_ids.setdefault(seq, []).append(oid)
            if len(seq_to_ids) < total_seq_count:
                seq_fasta = tmp_root / "unique_orfs.faa"
                dedup_map = {}
                unique_records: List[Tuple[str, str]] = []
                for idx_u, (seq, ids) in enumerate(seq_to_ids.items()):
                    rep_id = f"u_{idx_u}"
                    dedup_map[rep_id] = ids
                    unique_records.append((rep_id, seq))
                write_fasta(seq_fasta, unique_records)
            else:
                seq_fasta = Path(orfs) if isinstance(orfs, (Path, str)) else (tmp_root / "candidate_orfs.faa")
                if not isinstance(orfs, (Path, str)):
                    write_fasta(seq_fasta, raw_records)
        else:
            seq_fasta = Path(orfs) if isinstance(orfs, (Path, str)) else (tmp_root / "candidate_orfs.faa")
            if not isinstance(orfs, (Path, str)):
                write_fasta(seq_fasta, raw_records)

        domtbl_path = Path(keep_domtblout) if keep_domtblout else (tmp_root / "hmmer.domtblout")
        domtbl_path.parent.mkdir(parents=True, exist_ok=True)

        cmd = [
            resolved_bin,
            "--cpu", str(threads),
        ]
        if dedup_map is not None and program == "hmmsearch":
            cmd.extend(["-Z", str(total_seq_count)])
        cmd.extend([
            "--domtblout", str(domtbl_path),
            "--noali",
            str(db_path),
            str(seq_fasta),
        ])
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"{binary_name} exited with status {proc.returncode}: {proc.stderr.strip()}"
            )

        raw_hits = parse_domtblout(domtbl_path, program=program)
        resolved = resolve_overlapping_hits(raw_hits, max_ievalue=max_ievalue, min_score=min_score)
        if dedup_map is None:
            return resolved
        expanded: Dict[str, List[DomainHit]] = {}
        for rep_id, hit_list in resolved.items():
            for orig_id in dedup_map.get(rep_id, (rep_id,)):
                expanded[orig_id] = [replace(h, orf_id=orig_id) for h in hit_list]
        return expanded


# --- Nested-TE mosaic detector (Alu / LINE-1 / SVA / DNA transposons inside loci) ---

NESTED_TE_CLASS_PREFIXES: Tuple[str, ...] = (
    "SINE",
    "LINE",
    "RETROPOSON",
    "DNA",
    "RC",
)

NESTED_TE_NAME_PREFIXES: Tuple[str, ...] = (
    "ALU",
    "L1",
    "LINE1",
    "SVA",
    "MIR",
    "FLAM",
    "FRAM",
    "L2",
    "MER",
    "CHARLIE",
    "TIGGER",
    "MARINER",
)


@dataclass(frozen=True)
class TEInterval:
    """One RepeatMasker or TE annotation interval (0-based half-open)."""
    chrom: str
    start: int
    end: int
    te_name: str
    te_class_family: str = ""
    strand: str = "."
    div_pct: Optional[float] = None

    @property
    def length(self) -> int:
        return max(0, self.end - self.start)


@dataclass(frozen=True)
class NestedTEResult:
    """Summary of nested mobile-element insertions detected inside a locus span."""
    nested_te_detected: bool
    nested_te_summary: str
    nested_intervals: Tuple[TEInterval, ...]
    total_nested_bp: int
    nested_fraction: float


def parse_repeatmasker_out(path: Path | str) -> List[TEInterval]:
    """Parse a standard RepeatMasker ``.out`` file into 0-based half-open ``TEInterval``s."""
    intervals: List[TEInterval] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) < 11:
                continue
            # Header lines start with 'SW' or 'score'
            if not parts[0].isdigit():
                continue
            try:
                div_pct = float(parts[1])
                chrom = parts[4]
                # RepeatMasker .out uses 1-based inclusive coordinates -> 0-based half-open
                start = max(0, int(parts[5]) - 1)
                end = int(parts[6])
                strand = "-" if parts[8] == "C" else "+"
                te_name = parts[9]
                te_class_family = parts[10]
            except ValueError:
                continue
            if end > start:
                intervals.append(
                    TEInterval(
                        chrom=chrom,
                        start=start,
                        end=end,
                        te_name=te_name,
                        te_class_family=te_class_family,
                        strand=strand,
                        div_pct=div_pct,
                    )
                )
    return intervals


def parse_te_bed(path: Path | str) -> List[TEInterval]:
    """Parse a 4-to-6 column BED/TSV of TE annotations (0-based half-open).

    Expected columns: ``chrom, start, end, te_name[, te_class_family[, strand]]``.
    """
    intervals: List[TEInterval] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                parts = line.split()
            if len(parts) < 4:
                continue
            if parts[1].lower() == "start":
                continue
            try:
                chrom = parts[0]
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue
            te_name = parts[3]
            te_class_family = parts[4] if len(parts) > 4 else ""
            strand = parts[5] if len(parts) > 5 and parts[5] in {"+", "-", "."} else "."
            if end > start:
                intervals.append(
                    TEInterval(
                        chrom=chrom,
                        start=start,
                        end=end,
                        te_name=te_name,
                        te_class_family=te_class_family,
                        strand=strand,
                    )
                )
    return intervals


def _is_nested_mosaic_te(
    te: TEInterval,
    own_names_upper: Set[str],
    *,
    flag_foreign_ltr: bool = False,
) -> bool:
    """Return True if ``te`` represents an exogenous nested TE insertion (Alu/LINE-1/SVA/etc.)."""
    name_up = (te.te_name or "").upper()
    cls_up = (te.te_class_family or "").upper()

    # Never flag the locus's own LTR or internal RepeatMasker subfamilies.
    if name_up in own_names_upper:
        return False

    # Flag SINE/Alu, LINE/L1, Retroposon/SVA, DNA transposons, RC/Helitron.
    if any(cls_up.startswith(prefix) for prefix in NESTED_TE_CLASS_PREFIXES):
        return True
    if not cls_up and any(name_up.startswith(prefix) for prefix in NESTED_TE_NAME_PREFIXES):
        return True

    # Optionally flag an unrelated LTR/ERV element nested strictly inside another provirus.
    if flag_foreign_ltr and cls_up.startswith("LTR") and own_names_upper:
        return True
    return False


def detect_nested_tes(
    locus_start: int,
    locus_end: int,
    te_intervals: Sequence[TEInterval],
    *,
    locus_chrom: Optional[str] = None,
    own_rmsk_names: Iterable[str] = (),
    min_overlap_bp: int = 50,
    edge_margin_bp: int = 10,
    flag_foreign_ltr: bool = False,
) -> NestedTEResult:
    """Detect nested TE mosaicism (e.g. Alu/LINE-1/SVA insertions) inside a locus span.

    Parameters
    ----------
    locus_start, locus_end:
        0-based half-open coordinates of the locus (genomic or locus-relative).
    te_intervals:
        RepeatMasker / TE intervals to test against the locus span.
    locus_chrom:
        If provided, only intervals on ``locus_chrom`` are checked.
    own_rmsk_names:
        Semicolon-delimited strings or individual RepeatMasker names belonging to
        the locus itself (excluded so self-annotations are never flagged).
    min_overlap_bp:
        Minimum overlap length inside the locus to flag a nested insertion.
    edge_margin_bp:
        Requires the TE overlap to penetrate at least ``edge_margin_bp`` into the
        locus interior (avoids flagging flanking TEs grazing the boundary).
    """
    locus_len = max(0, locus_end - locus_start)
    if locus_len == 0:
        return NestedTEResult(False, "", (), 0, 0.0)

    own_upper: Set[str] = set()
    for raw in own_rmsk_names:
        for token in str(raw or "").split(";"):
            tok = token.strip().upper()
            if tok:
                own_upper.add(tok)

    nested: List[Tuple[int, TEInterval]] = []
    merged_spans: List[Tuple[int, int]] = []

    for te in te_intervals:
        if locus_chrom is not None and te.chrom != locus_chrom:
            continue
        ov_start = max(locus_start, te.start)
        ov_end = min(locus_end, te.end)
        ov_bp = ov_end - ov_start
        if ov_bp < min_overlap_bp:
            continue
        # Ensure penetration beyond flanking boundary grazing.
        if ov_end <= locus_start + edge_margin_bp or ov_start >= locus_end - edge_margin_bp:
            continue
        if not _is_nested_mosaic_te(te, own_upper, flag_foreign_ltr=flag_foreign_ltr):
            continue
        nested.append((ov_bp, te))
        merged_spans.append((ov_start, ov_end))

    if not nested:
        return NestedTEResult(False, "", (), 0, 0.0)

    # Compute non-overlapping total nested bases.
    merged_spans.sort()
    total_bp = 0
    cur_s, cur_e = merged_spans[0]
    for s, e in merged_spans[1:]:
        if s <= cur_e:
            cur_e = max(cur_e, e)
        else:
            total_bp += cur_e - cur_s
            cur_s, cur_e = s, e
    total_bp += cur_e - cur_s

    nested.sort(key=lambda pair: (pair[1].start, pair[1].end, pair[1].te_name))
    summary_parts: List[str] = []
    for ov_bp, te in nested:
        label = f"{te.te_class_family}:{te.te_name}" if te.te_class_family else te.te_name
        summary_parts.append(f"{label}({ov_bp}bp)")

    return NestedTEResult(
        nested_te_detected=True,
        nested_te_summary=";".join(summary_parts),
        nested_intervals=tuple(te for _, te in nested),
        total_nested_bp=total_bp,
        nested_fraction=min(1.0, total_bp / float(locus_len)),
    )


# --- CLI entrypoint ---

def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Parse HMMER --domtblout tables or run HMMER/nested-TE annotation.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_parse = sub.add_parser("parse-domtblout", help="Parse and resolve HMMER --domtblout hits.")
    p_parse.add_argument("--domtblout", required=True, help="HMMER --domtblout path.")
    p_parse.add_argument("--program", choices=["auto", "hmmscan", "hmmsearch"], default="auto")
    p_parse.add_argument("--max-ievalue", type=float, default=DEFAULT_MAX_IEVALUE)
    p_parse.add_argument("--min-score", type=float, default=0.0)
    p_parse.add_argument("--output-tsv", required=True, help="Output resolved summary TSV.")

    p_scan = sub.add_parser("run-hmmer", help="Run hmmscan/hmmsearch on an ORF protein FASTA.")
    p_scan.add_argument("--orf-faa", required=True, help="Input protein FASTA.")
    p_scan.add_argument("--hmm-db", required=True, help="HMMER database path.")
    p_scan.add_argument("--program", choices=["hmmscan", "hmmsearch"], default="hmmscan")
    p_scan.add_argument("--threads", type=int, default=1)
    p_scan.add_argument("--max-ievalue", type=float, default=DEFAULT_MAX_IEVALUE)
    p_scan.add_argument("--output-tsv", required=True, help="Output resolved summary TSV.")

    p_te = sub.add_parser("detect-nested-tes", help="Check loci against RepeatMasker/TE BED intervals.")
    p_te.add_argument("--loci-tsv", required=True, help="Locus TSV with locus_id, chrom, start, end.")
    p_te.add_argument("--te-file", required=True, help="RepeatMasker .out or BED file.")
    p_te.add_argument("--te-format", choices=["rmsk_out", "bed"], default="bed")
    p_te.add_argument("--min-overlap-bp", type=int, default=50)
    p_te.add_argument("--output-tsv", required=True, help="Output nested-TE report TSV.")
    return parser


def _write_summary_tsv(summaries: Mapping[str, ORFDomainSummary], output_tsv: Path | str) -> int:
    fieldnames = (
        "orf_id", "primary_feature", "supergroups", "domain_hits",
        "best_profile", "best_ievalue", "taxonomic_hint", "n_domains", "domain_coords",
    )
    rows = [
        {
            "orf_id": s.orf_id,
            "primary_feature": s.primary_feature,
            "supergroups": ";".join(s.supergroups),
            "domain_hits": s.domain_hits_str,
            "best_profile": s.best_profile,
            "best_ievalue": s.best_ievalue,
            "taxonomic_hint": s.taxonomic_hint,
            "n_domains": s.n_domains,
            "domain_coords": s.domain_coords_str,
        }
        for _, s in sorted(summaries.items())
    ]
    return atomic_write_tsv(output_tsv, rows, fieldnames)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    if args.command == "parse-domtblout":
        hits = parse_domtblout(args.domtblout, program=args.program)
        resolved = resolve_overlapping_hits(
            hits, max_ievalue=args.max_ievalue, min_score=args.min_score,
        )
        summaries = summarize_orf_domains(resolved)
        _write_summary_tsv(summaries, args.output_tsv)
        return 0

    if args.command == "run-hmmer":
        resolved = run_hmmer_scan(
            Path(args.orf_faa),
            Path(args.hmm_db),
            program=args.program,
            threads=args.threads,
            max_ievalue=args.max_ievalue,
        )
        summaries = summarize_orf_domains(resolved)
        _write_summary_tsv(summaries, args.output_tsv)
        return 0

    if args.command == "detect-nested-tes":
        te_intervals = (
            parse_repeatmasker_out(args.te_file)
            if args.te_format == "rmsk_out"
            else parse_te_bed(args.te_file)
        )
        out_rows: List[Dict[str, object]] = []
        with Path(args.loci_tsv).open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                own_names = [row.get("ltr_rmsk_names", ""), row.get("int_rmsk_names", "")]
                res = detect_nested_tes(
                    int(row["start"]),
                    int(row["end"]),
                    te_intervals,
                    locus_chrom=row.get("chrom") or None,
                    own_rmsk_names=own_names,
                    min_overlap_bp=args.min_overlap_bp,
                )
                out_rows.append({
                    "locus_id": row["locus_id"],
                    "nested_te_detected": str(res.nested_te_detected).lower(),
                    "nested_te_summary": res.nested_te_summary,
                    "total_nested_bp": res.total_nested_bp,
                    "nested_fraction": f"{res.nested_fraction:.4f}",
                })
        atomic_write_tsv(
            args.output_tsv,
            out_rows,
            ("locus_id", "nested_te_detected", "nested_te_summary", "total_nested_bp", "nested_fraction"),
        )
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
