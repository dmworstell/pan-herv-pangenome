"""Build clean, Pfam-verified, core-bounded 754-haplotype publication tables (v2).

Addresses all post-production QA findings without modifying the original
SHA256-receipted v1 published files:
  1. Splits the collapsed ``hg002v1#1`` haplotype into distinct ``hg002v1#mat``
     and ``hg002v1#pat`` haplotypes by running strict-ATG ORF + Pfam HMMER on
     their already-extracted per-assembly slice FASTAs (yielding exact 754
     distinct haplotypes across 377 diploid donors).
  2. Evaluates both unpadded reference core ``[start, end]`` and +-1500 bp
     padded reference baselines with strict-ATG ORF + Pfam HMMER to remove
     flanking-pad bleed-through and compute true reference-vs-haplotype
     coding status (``clean_ref_comparison``).
  3. Reclassifies pre-fix wave-VCF-promoted ``RVT_1``-only 5'-truncated LINE-1
     loci (originally tagged ``MaLR``/``HERV_Retroviridae`` or
     ``Other_Retrotransposon``) using conserved human L1HS ORF2p (UniProt
     O00370) 8-mer motifs directly on translated carrier sequences.
  4. Joins exact HMMER ``domain_coords`` (``profile:start-end``), segmental
     duplication fraction (``hg38_genomicSuperDups.txt.gz``), and GENCODE v41
     gene/exon/UTR/CDS context.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from pan_herv.extraction.flank_anchors import FastaReader
from pan_herv.extraction.sv_orf_discovery import _count_line1_orf2_motifs
from pan_herv.orf.domain_annotator import (
    DEFAULT_MAX_IEVALUE,
    run_hmmer_scan,
    summarize_orf_domains,
)
from pan_herv.orf.orf_caller import find_orfs, read_fasta, reverse_complement
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_RETRO,
    LocusRecord,
    ORF_NOVEL_IN_NONREF_INSERTION,
    ORF_REF_DISRUPTED_HAP_RESTORED,
    ORF_REF_INTACT_HAP_DISRUPTED,
    ORF_REF_INTACT_HAP_INTACT,
    atomic_write_tsv,
    load_locus_catalog,
)

LOG = logging.getLogger(__name__)

HERVK_SPECIFIC_PROFILES: Set[str] = {
    "Gag_p10",
    "Gag_p24",
    "Gag_p24_C",
    "HERV-K_env_2",
    "HERV-K_REC",
    "HML2_Rec",
    "HML2_Np9",
    "HML6_Rec",
}

CLEAN_ORF_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "id_full",
    "sample_id",
    "haplotype",
    "element_class",
    "family",
    "subfamily",
    "gene_symbol",
    "ref_build",
    "ref_state",
    "presence_call",
    "structural_state",
    "extracted_span",
    "span_delta",
    "feature_name",
    "orf_status",
    "clean_ref_comparison",
    "orf_aa_len",
    "ref_core_max_aa",
    "ref_pad_max_aa",
    "hmmer_domain_hit",
    "domain_coords",
    "hmmer_evalue",
    "qc_pass",
)

CLEAN_LOCUS_SUMMARY_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "chrom",
    "start",
    "end",
    "strand",
    "ref_build",
    "ref_state",
    "element_class",
    "family",
    "subfamily",
    "gene_symbol",
    "feature_name",
    "top_domain_hits",
    "top_domain_coords",
    "segdup_max_frac",
    "gencode_v41_gene",
    "gencode_v41_feature",
    "ref_core_max_aa",
    "ref_pad_max_aa",
    "n_haplotypes_with_pfam_orf",
    "n_unique_donors",
    "hap_min_aa",
    "hap_modal_aa",
    "hap_max_aa",
    "n_ref_intact_hap_intact",
    "n_true_restored_haps",
    "n_true_lost_haps",
    "n_novel_expanded_haps",
    "is_polymorphic_coding",
    "reclassified_from",
)

CLEAN_DONOR_BURDEN_COLUMNS: Tuple[str, ...] = (
    "sample_id",
    "n_distinct_haplotypes",
    "element_class",
    "family",
    "n_pfam_intact_orfs",
    "n_unique_loci_intact",
    "n_true_restored_orfs",
    "n_true_lost_orfs",
    "n_novel_expanded_orfs",
    "n_intact_gag",
    "n_intact_capsid",
    "n_intact_pro",
    "n_intact_pol",
    "n_intact_env",
    "n_intact_accessory",
    "n_intact_orf1p_320aa",
    "n_intact_orf2p_1250aa",
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_segdups(sd_path: Optional[Path]) -> Dict[str, List[Tuple[int, int, float]]]:
    sd: Dict[str, List[Tuple[int, int, float]]] = defaultdict(list)
    if not sd_path or not sd_path.exists():
        return sd
    opener = gzip.open if sd_path.suffix == ".gz" else open
    with opener(sd_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                frac = float(p[26]) if len(p) > 26 else 0.0
                sd[p[1]].append((int(p[2]), int(p[3]), frac))
    return sd


def _query_segdup(sd: Dict[str, List[Tuple[int, int, float]]], chrom: str, start: int, end: int) -> float:
    best = 0.0
    for a, b, frac in sd.get(chrom, ()):
        if a <= end + 1000 and b >= start - 1000:
            if frac > best:
                best = frac
    return round(best, 4)


def _annotate_gencode_v41(
    catalog: Sequence[LocusRecord],
    gtf_path: Optional[Path],
) -> Dict[str, Tuple[str, str]]:
    """Map each locus_id -> (gene_names, highest_impact_feature)."""
    if not gtf_path or not gtf_path.exists():
        return {}
    by_chr: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    for rec in catalog:
        by_chr[rec.chrom].append((rec.start, rec.end, rec.locus_id))
    for ch in by_chr:
        by_chr[ch].sort()

    # Use binned index (100 kb bins) for fast O(1) lookup across 3M GTF lines
    bins: Dict[Tuple[str, int], List[Tuple[int, int, str]]] = defaultdict(list)
    for rec in catalog:
        b0 = max(0, (rec.start - 50) // 100_000)
        b1 = (rec.end + 50) // 100_000
        for b in range(b0, b1 + 1):
            bins[(rec.chrom, b)].append((rec.start, rec.end, rec.locus_id))

    rank = {"CDS": 5, "splice_20bp": 4, "UTR": 3, "exon": 2, "intron": 1, "intergenic": 0}
    best_feat: Dict[str, str] = {}
    genes: Dict[str, Set[str]] = defaultdict(set)
    gn_re = re.compile(r'gene_name "([^"]+)"')

    with gtf_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype = p[2]
            if ftype not in ("gene", "exon", "CDS", "UTR"):
                continue
            ch = p[0]
            gs, ge = int(p[3]) - 1, int(p[4])
            b0 = max(0, (gs - 25) // 100_000)
            b1 = (ge + 25) // 100_000
            seen_lids: Set[str] = set()
            m_gn = None
            for b in range(b0, b1 + 1):
                cands = bins.get((ch, b))
                if not cands:
                    continue
                for ls, le, lid in cands:
                    if lid in seen_lids:
                        continue
                    if gs <= le + 20 and ge >= ls - 20:
                        seen_lids.add(lid)
                        if m_gn is None:
                            mm = gn_re.search(p[8])
                            m_gn = mm.group(1) if mm else ""
                        if m_gn:
                            genes[lid].add(m_gn)
                        if ftype == "gene":
                            eff = "intron"
                        elif gs <= le and ge >= ls:
                            eff = ftype
                        else:
                            eff = "splice_20bp"
                        prev = best_feat.get(lid, "intergenic")
                        if rank[eff] > rank[prev]:
                            best_feat[lid] = eff

    out: Dict[str, Tuple[str, str]] = {}
    for rec in catalog:
        gset = sorted(genes.get(rec.locus_id, ()))
        out[rec.locus_id] = (";".join(gset[:3]), best_feat.get(rec.locus_id, "intergenic"))
    return out


def _compute_reference_baselines(
    catalog: Sequence[LocusRecord],
    ref_fasta: Path,
    hmm_db: Path,
    *,
    pad_bp: int = 1500,
    min_aa_len: int = 100,
    threads: int = 8,
    max_ievalue: float = DEFAULT_MAX_IEVALUE,
) -> Tuple[Dict[Tuple[str, str], int], Dict[Tuple[str, str], int], Dict[Tuple[str, str], Set[str]]]:
    """Compute Pfam-verified strict-ATG ORF baselines on unpadded core & +-pad_bp reference."""
    orf_tuples: List[Tuple[str, str]] = []
    meta_by_oid: Dict[str, Tuple[str, str, int]] = {}  # oid -> (kind: core|pad, locus_id, aa_len)

    with FastaReader(ref_fasta) as rdr:
        for rec in catalog:
            if not rdr.has_chrom(rec.chrom):
                continue
            clen = rdr.get_length(rec.chrom)
            # Core
            if rec.end > rec.start:
                cseq = rdr.fetch(rec.chrom, rec.start, rec.end)
                if rec.strand == "-":
                    cseq = reverse_complement(cseq)
                for idx, o in enumerate(find_orfs(cseq, mode="met_to_stop", min_aa_len=min_aa_len, strands=("+", "-")), 1):
                    oid = f"CORE|{rec.locus_id}__orf_{idx}"
                    orf_tuples.append((oid, o.protein_seq))
                    meta_by_oid[oid] = ("core", rec.locus_id, o.aa_len)
            # Padded
            ps = max(0, rec.start - pad_bp)
            pe = min(clen, rec.end + pad_bp)
            if pe > ps:
                pseq = rdr.fetch(rec.chrom, ps, pe)
                if rec.strand == "-":
                    pseq = reverse_complement(pseq)
                for idx, o in enumerate(find_orfs(pseq, mode="met_to_stop", min_aa_len=min_aa_len, strands=("+", "-")), 1):
                    oid = f"PAD|{rec.locus_id}__orf_{idx}"
                    orf_tuples.append((oid, o.protein_seq))
                    meta_by_oid[oid] = ("pad", rec.locus_id, o.aa_len)

    LOG.info("Running Pfam baseline hmmsearch on %d reference core+pad ORFs...", len(orf_tuples))
    hits = run_hmmer_scan(dict(orf_tuples), hmm_db, program="hmmsearch", threads=threads, max_ievalue=max_ievalue) if orf_tuples else {}
    sums = summarize_orf_domains(hits)

    ref_core_max: Dict[Tuple[str, str], int] = defaultdict(int)
    ref_pad_max: Dict[Tuple[str, str], int] = defaultdict(int)
    ref_pad_profs: Dict[Tuple[str, str], Set[str]] = defaultdict(set)

    for oid, s in sums.items():
        kind, lid, aa_len = meta_by_oid[oid]
        key = (lid, s.primary_feature)
        if kind == "core":
            if aa_len > ref_core_max[key]:
                ref_core_max[key] = aa_len
        else:
            if aa_len > ref_pad_max[key]:
                ref_pad_max[key] = aa_len
            for prof in s.domain_hits_str.split(";"):
                if prof:
                    ref_pad_profs[key].add(prof)
    return ref_core_max, ref_pad_max, ref_pad_profs


def _detect_reclassified_l1_truncated(
    catalog: Sequence[LocusRecord],
    shards_dir: Path,
    hmm_db: Path,
    *,
    threads: int = 8,
    max_ievalue: float = DEFAULT_MAX_IEVALUE,
) -> Dict[str, str]:
    """Identify pre-fix catalog RVT_1-only MaLR/Other_Retrotransposon loci that are 5'-truncated L1HS."""
    # Candidate pre-fix loci: solo_ltr/empty_site promoted from sv_orf_hmm with RVT_1 only (or MaLR/Other_Retrotransposon)
    cand_ids: Set[str] = set()
    orig_label: Dict[str, str] = {}
    for rec in catalog:
        notes = rec.notes or ""
        if rec.element_class == ELEMENT_CLASS_LINE1:
            continue
        if (
            rec.family == "MaLR"
            or rec.element_class == ELEMENT_CLASS_OTHER_RETRO
            or (rec.ref_state in ("solo_ltr", "empty_site") and "domains=RVT_1;" in notes)
            or (rec.ref_state in ("solo_ltr", "empty_site") and notes.endswith("domains=RVT_1"))
        ):
            cand_ids.add(rec.locus_id)
            orig_label[rec.locus_id] = f"{rec.element_class}/{rec.family}/{rec.subfamily}"

    if not cand_ids or not shards_dir.exists():
        return {}

    # Grab up to 1 longest carrier slice per candidate locus across shard FASTAs
    best_seq: Dict[str, str] = {}
    for fp in sorted(shards_dir.glob("shard_*.slices.fa")):
        cur_lid: Optional[str] = None
        buf: List[str] = []
        with fp.open("r", encoding="utf-8") as fh:
            for raw in fh:
                if raw.startswith(">"):
                    if cur_lid is not None:
                        seq = "".join(buf)
                        if len(seq) > len(best_seq.get(cur_lid, "")):
                            best_seq[cur_lid] = seq
                    hdr = raw[1:].split()[0]
                    lid = hdr.split("|", 1)[0]
                    cur_lid = lid if lid in cand_ids else None
                    buf = []
                elif cur_lid is not None:
                    buf.append(raw.strip())
            if cur_lid is not None:
                seq = "".join(buf)
                if len(seq) > len(best_seq.get(cur_lid, "")):
                    best_seq[cur_lid] = seq

    # Translate and check UniProt O00370 conserved 8-mer L1HS ORF2p motifs on ORFs >= 100 aa
    orf_tuples: List[Tuple[str, str]] = []
    orf_meta: Dict[str, Tuple[str, int]] = {}  # oid -> (lid, n_l1_motifs)
    for lid, seq in best_seq.items():
        for idx, o in enumerate(find_orfs(seq, mode="met_to_stop", min_aa_len=100, strands=("+", "-")), 1):
            n_mot = _count_line1_orf2_motifs([o])
            if n_mot >= 2:
                oid = f"RECLS|{lid}__orf_{idx}"
                orf_tuples.append((oid, o.protein_seq))
                orf_meta[oid] = (lid, n_mot)

    if not orf_tuples:
        return {}

    hits = run_hmmer_scan(dict(orf_tuples), hmm_db, program="hmmsearch", threads=threads, max_ievalue=max_ievalue)
    sums = summarize_orf_domains(hits)
    reclassified: Dict[str, str] = {}
    for oid, s in sums.items():
        lid, _ = orf_meta[oid]
        profs = set(s.domain_hits_str.split(";"))
        # Confirm RVT_1 hit without true retroviral Gag/Pro/Env/IN domains
        if "RVT_1" in profs and not (profs & (HERVK_SPECIFIC_PROFILES | {"Gag_p30", "TLV_coat", "Herv_env", "rve", "RVP", "dUTPase"})):
            reclassified[lid] = orig_label[lid]
    LOG.info("Reclassified %d pre-fix catalog loci to NonLTR_Retrotransposon_LINE1/L1_5prime_truncated_ORF2 (out of %d checked).", len(reclassified), len(cand_ids))
    return reclassified


def _call_split_hg002v1_rows(
    extract_dir: Path,
    ref_build: str,
    hmm_db: Path,
    *,
    min_aa_len: int = 100,
    threads: int = 8,
    max_ievalue: float = DEFAULT_MAX_IEVALUE,
) -> List[Dict[str, str]]:
    """Run strict-ATG ORF + Pfam HMMER cleanly on hg002v1#mat and hg002v1#pat slices."""
    mf_dir = extract_dir / "per_assembly_manifests"
    sl_dir = extract_dir / "slices"
    pair_specs = [
        ("mat", mf_dir / f"hg002v1.1.mat_MT.PanSN.{ref_build}.manifest.tsv", sl_dir / f"hg002v1.1.mat_MT.PanSN.{ref_build}.slices.fa"),
        ("pat", mf_dir / f"hg002v1.1.pat.PanSN.{ref_build}.manifest.tsv", sl_dir / f"hg002v1.1.pat.PanSN.{ref_build}.slices.fa"),
    ]
    all_orfs: List[Tuple[str, str]] = []
    meta: Dict[str, Tuple[str, str, int, Dict[str, str]]] = {}  # oid -> (hap, lid, aa_len, mrow)

    for hap, mf_p, sl_p in pair_specs:
        if not mf_p.exists() or not sl_p.exists():
            LOG.warning("Missing hg002v1 %s inputs: %s / %s", hap, mf_p, sl_p)
            continue
        mf_by_loc: Dict[str, Dict[str, str]] = {}
        with mf_p.open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                mf_by_loc[r["locus_id"]] = r
        for hdr, seq in read_fasta(sl_p):
            lid = hdr.split()[0].split("|", 1)[0]
            mrow = mf_by_loc.get(lid)
            if not mrow:
                continue
            for idx, o in enumerate(find_orfs(seq, mode="met_to_stop", min_aa_len=min_aa_len, strands=("+", "-")), 1):
                oid = f"{lid}|hg002v1#{hap}__orf_{idx}"
                all_orfs.append((oid, o.protein_seq))
                meta[oid] = (hap, lid, o.aa_len, mrow)

    if not all_orfs:
        return []
    LOG.info("Running Pfam hmmsearch on %d ORFs for split hg002v1#mat + hg002v1#pat (%s)...", len(all_orfs), ref_build)
    hits = run_hmmer_scan(dict(all_orfs), hmm_db, program="hmmsearch", threads=threads, max_ievalue=max_ievalue)
    sums = summarize_orf_domains(hits)

    rows: List[Dict[str, str]] = []
    for oid, s in sums.items():
        hap, lid, aa_len, mrow = meta[oid]
        rows.append({
            "locus_id": lid,
            "id_full": f"hg002v1#{hap}",
            "sample_id": "hg002v1",
            "haplotype": hap,
            "presence_call": "Present",
            "structural_state": "provirus",
            "extracted_span": mrow.get("extracted_span", "0"),
            "span_delta": mrow.get("span_delta", "0"),
            "feature_name": s.primary_feature,
            "orf_status": "Intact",
            "orf_aa_len": str(aa_len),
            "hmmer_domain_hit": s.domain_hits_str,
            "domain_coords": s.domain_coords_str,
            "hmmer_evalue": str(s.best_ievalue),
            "qc_pass": "true",
        })
    return rows


def _load_domain_coords_map(domains_dir: Path) -> Dict[Tuple[str, str, str, str], str]:
    """Load compact (locus_id, id_full, primary_feature, domain_hits) -> domain_coords map."""
    cmap: Dict[Tuple[str, str, str, str], str] = {}
    if not domains_dir.exists():
        return cmap
    for fp in sorted(domains_dir.glob("*.domains.tsv")):
        with fp.open("r", encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(hdr)}
            if "domain_coords" not in ix:
                continue
            i_oid, i_pf, i_dh, i_dc = ix["orf_id"], ix["primary_feature"], ix["domain_hits"], ix["domain_coords"]
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) <= i_dc:
                    continue
                oid = p[i_oid]
                base = oid.split("__", 1)[0]
                if "|" not in base:
                    continue
                lid, id_full = base.split("|", 1)
                if id_full == "hg002v1#1":
                    continue
                key = (sys.intern(lid), sys.intern(id_full), sys.intern(p[i_pf]), sys.intern(p[i_dh]))
                if key not in cmap:
                    cmap[key] = sys.intern(p[i_dc])
    LOG.info("Loaded %d domain_coords entries from %s.", len(cmap), domains_dir)
    return cmap


def _is_bleedthrough(
    *,
    element_class: str,
    family: str,
    ref_state: str,
    feature_name: str,
    domain_hit: str,
    span_delta: int,
    ref_core_aa: int,
    ref_pad_aa: int,
) -> bool:
    if element_class == ELEMENT_CLASS_HERV and feature_name in ("orf1p", "orf2p", "orf2p_en"):
        return True
    if element_class == ELEMENT_CLASS_LINE1 and feature_name in ("gag", "pro", "env", "rec", "capsid"):
        return True
    if element_class == ELEMENT_CLASS_METAVIRIDAE and feature_name in ("orf1p", "orf2p", "orf2p_en", "env", "rec"):
        return True
    if ref_state in ("solo_ltr", "empty_site") and span_delta < 800 and ref_core_aa == 0 and ref_pad_aa > 0:
        return True
    if element_class == ELEMENT_CLASS_HERV and ref_core_aa == 0 and ref_pad_aa > 0 and family != "HERV-K":
        profs = set(domain_hit.split(";"))
        if profs & HERVK_SPECIFIC_PROFILES:
            return True
    return False


def _clean_ref_comparison(
    *,
    ref_state: str,
    span_delta: int,
    orf_aa_len: int,
    ref_core_aa: int,
    ref_pad_aa: int,
) -> str:
    if ref_state in ("solo_ltr", "empty_site") and span_delta >= 800 and ref_core_aa == 0:
        return ORF_NOVEL_IN_NONREF_INSERTION
    eff_ref = max(ref_core_aa, ref_pad_aa)
    if eff_ref == 0:
        return ORF_REF_DISRUPTED_HAP_RESTORED
    if orf_aa_len >= eff_ref * 1.15 and (orf_aa_len - eff_ref) >= 30:
        return ORF_REF_DISRUPTED_HAP_RESTORED
    if orf_aa_len <= eff_ref * 0.85 and (eff_ref - orf_aa_len) >= 30:
        return ORF_REF_INTACT_HAP_DISRUPTED
    return ORF_REF_INTACT_HAP_INTACT


def run_clean_release(
    *,
    ref_build: str,
    catalog_path: Path,
    ref_fasta: Path,
    gen_dir: Path,
    hmm_db: Path,
    out_dir: Path,
    segdup_path: Optional[Path] = None,
    gtf_path: Optional[Path] = None,
    threads: int = 8,
) -> Dict[str, object]:
    catalog = load_locus_catalog(catalog_path)
    cat_by_id: Dict[str, LocusRecord] = {r.locus_id: r for r in catalog}

    ref_core_max, ref_pad_max, _ = _compute_reference_baselines(
        catalog, ref_fasta, hmm_db, threads=threads
    )

    reclassified: Dict[str, str] = {}
    if ref_build == "GRCh38":
        reclassified = _detect_reclassified_l1_truncated(
            catalog, gen_dir / "orf" / ref_build / "shards", hmm_db, threads=threads
        )

    extract_dir = gen_dir / "extraction" / ref_build
    hg002_rows = _call_split_hg002v1_rows(extract_dir, ref_build, hmm_db, threads=threads)
    coords_map = _load_domain_coords_map(gen_dir / "orf" / ref_build / "shard_hmmer_domains")

    sd_map = _load_segdups(segdup_path) if ref_build == "GRCh38" else {}
    gencode_map = _annotate_gencode_v41(catalog, gtf_path) if ref_build == "GRCh38" else {}

    out_dir.mkdir(parents=True, exist_ok=True)
    out_orfs_gz = out_dir / f"pan_herv_clean_pfam_orfs_{ref_build}.tsv.gz"
    out_loc_tsv = out_dir / f"pan_herv_clean_locus_summary_{ref_build}.tsv"
    out_don_tsv = out_dir / f"pan_herv_clean_donor_burden_{ref_build}.tsv"

    # Accumulators
    loc_hap_best: Dict[Tuple[str, str], Dict[str, Tuple[int, str, str, str]]] = defaultdict(dict)
    donor_haps: Dict[str, Set[str]] = defaultdict(set)
    donor_stats: Dict[Tuple[str, str, str], Counter] = defaultdict(Counter)
    donor_loci: Dict[Tuple[str, str, str], Set[str]] = defaultdict(set)

    stats = Counter()
    v1_path = gen_dir / "published" / ref_build / f"pan_herv_orf_records_{ref_build}.tsv"

    def process_record(
        lid: str,
        id_full: str,
        sample_id: str,
        hap: str,
        presence: str,
        sstate: str,
        espan: str,
        sdelta_raw: str,
        feat: str,
        ost: str,
        aa_raw: str,
        dom: str,
        coords: str,
        eval_s: str,
        qcp: str,
        writer: csv.writer,
    ) -> None:
        if not dom or ost != "Intact" or qcp != "true":
            stats["dropped_non_pfam_or_non_intact"] += 1
            return
        rec = cat_by_id.get(lid)
        if rec is None:
            return
        ec, fam, sub = rec.element_class, rec.family, rec.subfamily
        if lid in reclassified:
            ec, fam, sub = ELEMENT_CLASS_LINE1, "LINE-1", "L1_5prime_truncated_ORF2"

        sdelta = int(sdelta_raw) if sdelta_raw and sdelta_raw.lstrip("-").isdigit() else 0
        aa = int(aa_raw) if aa_raw and aa_raw.isdigit() else 0
        rcore = ref_core_max.get((lid, feat), 0)
        rpad = ref_pad_max.get((lid, feat), 0)

        if _is_bleedthrough(
            element_class=ec,
            family=fam,
            ref_state=rec.ref_state,
            feature_name=feat,
            domain_hit=dom,
            span_delta=sdelta,
            ref_core_aa=rcore,
            ref_pad_aa=rpad,
        ):
            stats["dropped_flank_bleedthrough"] += 1
            return

        comp = _clean_ref_comparison(
            ref_state=rec.ref_state,
            span_delta=sdelta,
            orf_aa_len=aa,
            ref_core_aa=rcore,
            ref_pad_aa=rpad,
        )
        stats["kept_clean_pfam_intact"] += 1
        donor_haps[sample_id].add(id_full)

        writer.writerow([
            lid, id_full, sample_id, hap, ec, fam, sub, rec.gene_symbol,
            ref_build, rec.ref_state, presence, sstate, espan, sdelta,
            feat, ost, comp, aa, rcore, rpad, dom, coords, eval_s, qcp,
        ])

        # Track longest intact Pfam ORF per (locus_id, feature_name, haplotype)
        hmap = loc_hap_best[(lid, feat)]
        prev = hmap.get(id_full)
        if prev is None or aa > prev[0]:
            hmap[id_full] = (aa, comp, dom, coords)

        # Donor burden stats
        dkey = (sample_id, ec, fam)
        ds = donor_stats[dkey]
        ds["n_pfam_intact_orfs"] += 1
        donor_loci[dkey].add(lid)
        if comp == ORF_REF_DISRUPTED_HAP_RESTORED:
            ds["n_true_restored_orfs"] += 1
        elif comp == ORF_REF_INTACT_HAP_DISRUPTED:
            ds["n_true_lost_orfs"] += 1
        elif comp == ORF_NOVEL_IN_NONREF_INSERTION:
            ds["n_novel_expanded_orfs"] += 1

        if feat == "gag":
            ds["n_intact_gag"] += 1
        elif feat == "capsid":
            ds["n_intact_capsid"] += 1
        elif feat == "pro":
            ds["n_intact_pro"] += 1
        elif feat == "pol":
            ds["n_intact_pol"] += 1
        elif feat == "env":
            ds["n_intact_env"] += 1
        elif feat in ("rec", "np9", "accessory"):
            ds["n_intact_accessory"] += 1
        elif feat == "orf1p" and aa >= 320:
            ds["n_intact_orf1p_320aa"] += 1
        if ec == ELEMENT_CLASS_LINE1 and aa >= 1250 and "Exo_endo_phos" in dom and "RVT_1" in dom:
            ds["n_intact_orf2p_1250aa"] += 1

    with gzip.open(out_orfs_gz, "wt", encoding="utf-8", newline="") as out_fh:
        w = csv.writer(out_fh, delimiter="\t", lineterminator="\n")
        w.writerow(CLEAN_ORF_COLUMNS)

        with v1_path.open("r", encoding="utf-8") as in_fh:
            hdr = in_fh.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(hdr)}
            i_loc, i_id, i_samp, i_hap = ix["locus_id"], ix["id_full"], ix["sample_id"], ix["haplotype"]
            i_pres, i_sst, i_esp, i_sdl = ix["presence_call"], ix["structural_state"], ix["extracted_span"], ix["span_delta"]
            i_feat, i_ost, i_aa, i_dom, i_ev, i_qcp = (
                ix["feature_name"], ix["orf_status"], ix["orf_aa_len"],
                ix["hmmer_domain_hit"], ix["hmmer_evalue"], ix["qc_pass"],
            )
            for line in in_fh:
                stats["v1_rows_scanned"] += 1
                p = line.rstrip("\n").split("\t")
                if p[i_id] == "hg002v1#1":
                    stats["skipped_collapsed_hg002v1"] += 1
                    continue
                dom = p[i_dom]
                if not dom:
                    stats["dropped_non_pfam_or_non_intact"] += 1
                    continue
                coords = coords_map.get((p[i_loc], p[i_id], p[i_feat], dom), "")
                process_record(
                    p[i_loc], p[i_id], p[i_samp], p[i_hap],
                    p[i_pres], p[i_sst], p[i_esp], p[i_sdl],
                    p[i_feat], p[i_ost], p[i_aa], dom, coords, p[i_ev], p[i_qcp], w,
                )

        for r in hg002_rows:
            process_record(
                r["locus_id"], r["id_full"], r["sample_id"], r["haplotype"],
                r["presence_call"], r["structural_state"], r["extracted_span"], r["span_delta"],
                r["feature_name"], r["orf_status"], r["orf_aa_len"], r["hmmer_domain_hit"],
                r["domain_coords"], r["hmmer_evalue"], r["qc_pass"], w,
            )

    # Write clean locus summary
    loc_rows: List[Dict[str, object]] = []
    for (lid, feat), hmap in sorted(loc_hap_best.items()):
        rec = cat_by_id[lid]
        ec, fam, sub = rec.element_class, rec.family, rec.subfamily
        recls_from = reclassified.get(lid, "")
        if recls_from:
            ec, fam, sub = ELEMENT_CLASS_LINE1, "LINE-1", "L1_5prime_truncated_ORF2"
        aas = [v[0] for v in hmap.values()]
        comps = Counter(v[1] for v in hmap.values())
        top_dom = Counter(v[2] for v in hmap.values()).most_common(1)[0][0]
        top_crd = Counter(v[3] for v in hmap.values() if v[3]).most_common(1)
        modal_aa = Counter(aas).most_common(1)[0][0]
        max_aa = max(aas)
        min_aa = min(aas)
        donors = {h.split("#", 1)[0] for h in hmap}
        n_long = sum(1 for a in aas if a >= 0.90 * max_aa)
        n_short = sum(1 for a in aas if a <= 0.75 * max_aa)
        is_poly = "true" if (
            (n_long >= 3 and n_short >= 3)
            or (rec.ref_state in ("solo_ltr", "empty_site") and comps[ORF_NOVEL_IN_NONREF_INSERTION] >= 1)
            or (rec.chrom not in ("chrX", "chrY") and 3 <= len(hmap) <= 720)
        ) else "false"
        gc_gene, gc_feat = gencode_map.get(lid, ("", ""))
        loc_rows.append({
            "locus_id": lid,
            "chrom": rec.chrom,
            "start": rec.start,
            "end": rec.end,
            "strand": rec.strand,
            "ref_build": ref_build,
            "ref_state": rec.ref_state,
            "element_class": ec,
            "family": fam,
            "subfamily": sub,
            "gene_symbol": rec.gene_symbol,
            "feature_name": feat,
            "top_domain_hits": top_dom,
            "top_domain_coords": top_crd[0][0] if top_crd else "",
            "segdup_max_frac": _query_segdup(sd_map, rec.chrom, rec.start, rec.end) if sd_map else 0.0,
            "gencode_v41_gene": gc_gene,
            "gencode_v41_feature": gc_feat,
            "ref_core_max_aa": ref_core_max.get((lid, feat), 0),
            "ref_pad_max_aa": ref_pad_max.get((lid, feat), 0),
            "n_haplotypes_with_pfam_orf": len(hmap),
            "n_unique_donors": len(donors),
            "hap_min_aa": min_aa,
            "hap_modal_aa": modal_aa,
            "hap_max_aa": max_aa,
            "n_ref_intact_hap_intact": comps[ORF_REF_INTACT_HAP_INTACT],
            "n_true_restored_haps": comps[ORF_REF_DISRUPTED_HAP_RESTORED],
            "n_true_lost_haps": comps[ORF_REF_INTACT_HAP_DISRUPTED],
            "n_novel_expanded_haps": comps[ORF_NOVEL_IN_NONREF_INSERTION],
            "is_polymorphic_coding": is_poly,
            "reclassified_from": recls_from,
        })
    atomic_write_tsv(out_loc_tsv, loc_rows, CLEAN_LOCUS_SUMMARY_COLUMNS)

    # Write clean donor burden
    don_rows: List[Dict[str, object]] = []
    for (samp, ec, fam), ds in sorted(donor_stats.items()):
        don_rows.append({
            "sample_id": samp,
            "n_distinct_haplotypes": len(donor_haps[samp]),
            "element_class": ec,
            "family": fam,
            "n_pfam_intact_orfs": ds["n_pfam_intact_orfs"],
            "n_unique_loci_intact": len(donor_loci[(samp, ec, fam)]),
            "n_true_restored_orfs": ds["n_true_restored_orfs"],
            "n_true_lost_orfs": ds["n_true_lost_orfs"],
            "n_novel_expanded_orfs": ds["n_novel_expanded_orfs"],
            "n_intact_gag": ds["n_intact_gag"],
            "n_intact_capsid": ds["n_intact_capsid"],
            "n_intact_pro": ds["n_intact_pro"],
            "n_intact_pol": ds["n_intact_pol"],
            "n_intact_env": ds["n_intact_env"],
            "n_intact_accessory": ds["n_intact_accessory"],
            "n_intact_orf1p_320aa": ds["n_intact_orf1p_320aa"],
            "n_intact_orf2p_1250aa": ds["n_intact_orf2p_1250aa"],
        })
    atomic_write_tsv(out_don_tsv, don_rows, CLEAN_DONOR_BURDEN_COLUMNS)

    # Compute donor-level totals check
    hap_counts = Counter(len(v) for v in donor_haps.values())
    cls_totals: Dict[str, Dict[str, float]] = {}
    by_dc: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for (samp, ec, _), ds in donor_stats.items():
        by_dc[ec][samp] += ds["n_pfam_intact_orfs"]
    for ec, dmap in sorted(by_dc.items()):
        vals = sorted(dmap.values())
        cls_totals[ec] = {
            "n_donors": len(vals),
            "min": vals[0],
            "median": round(statistics.median(vals), 1),
            "max": vals[-1],
        }

    summary = {
        "ref_build": ref_build,
        "n_unique_donors": len(donor_haps),
        "n_unique_haplotypes": sum(len(v) for v in donor_haps.values()),
        "haplotypes_per_donor_dist": {str(k): v for k, v in sorted(hap_counts.items())},
        "reclassified_l1_5prime_truncated_loci": len(reclassified),
        "row_stats": dict(stats),
        "clean_locus_feature_rows": len(loc_rows),
        "donor_pfam_intact_orfs_by_class": cls_totals,
        "outputs": {
            "clean_pfam_orfs_tsv_gz": str(out_orfs_gz),
            "clean_locus_summary_tsv": str(out_loc_tsv),
            "clean_donor_burden_tsv": str(out_don_tsv),
            "clean_locus_summary_sha256": _sha256_file(out_loc_tsv),
            "clean_donor_burden_sha256": _sha256_file(out_don_tsv),
        },
    }
    (out_dir / "clean_v2_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    LOG.info("Clean v2 release (%s) COMPLETE: %d unique donors, %d unique haplotypes -> %s", ref_build, len(donor_haps), sum(len(v) for v in donor_haps.values()), out_dir)
    return summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Build Pfam-verified, core-bounded, 754-haplotype clean v2 tables.")
    ap.add_argument("--ref-build", required=True, choices=("GRCh38", "CHM13"))
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--ref-fasta", required=True)
    ap.add_argument("--gen-dir", required=True)
    ap.add_argument("--hmm-db", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--segdup", default="")
    ap.add_argument("--gtf", default="")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
    summary = run_clean_release(
        ref_build=args.ref_build,
        catalog_path=Path(args.catalog),
        ref_fasta=Path(args.ref_fasta),
        gen_dir=Path(args.gen_dir),
        hmm_db=Path(args.hmm_db),
        out_dir=Path(args.out_dir),
        segdup_path=Path(args.segdup) if args.segdup else None,
        gtf_path=Path(args.gtf) if args.gtf else None,
        threads=args.threads,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
