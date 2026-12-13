"""Comprehensive unit tests for pan_herv.orf (orf_caller, domain_annotator, gene_models, combine)."""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from typing import Dict, List

from pan_herv.orf import (
    COVERAGE_FLOOR_FOR_IDENTITY,
    CURATED_GENE_MODELS,
    CURATED_HMM_PROFILES,
    DONOR_BURDEN_COLUMNS,
    HMM_PROFILE_TO_FEATURE,
    LOCUS_SUMMARY_COLUMNS,
    ORF_STATUS_ABSENT,
    ORF_STATUS_DISRUPTED_FRAMESHIFT,
    ORF_STATUS_DISRUPTED_STOP,
    ORF_STATUS_INTACT,
    ORF_STATUS_INTACT_FS_END,
    ORF_STATUS_NOT_EVALUABLE,
    ORF_STATUS_TRUNCATED,
    QC_FLAG_LOW_IDENTITY_COVERAGE,
    QC_FLAG_N_RUN,
    QC_FLAG_NESTED_TE_PRESENT,
    QC_FLAG_SEGDUP_MULTI_COPY,
    QC_FLAG_SPAN_OUTLIER,
    QC_FLAG_TECHNICAL_ERROR,
    TRANSLATION_COMPETENT_STATUSES,
    ProgrammedFrameshiftSpec,
    TEInterval,
    align_pairwise,
    align_with_mafft,
    classify_domain,
    combine_records,
    detect_nested_tes,
    evaluate_feature_orf,
    evaluate_hml2_type1_pol_caveat,
    evaluate_locus_orfs,
    evaluate_programmed_frameshift,
    evaluate_qc_flags,
    extract_spliced_cds,
    find_orfs,
    get_gene_model,
    list_gene_models,
    max_n_run,
    parse_domtblout,
    parse_repeatmasker_out,
    resolve_overlapping_hits,
    reverse_complement,
    run_combine_pipeline,
    run_hmmer_scan,
    summarize_orf_domains,
    translate_dna,
)
from pan_herv.orf import combine as combine_mod
from pan_herv.orf import domain_annotator as dom_mod
from pan_herv.orf import gene_models as gm_mod
from pan_herv.orf import orf_caller as orf_mod
from pan_herv.schema import (
    BIOLOGICAL_ABSENCE,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    EXTRACTION_MANIFEST_COLUMNS,
    LOCUS_CATALOG_COLUMNS,
    ORF_NOT_EVALUABLE,
    ORF_NOVEL_IN_NONREF_INSERTION,
    ORF_RECORD_COLUMNS,
    ORF_REF_DISRUPTED_HAP_DISRUPTED,
    ORF_REF_DISRUPTED_HAP_RESTORED,
    ORF_REF_INTACT_HAP_DISRUPTED,
    ORF_REF_INTACT_HAP_INTACT,
    PRESENT_HOST_GENE,
    PRESENT_MULTI_COPY,
    PRESENT_PROVIRUS,
    PRESENT_SOLO_LTR,
    TECHNICAL_ERROR,
    LocusRecord,
    atomic_write_tsv,
    read_tsv,
)


def _make_nonrepetitive_orf(n_sense_codons: int, *, include_stop: bool = True, seed: int = 7) -> str:
    """Build a deterministic, non-repetitive sense coding DNA starting with ATG.

    Uses a varied cycle of non-stop, non-ATG sense codons so k-mer seeding and
    pairwise alignment have realistic sequence complexity without accidental
    internal stop codons or alternative start codons.
    """
    sense_pool = [
        "GCT", "GCC", "GCA", "GCG",  # A
        "CGT", "CGC", "CGA", "CGG",  # R
        "AAT", "AAC",                # N
        "GAT", "GAC",                # D
        "TGT", "TGC",                # C
        "CAA", "CAG",                # Q
        "GAA", "GAG",                # E
        "GGT", "GGC", "GGA", "GGG",  # G
        "CAT", "CAC",                # H
        "ATT", "ATC",                # I
        "CTT", "CTC", "CTG",         # L
        "AAA", "AAG",                # K
        "TTT", "TTC",                # F
        "CCT", "CCC", "CCA", "CCG",  # P
        "TCT", "TCC", "TCA", "TCG",  # S
        "ACT", "ACC", "ACA", "ACG",  # T
        "TGG",                       # W
        "TAT", "TAC",                # Y
        "GTT", "GTC", "GTA", "GTG",  # V
    ]
    codons = ["ATG"]
    state = seed
    for _ in range(max(0, n_sense_codons - 1)):
        state = (state * 1103515245 + 12345) & 0x7FFFFFFF
        codons.append(sense_pool[state % len(sense_pool)])
    if include_stop:
        codons.append("TAA")
    return "".join(codons)


def _mutate_codon(dna: str, codon_idx: int, new_codon: str) -> str:
    pos = codon_idx * 3
    return dna[:pos] + new_codon + dna[pos + 3 :]


class TestORFCaller(unittest.TestCase):
    """Tests for DNA utilities, 6-frame ORF finding, alignment, and reference comparison."""

    def test_dna_utilities_and_max_n_run(self) -> None:
        self.assertEqual(reverse_complement("ATGCGTN"), "NACGCAT")
        self.assertEqual(translate_dna("ATGGCTTAAGGG"), "MA*G")
        self.assertEqual(translate_dna("ATGGCTTAAGGG", to_stop=True), "MA")
        self.assertEqual(translate_dna("ATGNNNGCT"), "MXA")
        self.assertEqual(translate_dna("AATGGCTTAA", frame=1, to_stop=True), "MA")
        self.assertEqual(max_n_run("ACGTACGT"), 0)
        self.assertEqual(max_n_run("ACGnnNnnTCNNNNNNNNNNAA"), 10)

    def test_six_frame_orf_calling_modes_and_reverse_strand(self) -> None:
        fwd_orf_dna = _make_nonrepetitive_orf(120, seed=11)  # 120 aa + TAA = 363 bp
        # Embed on forward strand with flanking stop-rich filler
        filler = "TAATAGTGATAA" * 5
        seq_fwd = filler + "A" + fwd_orf_dna + filler  # frame 1 on '+'

        hits_met = find_orfs(seq_fwd, mode="met_to_stop", min_aa_len=100, strands=("+", "-"))
        fwd_hits = [h for h in hits_met if h.strand == "+" and h.aa_len == 120]
        self.assertEqual(len(fwd_hits), 1)
        h = fwd_hits[0]
        self.assertEqual(h.frame, 1)
        self.assertTrue(h.has_start_codon)
        self.assertTrue(h.has_stop_codon)
        self.assertEqual(seq_fwd[h.start_nt : h.end_nt], fwd_orf_dna)

        # Reverse strand ORF: place reverse_complement(orf) into genomic forward sequence
        rev_orf_dna = _make_nonrepetitive_orf(135, seed=29)
        seq_rev = filler + reverse_complement(rev_orf_dna) + filler
        hits_rev = find_orfs(seq_rev, mode="met_to_stop", min_aa_len=100, strands=("+", "-"))
        rev_hits = [x for x in hits_rev if x.strand == "-" and x.aa_len == 135]
        self.assertEqual(len(rev_hits), 1)
        rh = rev_hits[0]
        # Verify exact genomic coordinate round-trip on minus strand
        self.assertEqual(reverse_complement(seq_rev[rh.start_nt : rh.end_nt]), rev_orf_dna)
        self.assertEqual(rh.dna_seq, rev_orf_dna)

        # Strand-locked 3-frame calling on '+' should miss the '-' strand ORF
        plus_only = find_orfs(seq_rev, mode="met_to_stop", min_aa_len=100, strands=("+",))
        self.assertFalse(any(x.aa_len == 135 for x in plus_only))

        # stop_to_stop mode detects internal coding runs without ATG (e.g. pro/pol frames)
        # "CTAGCTAAG" encodes L-A-K in frame 0 (no ATG, no stop) while introducing TAG/TAA stops in frames 1 and 2.
        no_atg_codons = "CTAGCTAAG" * 40  # 120 sense codons in frame 0 only
        seq_s2s = "TAA" + no_atg_codons + "TGA"
        self.assertEqual(find_orfs(seq_s2s, mode="met_to_stop", min_aa_len=100, strands=("+",)), [])
        s2s_hits = find_orfs(seq_s2s, mode="stop_to_stop", min_aa_len=100, strands=("+",))
        self.assertEqual(len(s2s_hits), 1)
        self.assertEqual(s2s_hits[0].frame, 0)
        self.assertEqual(s2s_hits[0].aa_len, 120)
        self.assertFalse(s2s_hits[0].has_start_codon)
        self.assertTrue(s2s_hits[0].has_stop_codon)

        # Lower min_aa_len floor for short curated ORFs (e.g. 74 aa Np9)
        short_orf = _make_nonrepetitive_orf(74, seed=41)
        self.assertEqual(find_orfs(short_orf, mode="met_to_stop", min_aa_len=100, strands=("+",)), [])
        short_hits = find_orfs(short_orf, mode="met_to_stop", min_aa_len=60, strands=("+",))
        self.assertEqual(len(short_hits), 1)
        self.assertEqual(short_hits[0].aa_len, 74)

    def test_ref_intact_hap_intact_and_missense(self) -> None:
        ref = _make_nonrepetitive_orf(150, seed=101)
        # Introduce 2 missense SNPs (preserving intact reading frame)
        hap = _mutate_codon(ref, 20, "TGG")  # -> W
        hap = _mutate_codon(hap, 80, "TTT")  # -> F
        ev = evaluate_feature_orf(hap, ref, feature_name="env")
        self.assertEqual(ev.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(ev.ref_comparison, ORF_REF_INTACT_HAP_INTACT)
        self.assertEqual(ev.orf_aa_len, 150)
        self.assertEqual(ev.ref_aa_len, 150)
        self.assertEqual(ev.aa_len_ratio, "1.0000")
        self.assertEqual(ev.premature_stop_count, 0)
        self.assertEqual(ev.frameshift_count, 0)
        self.assertGreaterEqual(ev.nonsyn_count, 1)
        self.assertNotEqual(ev.nt_identity_vs_ref, "NA")
        self.assertNotEqual(ev.aa_identity_vs_ref, "NA")
        self.assertGreater(float(ev.nt_identity_vs_ref), 0.98)

    def test_ref_intact_hap_disrupted_stop_and_frameshift_and_truncation(self) -> None:
        ref = _make_nonrepetitive_orf(180, seed=202)

        # 1. Premature stop gain (like ERV3-1 p.R393*)
        hap_stop = _mutate_codon(ref, 90, "TGA")
        ev_stop = evaluate_feature_orf(hap_stop, ref, feature_name="env")
        self.assertEqual(ev_stop.orf_status, ORF_STATUS_DISRUPTED_STOP)
        self.assertEqual(ev_stop.ref_comparison, ORF_REF_INTACT_HAP_DISRUPTED)
        self.assertEqual(ev_stop.orf_aa_len, 90)
        self.assertEqual(ev_stop.premature_stop_count, 1)
        self.assertEqual(ev_stop.frameshift_count, 0)

        # 2. Mid-gene 1-bp deletion (frameshift)
        hap_fs = ref[:180] + ref[181:]  # delete 1 bp at codon 60 (33% of gene)
        ev_fs = evaluate_feature_orf(hap_fs, ref, feature_name="gag")
        self.assertEqual(ev_fs.orf_status, ORF_STATUS_DISRUPTED_FRAMESHIFT)
        self.assertEqual(ev_fs.ref_comparison, ORF_REF_INTACT_HAP_DISRUPTED)
        self.assertGreaterEqual(ev_fs.frameshift_count, 1)

        # 3. Large in-frame internal deletion -> Truncated
        hap_trunc = ref[: 60 * 3] + ref[140 * 3 :]  # deletes 80 codons (240 bp), leaves 100/180 = 55.6%
        ev_trunc = evaluate_feature_orf(hap_trunc, ref, feature_name="gag")
        self.assertEqual(ev_trunc.orf_status, ORF_STATUS_TRUNCATED)
        self.assertEqual(ev_trunc.ref_comparison, ORF_REF_INTACT_HAP_DISRUPTED)
        self.assertEqual(ev_trunc.frameshift_count, 0)
        self.assertEqual(ev_trunc.premature_stop_count, 0)

    def test_ref_disrupted_hap_restored_stop_reversion_and_frameshift_indel(self) -> None:
        intact_orf = _make_nonrepetitive_orf(200, seed=303)

        # A. Stop reversion: GRCh38 reference carries a premature TAA at codon 110;
        # haplotype reverts TAA -> CAA restoring full 200 aa ORF.
        ref_with_stop = _mutate_codon(intact_orf, 110, "TAA")
        ev_rev = evaluate_feature_orf(intact_orf, ref_with_stop, feature_name="env")
        self.assertEqual(ev_rev.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(ev_rev.ref_comparison, ORF_REF_DISRUPTED_HAP_RESTORED)
        self.assertEqual(ev_rev.orf_aa_len, 200)
        self.assertEqual(ev_rev.ref_aa_len, 110)
        self.assertEqual(ev_rev.premature_stop_count, 0)
        self.assertEqual(ev_rev.frameshift_count, 0)

        # Also test whole-locus bidirectional mode where truncated ref fragment (110 aa) >= min_aa_len!
        flank = "CCCTAAGGGTGA" * 15
        ev_locus_list = evaluate_locus_orfs(
            flank + intact_orf + flank,
            flank + ref_with_stop + flank,
            min_aa_len=100,
            strands=("+",),
        )
        self.assertTrue(
            any(
                e.orf_status == ORF_STATUS_INTACT
                and e.ref_comparison == ORF_REF_DISRUPTED_HAP_RESTORED
                and e.orf_aa_len == 200
                for e in ev_locus_list
            ),
            f"Expected Ref_Disrupted_Hap_Restored in locus evaluations, got {ev_locus_list}",
        )

        # B. Frameshift-restoring indel (GRCh38 has 1-bp deletion at nt 180; haplotype has the intact base!)
        ref_with_del = intact_orf[:180] + intact_orf[181:]
        ev_fs_restore = evaluate_feature_orf(intact_orf, ref_with_del, feature_name="gag")
        self.assertEqual(ev_fs_restore.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(ev_fs_restore.ref_comparison, ORF_REF_DISRUPTED_HAP_RESTORED)
        self.assertEqual(ev_fs_restore.orf_aa_len, 200)
        self.assertEqual(ev_fs_restore.frameshift_count, 0)

        # C. Frameshift-restoring indel (GRCh38 has 1-bp insertion at nt 210; haplotype deletes it to restore ORF!)
        ref_with_ins = intact_orf[:210] + "A" + intact_orf[210:]
        ev_fs_restore2 = evaluate_feature_orf(intact_orf, ref_with_ins, feature_name="pol")
        self.assertEqual(ev_fs_restore2.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(ev_fs_restore2.ref_comparison, ORF_REF_DISRUPTED_HAP_RESTORED)
        self.assertEqual(ev_fs_restore2.frameshift_count, 0)

        # D. Whole-locus mode for frameshift restoration
        ev_locus_fs = evaluate_locus_orfs(
            flank + intact_orf + flank,
            flank + ref_with_del + flank,
            min_aa_len=100,
            strands=("+",),
        )
        self.assertTrue(
            any(
                e.orf_status == ORF_STATUS_INTACT
                and e.ref_comparison == ORF_REF_DISRUPTED_HAP_RESTORED
                for e in ev_locus_fs
            ),
            f"Expected frameshift-restored ORF in whole-locus mode, got {ev_locus_fs}",
        )

        # E. Both ref and hap share the premature stop -> Ref_Disrupted_Hap_Disrupted
        ev_both = evaluate_feature_orf(ref_with_stop, ref_with_stop, feature_name="env")
        self.assertEqual(ev_both.orf_status, ORF_STATUS_DISRUPTED_STOP)
        self.assertEqual(ev_both.ref_comparison, ORF_REF_DISRUPTED_HAP_DISRUPTED)

    def test_intact_fs_end_threshold(self) -> None:
        ref = _make_nonrepetitive_orf(200, seed=404)  # 603 bp (200 aa + TAA)

        # Frameshift at codon 192 (96% >= 95% of ref protein) -> Intact_FS_End (translation-competent!)
        hap_end_fs = ref[: 192 * 3] + "G" + ref[192 * 3 :]
        ev_end = evaluate_feature_orf(hap_end_fs, ref, feature_name="gag")
        self.assertEqual(ev_end.orf_status, ORF_STATUS_INTACT_FS_END)
        self.assertIn(ev_end.orf_status, TRANSLATION_COMPETENT_STATUSES)
        self.assertEqual(ev_end.ref_comparison, ORF_REF_INTACT_HAP_INTACT)

        # Frameshift at codon 180 (90% < 95% of ref protein) -> Disrupted_Frameshift!
        hap_mid_fs = ref[: 180 * 3] + "G" + ref[180 * 3 :]
        ev_mid = evaluate_feature_orf(hap_mid_fs, ref, feature_name="gag")
        self.assertEqual(ev_mid.orf_status, ORF_STATUS_DISRUPTED_FRAMESHIFT)
        self.assertEqual(ev_mid.ref_comparison, ORF_REF_INTACT_HAP_DISRUPTED)

    def test_novel_orf_nonref_or_expanded_solo_ltr_to_provirus(self) -> None:
        # GRCh38 carries only a ~600 bp solo-LTR (no intact ORF >= 100 aa).
        ltr = "TGTGGGGAAAAGCAAGAGTGATAGCCTAGTAACGTAGTAACGTTAG" * 12  # ~552 bp, stop-rich LTR
        proviral_env = _make_nonrepetitive_orf(220, seed=505)
        hap_provirus = ltr + "AAATAG" + proviral_env + "TAGAAA" + ltr

        # Direct feature-level call with ref_state="solo_ltr"
        ev_direct = evaluate_feature_orf(proviral_env, "", feature_name="env", ref_state="solo_ltr")
        self.assertEqual(ev_direct.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(ev_direct.ref_comparison, ORF_NOVEL_IN_NONREF_INSERTION)
        self.assertEqual(ev_direct.ref_aa_len, 0)
        self.assertEqual(ev_direct.nt_identity_vs_ref, "NA")
        self.assertEqual(ev_direct.aa_identity_vs_ref, "NA")

        # Whole-locus evaluation: GRCh38 is solo-LTR sequence, haplotype is full provirus
        evals = evaluate_locus_orfs(
            hap_provirus,
            ltr,
            min_aa_len=100,
            strands=("+",),
            ref_state="provirus",  # even without pre-labeling solo_ltr, alignment cov < 0.3 detects it!
        )
        self.assertEqual(len(evals), 1)
        self.assertEqual(evals[0].orf_status, ORF_STATUS_INTACT)
        self.assertEqual(evals[0].ref_comparison, ORF_NOVEL_IN_NONREF_INSERTION)
        self.assertEqual(evals[0].orf_aa_len, 220)

    def test_coverage_floor_for_identity_na_guard(self) -> None:
        self.assertAlmostEqual(COVERAGE_FLOOR_FOR_IDENTITY, 0.3)
        ref = _make_nonrepetitive_orf(200, seed=606)  # 603 bp

        # Haplotype retains only 20% of reference (40 codons = 120 bp < 30% floor) -> identities MUST be "NA"
        hap_20pct = ref[: 40 * 3]
        ev_low = evaluate_feature_orf(hap_20pct, ref, feature_name="pol")
        self.assertLess(ev_low.ref_coverage, COVERAGE_FLOOR_FOR_IDENTITY)
        self.assertEqual(ev_low.nt_identity_vs_ref, "NA")
        self.assertEqual(ev_low.aa_identity_vs_ref, "NA")
        self.assertEqual(ev_low.orf_status, ORF_STATUS_TRUNCATED)

        # Haplotype retains 50% of reference (100 codons = 300 bp >= 30% floor) -> numeric identities reported
        hap_50pct = ref[: 100 * 3] + "TAA"
        ev_mid = evaluate_feature_orf(hap_50pct, ref, feature_name="pol")
        self.assertGreaterEqual(ev_mid.ref_coverage, COVERAGE_FLOOR_FOR_IDENTITY)
        self.assertNotEqual(ev_mid.nt_identity_vs_ref, "NA")
        self.assertNotEqual(ev_mid.aa_identity_vs_ref, "NA")
        self.assertGreater(float(ev_mid.nt_identity_vs_ref), 0.95)

    def test_long_orf_anchor_accelerated_alignment_and_cli(self) -> None:
        # 540 aa (1623 bp, Syncytin-1 scale) exercises anchor-accelerated align_pairwise (> 250,000 DP cells)
        long_ref = _make_nonrepetitive_orf(540, seed=919)
        long_hap = _mutate_codon(long_ref, 120, "TGG")
        long_hap = _mutate_codon(long_hap, 400, "TTT")
        g_ref, g_hap = align_pairwise(long_ref, long_hap)
        self.assertEqual(len(g_ref), len(g_hap))
        self.assertEqual(g_ref.replace("-", ""), long_ref)
        self.assertEqual(g_hap.replace("-", ""), long_hap)

        ev = evaluate_feature_orf(long_hap, long_ref, feature_name="env")
        self.assertEqual(ev.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(ev.ref_comparison, ORF_REF_INTACT_HAP_INTACT)
        self.assertGreater(float(ev.nt_identity_vs_ref), 0.99)

        # CLI test for orf_caller.main
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            ref_fa = tmp_dir / "ref.fa"
            hap_fa = tmp_dir / "hap.fa"
            out_tsv = tmp_dir / "orf_eval.tsv"
            ref_fa.write_text(f">ref_env\n{long_ref}\n", encoding="utf-8")
            hap_fa.write_text(f">ERVW_LOC|HG002#1 span=1623\n{long_hap}\n", encoding="utf-8")
            rc = orf_mod.main([
                "--hap-fasta", str(hap_fa),
                "--ref-fasta", str(ref_fa),
                "--output-tsv", str(out_tsv),
                "--feature-mode",
            ])
            self.assertEqual(rc, 0)
            rows = read_tsv(out_tsv)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["locus_id"], "ERVW_LOC")
            self.assertEqual(rows[0]["id_full"], "HG002#1")
            self.assertEqual(rows[0]["orf_status"], ORF_STATUS_INTACT)
            self.assertEqual(rows[0]["ref_comparison"], ORF_REF_INTACT_HAP_INTACT)
            # Companion protein FASTA emitted alongside .tsv for HMMER hmmscan handoff
            self.assertTrue((tmp_dir / "orf_eval.faa").is_file())

    def test_mafft_missing_binary_raises_clean_error(self) -> None:
        with self.assertRaises(FileNotFoundError):
            align_with_mafft(
                [("ref", "ATGGCTTAA"), ("hap", "ATGGCCTAA")],
                mafft_bin="nonexistent_mafft_binary_xyz",
            )


class TestDomainAnnotator(unittest.TestCase):
    """Tests for HMMER --domtblout parsing, domain mapping, and nested-TE detection."""

    def test_curated_hmm_profile_mappings(self) -> None:
        # Check all required retroviral and Metaviridae profiles are mapped
        required = {
            "Gag_p10": "gag",
            "Gag_p12": "gag",
            "Gag_p17": "gag",
            "Gag_p24": "gag",
            "Gag_p30": "gag",
            "Gag_MA": "gag",
            "Retro_M": "gag",
            "TLV_gag": "gag",
            "zf-CCHC": "gag",
            "Retrotrans_gag": "capsid",
            "PNMA": "capsid",
            "ARC_capsid": "capsid",
            "RVP": "pro",
            "RVP_2": "pro",
            "Peptidase_A2": "pro",
            "dUTPase": "pro",
            "RVT_1": "pol",
            "RVT_2": "pol",
            "RVT_3": "pol",
            "RNase_H": "pol",
            "rve": "pol",
            "Integrase_DNA": "pol",
            "IN_DBD_C": "pol",
            "TLV_coat": "env",
            "Herv_env": "env",
            "Env_gp70": "env",
            "Syncytin": "env",
            "GP41": "env",
            "HML2_Rec": "rec",
            "HML2_Np9": "np9",
            "HML6_Rec": "rec",
        }
        for prof, expected_feat in required.items():
            self.assertIn(prof, CURATED_HMM_PROFILES)
            self.assertEqual(HMM_PROFILE_TO_FEATURE[prof], expected_feat)
            cls = classify_domain(prof)
            self.assertIsNotNone(cls)
            assert cls is not None
            self.assertEqual(cls.feature_name, expected_feat)

        # Verify Metaviridae vs HERV taxonomic hints
        self.assertEqual(classify_domain("Retrotrans_gag").taxonomic_hint, ELEMENT_CLASS_METAVIRIDAE)
        self.assertEqual(classify_domain("PNMA").taxonomic_hint, ELEMENT_CLASS_METAVIRIDAE)
        self.assertEqual(classify_domain("Herv_env").taxonomic_hint, ELEMENT_CLASS_HERV)
        # Verify Pfam accession fallback
        self.assertEqual(classify_domain("Unrecognized_Name", "PF00078.27").profile_name, "RVT_1")

    def test_hmmscan_domtblout_parsing_and_overlap_resolution(self) -> None:
        domtbl_lines = [
            "#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord",
            "# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target",
            "#------------------- ---------- ----- -------------------- ---------- ----- --------- ------ ----- --- --- --------- --------- ------ ----- ----- ----- ----- ----- ----- ----- ---- ---------------------",
            # Polyprotein ORF with 3 non-overlapping pol domains AND one weaker overlapping RVT_2 on the RVT_1 span
            "RVT_1                PF00078.27   222 HG002_pol_orf1       -            956   1.2e-60  204.5   0.1   1   1   1.0e-63   2.5e-60  203.8   0.1     1   220    50   270    48   272 0.98 Reverse transcriptase (RNA-dependent DNA polymerase)",
            "RVT_2                PF07727.14   200 HG002_pol_orf1       -            956   4.5e-12   45.2   0.0   1   1   1.0e-15   8.0e-12   44.5   0.0     5   190    55   260    52   265 0.89 Reverse transcriptase family 2",
            "RNase_H              PF00075.24   140 HG002_pol_orf1       -            956   3.1e-35  121.0   0.0   1   1   2.0e-38   6.2e-35  120.2   0.0     2   138   350   490   348   492 0.96 RNase H domain",
            "rve                  PF00665.26   120 HG002_pol_orf1       -            956   8.0e-40  136.4   0.0   1   1   5.0e-43   1.4e-39  135.7   0.0     1   119   650   770   648   772 0.97 Integrase core domain",
            # Metaviridae PNMA / Retrotrans_gag ORF
            "PNMA                 PF12345.1    280 HG002_pnma2_orf1     -            364   2.0e-90  302.1   0.0   1   1   1.0e-93   3.0e-90  301.5   0.0     1   278    40   320    38   325 0.99 Paraneoplastic Ma antigen capsid",
            "Retrotrans_gag       PF03732.17   110 HG002_pnma2_orf1     -            364   1.0e-10   41.0   0.0   1   1   1.0e-13   2.0e-10   40.5   0.0     1   105    60   165    58   170 0.91 Retrotransposon gag protein",
            # HERV Env ORF
            "Herv_env             GEVE_ENV01   520 HG002_env_orf1       -            538   5.0e-150 500.2   0.2   1   1   1.0e-153  7.0e-150 499.8   0.2     1   518    10   530     8   534 0.99 HERV envelope glycoprotein multi word desc",
            # High E-value noise hit filtered out
            "Gag_p10              PF02337.18    85 HG002_env_orf1       -            538   2.5e-01   10.2   0.1   1   1   1.0e-02   3.0e-01    9.8   0.1     1    50    15    65    12    70 0.65 Low significance noise",
            "# Program:         hmmscan",
        ]

        hits = parse_domtblout(domtbl_lines, program="auto")
        self.assertEqual(len(hits), 8)
        self.assertEqual(hits[0].description, "Reverse transcriptase (RNA-dependent DNA polymerase)")

        resolved = resolve_overlapping_hits(hits, max_ievalue=1e-5)
        # Pol ORF keeps RVT_1, RNase_H, rve in N->C order; drops weaker overlapping RVT_2
        pol_profiles = [h.profile_name for h in resolved["HG002_pol_orf1"]]
        self.assertEqual(pol_profiles, ["RVT_1", "RNase_H", "rve"])

        # PNMA ORF resolves overlapping Retrotrans_gag vs PNMA in favor of stronger PNMA
        self.assertEqual([h.profile_name for h in resolved["HG002_pnma2_orf1"]], ["PNMA"])

        # Env ORF keeps Herv_env and drops 0.30 E-value noise
        self.assertEqual([h.profile_name for h in resolved["HG002_env_orf1"]], ["Herv_env"])

        summaries = summarize_orf_domains(resolved)
        self.assertEqual(summaries["HG002_pol_orf1"].primary_feature, "pol")
        self.assertEqual(summaries["HG002_pol_orf1"].domain_hits_str, "RVT_1;RNase_H;rve")
        self.assertEqual(summaries["HG002_pnma2_orf1"].primary_feature, "capsid")
        self.assertEqual(summaries["HG002_pnma2_orf1"].taxonomic_hint, ELEMENT_CLASS_METAVIRIDAE)
        self.assertEqual(summaries["HG002_env_orf1"].primary_feature, "env")
        self.assertEqual(summaries["HG002_env_orf1"].taxonomic_hint, ELEMENT_CLASS_HERV)

        # CLI smoke test for domain_annotator.main parse-domtblout
        with tempfile.TemporaryDirectory() as tmp:
            dom_in = Path(tmp) / "hits.domtblout"
            dom_out = Path(tmp) / "summary.tsv"
            dom_in.write_text("\n".join(domtbl_lines) + "\n", encoding="utf-8")
            rc = dom_mod.main([
                "parse-domtblout",
                "--domtblout", str(dom_in),
                "--output-tsv", str(dom_out),
            ])
            self.assertEqual(rc, 0)
            out_rows = read_tsv(dom_out)
            self.assertEqual(len(out_rows), 3)

    def test_hmmsearch_domtblout_orientation(self) -> None:
        # In hmmsearch, target_name = ORF sequence and query_name = HMM profile
        hmmsearch_lines = [
            "# Program:         hmmsearch",
            "HG002_rtl1_orf1      -            450 Retrotrans_gag       PF03732.17   110   1.0e-30  105.0   0.0   1   1   1.0e-33   2.0e-30  104.5   0.0     1   108    50   160    48   165 0.95 RTL1 candidate ORF",
        ]
        hits = parse_domtblout(hmmsearch_lines, program="auto")
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0].orf_id, "HG002_rtl1_orf1")
        self.assertEqual(hits[0].profile_name, "Retrotrans_gag")
        self.assertEqual(hits[0].feature_name, "capsid")

    def test_run_hmmer_scan_missing_binary_fails_cleanly(self) -> None:
        with self.assertRaises(FileNotFoundError):
            run_hmmer_scan(
                {"orf_1": "M" + "A" * 120},
                "/tmp/nonexistent_db.hmm",
                hmmer_bin="nonexistent_hmmscan_xyz",
            )

    def test_nested_alu_and_line1_mosaic_flagging(self) -> None:
        # Ancient HERV-H locus at chr1:10000-18000 containing its own LTR7/HERVH-int plus nested AluY & L1PA2
        intervals = [
            TEInterval("chr1", 10000, 10450, "LTR7", "LTR/ERV1", "+"),
            TEInterval("chr1", 10450, 13000, "HERVH-int", "LTR/ERV1", "+"),
            TEInterval("chr1", 13000, 13305, "AluY", "SINE/Alu", "-"),
            TEInterval("chr1", 13305, 15500, "HERVH-int", "LTR/ERV1", "+"),
            TEInterval("chr1", 15500, 16920, "L1PA2", "LINE/L1", "+"),
            TEInterval("chr1", 17550, 18000, "LTR7", "LTR/ERV1", "+"),
            # Flanking Alu outside locus should NOT be flagged
            TEInterval("chr1", 9500, 9800, "AluSx", "SINE/Alu", "+"),
        ]
        res = detect_nested_tes(
            10000,
            18000,
            intervals,
            locus_chrom="chr1",
            own_rmsk_names=["LTR7", "HERVH-int"],
        )
        self.assertTrue(res.nested_te_detected)
        self.assertIn("SINE/Alu:AluY(305bp)", res.nested_te_summary)
        self.assertIn("LINE/L1:L1PA2(1420bp)", res.nested_te_summary)
        self.assertNotIn("LTR7", res.nested_te_summary)
        self.assertNotIn("HERVH-int", res.nested_te_summary)
        self.assertNotIn("AluSx", res.nested_te_summary)
        self.assertEqual(res.total_nested_bp, 1725)

        # RepeatMasker .out parser test
        with tempfile.TemporaryDirectory() as tmp:
            rmsk_out = Path(tmp) / "test.out"
            rmsk_out.write_text(
                "   SW   perc perc perc  query     position in query           matching       repeat              position in repeat\n"
                "score   div. del. ins.  sequence  begin    end      (left)    repeat         class/family      begin  end    (left)   ID\n\n"
                " 2200    6.5  0.0  0.0  chr1      13001   13305  (100000) C  AluY           SINE/Alu            (1)   305     1   1\n",
                encoding="utf-8",
            )
            parsed = parse_repeatmasker_out(rmsk_out)
            self.assertEqual(len(parsed), 1)
            self.assertEqual(parsed[0].start, 13000)
            self.assertEqual(parsed[0].end, 13305)
            self.assertEqual(parsed[0].te_name, "AluY")
            self.assertEqual(parsed[0].strand, "-")


class TestCuratedGeneModels(unittest.TestCase):
    """Tests for curated gene-model registry, multi-exon splicing, and programmed frameshifts."""

    def test_registry_completeness_and_taxonomic_separation(self) -> None:
        expected_hervs = [
            "ERVW-1", "ERVFRD-1", "ERV3-1", "ERVH48-1", "ERVFC1-1",
            "ERVV-1", "ERVV-2", "ERVPABLB", "ERVT", "HML-2", "HML-6",
        ]
        expected_metaviridae = [
            "PNMA1", "PNMA2", "PNMA3", "MOAP1", "PNMA5",
            "PNMA6A", "PNMA6E", "PNMA6F", "PNMA8A", "PNMA8B", "PNMA8C",
            "PEG10", "RTL1", "ARC",
        ]
        for sym in expected_hervs:
            m = get_gene_model(sym)
            self.assertIsNotNone(m, f"Missing HERV gene model: {sym}")
            assert m is not None
            self.assertEqual(m.element_class, ELEMENT_CLASS_HERV)

        for sym in expected_metaviridae:
            m = get_gene_model(sym)
            self.assertIsNotNone(m, f"Missing Metaviridae gene model: {sym}")
            assert m is not None
            self.assertEqual(m.element_class, ELEMENT_CLASS_METAVIRIDAE)

        # Alias lookups and specific biological notes
        self.assertEqual(get_gene_model("Syncytin-1").gene_symbol, "ERVW-1")
        self.assertEqual(get_gene_model("Syncytin-2").gene_symbol, "ERVFRD-1")
        self.assertEqual(get_gene_model("Suppressyn").gene_symbol, "ERVH48-1")
        self.assertEqual(get_gene_model("PNMA4").gene_symbol, "MOAP1")
        self.assertIn("rs140702765", get_gene_model("ERV3-1").polymorphic_caveats)
        self.assertIn("R393*", get_gene_model("ERV3-1").polymorphic_caveats)
        self.assertTrue(get_gene_model("PEG10").has_programmed_frameshift())
        self.assertTrue(get_gene_model("HML-2").has_programmed_frameshift())

        # Export registry CLI smoke test for gene_models.main
        with tempfile.TemporaryDirectory() as tmp:
            reg_tsv = Path(tmp) / "registry.tsv"
            rc = gm_mod.main(["export-registry", "--output-tsv", str(reg_tsv)])
            self.assertEqual(rc, 0)
            rows = read_tsv(reg_tsv)
            self.assertEqual(len(rows), len(CURATED_GENE_MODELS))

        # Type-I Delta292 Pol positive-control caveat
        self.assertEqual(
            evaluate_hml2_type1_pol_caveat(ORF_STATUS_INTACT, ORF_STATUS_INTACT),
            ("altered_readthrough", "type1_delta292_env_readthrough"),
        )
        self.assertEqual(
            evaluate_hml2_type1_pol_caveat(ORF_STATUS_INTACT, ORF_STATUS_DISRUPTED_STOP)[0],
            "not_compatible",
        )

    def test_spliced_cds_extraction_plus_and_minus_strands(self) -> None:
        # Construct synthetic 2-exon spliced Rec-like gene on '+' strand:
        # exon1 = ATG + 29 sense codons (90 bp), intron = GT...AG (60 bp), exon2 = 20 sense codons + TGA (63 bp)
        full_cds = _make_nonrepetitive_orf(50, include_stop=True, seed=707)  # 153 bp (50 aa + TAA)
        ex1 = full_cds[:90]
        ex2 = full_cds[90:]
        intron = "GT" + ("ACGT" * 14) + "AG"
        locus_plus = "AAAA" + ex1 + intron + ex2 + "TTTT"
        ex1_coords = (4, 4 + len(ex1))
        ex2_coords = (4 + len(ex1) + len(intron), 4 + len(ex1) + len(intron) + len(ex2))

        res_plus = extract_spliced_cds(locus_plus, [ex1_coords, ex2_coords], strand="+")
        self.assertEqual(res_plus.cds_dna, full_cds)
        self.assertEqual(len(res_plus.protein), 50)
        self.assertTrue(res_plus.canonical_splice_sites_ok)
        self.assertEqual(res_plus.intron_splice_sites, (("GT", "AG"),))

        # Now place the exact same spliced gene on the '-' strand!
        locus_minus = reverse_complement(locus_plus)
        L = len(locus_minus)
        m_ex1 = (L - ex1_coords[1], L - ex1_coords[0])
        m_ex2 = (L - ex2_coords[1], L - ex2_coords[0])

        res_minus = extract_spliced_cds(locus_minus, [m_ex2, m_ex1], strand="-")
        self.assertEqual(res_minus.cds_dna, full_cds)
        self.assertEqual(res_minus.protein, res_plus.protein)
        self.assertTrue(res_minus.canonical_splice_sites_ok)
        self.assertEqual(res_minus.intron_splice_sites, (("GT", "AG"),))

    def test_programmed_frameshift_peg10_and_hml2(self) -> None:
        # Build realistic PEG10 RF1/RF2 locus with canonical -1 slippery heptamer GGGAAAC.
        # Upstream RF1 (frame 0): ATG + 39 sense codons = 120 bp, then codon [117..120) ends with 'G',
        # so heptamer 'GGGAAAC' sits at [119..126), ending on frame-0 codon boundary 126 (126 % 3 == 0)!
        # After 126: RF1 continues 4 codons to its RF1 stop at [138..141) = TAA.
        # Meanwhile RF2 is in -1 frame (frame 2: starts at 125 = 'C', the last base of GGGAAAC!):
        # Note that at 125, 'C' + 'AA' = CAA (Gln) etc., reading past RF1's stop out of frame for 50 codons + TGA!
        rf1_prefix = _make_nonrepetitive_orf(39, include_stop=False, seed=808)  # 117 bp (codons 0..38)
        # Codon 39 = AAG (ends with G at index 119 -> base 0 of GGGAAAC!)
        # Codon 40 = GGA (indices 120..123)
        # Codon 41 = AAC (indices 123..126) -> [119..126) == "GGGAAAC"!
        slip_block = "AAGGGAAAC"
        # After index 126, RF1 frame 0 gets 2 codons + TAA stop:
        # Let bases [126..135) = "GCTGCTTAA" -> in RF1 frame 0: GCT (A), GCT (A), TAA (*).
        # Check what RF2 (-1 frame starting at index 125 = 'C') reads over [125..135):
        # [125..128) = "CGC" (R), [128..131) = "TGC" (C), [131..134) = "TTA" (L), [134] = "A"
        # Notice RF2 sails right past RF1's TAA stop without stopping!
        rf2_tail_codons = _make_nonrepetitive_orf(50, include_stop=True, seed=909)[3:]  # 49 sense + TAA
        # Need 2 bases after index 134 ('A') to finish codon [134..137), e.g., "AG" -> AAG (K)
        seq = rf1_prefix + slip_block + "GCTGCTTAA" + "AG" + rf2_tail_codons

        up_range = (0, 126 + 9)            # RF1: [0, 135) ends at TAA
        dn_range = (125, len(seq))         # RF2: [125, end) in -1 frame (125 % 3 == 2)
        peg10_spec = get_gene_model("PEG10").programmed_frameshifts[0]

        res = evaluate_programmed_frameshift(
            seq,
            peg10_spec,
            upstream_range=up_range,
            downstream_range=dn_range,
            ref_seq=seq,
        )
        self.assertTrue(res.frameshift_is_programmed)
        self.assertTrue(res.is_programmed_shift_intact)
        self.assertTrue(res.slip_site_found)
        self.assertEqual(res.slip_site_seq, "GGGAAAC")
        self.assertEqual(res.slip_site_pos, 119)
        self.assertEqual(res.upstream_status, ORF_STATUS_INTACT)
        self.assertEqual(res.fusion_status, ORF_STATUS_INTACT)
        # Never miscalled as Disrupted_Frameshift!
        self.assertNotEqual(res.fusion_status, ORF_STATUS_DISRUPTED_FRAMESHIFT)
        self.assertEqual(len(res.upstream_protein), 44)  # 39 + 3 + 2 sense codons before TAA
        self.assertGreater(len(res.fusion_protein), 90)  # RF1 (42 aa) + RF2 (53 aa) = 95 aa
        self.assertIsNotNone(res.ref_evaluation)
        assert res.ref_evaluation is not None
        self.assertEqual(res.ref_evaluation.orf_status, ORF_STATUS_INTACT)
        self.assertEqual(res.ref_evaluation.ref_comparison, ORF_REF_INTACT_HAP_INTACT)
        self.assertEqual(res.ref_evaluation.frameshift_count, 0)

        # Mutate slippery site GGGAAAC -> GCGACAC -> Slip_Site_Disrupted!
        mutated_slip = seq[:120] + "CGACA" + seq[125:]
        res_bad_slip = evaluate_programmed_frameshift(
            mutated_slip,
            peg10_spec,
            upstream_range=up_range,
            downstream_range=dn_range,
        )
        self.assertFalse(res_bad_slip.is_programmed_shift_intact)
        self.assertFalse(res_bad_slip.slip_site_found)
        self.assertEqual(res_bad_slip.fusion_status, "Slip_Site_Disrupted")

        # HML-2 Pro->Pol programmed -1 frameshift at TTTAAAC
        hml2_pro_pol = get_gene_model("HML-2").programmed_frameshifts[1]
        pro_prefix = _make_nonrepetitive_orf(30, include_stop=False, seed=313)  # 90 bp
        # Codon 30 = AAT (ends with T at 92 -> base 0 of TTTAAAC), codon 31 = TTA, codon 32 = AAC -> [92..99) = TTTAAAC
        pro_pol_seq = pro_prefix + "AATTTAAAC" + "GCTGCTTAA" + "AG" + _make_nonrepetitive_orf(40, include_stop=True, seed=414)[3:]
        res_hml2 = evaluate_programmed_frameshift(
            pro_pol_seq,
            hml2_pro_pol,
            upstream_range=(0, 99 + 9),
            downstream_range=(98, len(pro_pol_seq)),
        )
        self.assertTrue(res_hml2.is_programmed_shift_intact)
        self.assertEqual(res_hml2.slip_site_seq, "TTTAAAC")
        self.assertEqual(res_hml2.fusion_status, ORF_STATUS_INTACT)


class TestCombineAndQC(unittest.TestCase):
    """End-to-end tests for combine.py QC flagging, fail-closed denominators, and taxonomic stratification."""

    def test_qc_flags_individual_triggers(self) -> None:
        # N_RUN >= 20 bp
        flags, ok = evaluate_qc_flags(
            presence_call="present",
            structural_state=PRESENT_PROVIRUS,
            max_n_run_bp=25,
            extracted_span=9000,
            ref_gap=9000,
            span_delta=0,
            nt_identity_vs_ref="0.9900",
            aa_identity_vs_ref="0.9900",
            ref_aa_len=500,
            ref_comparison=ORF_REF_INTACT_HAP_INTACT,
        )
        self.assertIn(QC_FLAG_N_RUN, flags)
        self.assertFalse(ok)

        # Legitimate solo-LTR -> provirus expansion (+8400 bp) should NOT trigger SPAN_OUTLIER or LOW_IDENTITY_COVERAGE!
        flags_exp, ok_exp = evaluate_qc_flags(
            presence_call="present",
            structural_state=PRESENT_PROVIRUS,
            ref_state="solo_ltr",
            extracted_span=9368,
            ref_gap=968,
            span_delta=8400,
            nt_identity_vs_ref="NA",
            aa_identity_vs_ref="NA",
            ref_aa_len=0,
            ref_comparison=ORF_NOVEL_IN_NONREF_INSERTION,
        )
        self.assertNotIn(QC_FLAG_SPAN_OUTLIER, flags_exp)
        self.assertNotIn(QC_FLAG_LOW_IDENTITY_COVERAGE, flags_exp)
        self.assertTrue(ok_exp)

        # Unexplained huge span on a provirus locus -> SPAN_OUTLIER
        flags_out, ok_out = evaluate_qc_flags(
            presence_call="present",
            structural_state=PRESENT_PROVIRUS,
            ref_state="provirus",
            extracted_span=32000,
            ref_gap=9000,
            span_delta=23000,
            nt_identity_vs_ref="0.9900",
            aa_identity_vs_ref="0.9900",
            ref_aa_len=500,
            ref_comparison=ORF_REF_INTACT_HAP_INTACT,
        )
        self.assertIn(QC_FLAG_SPAN_OUTLIER, flags_out)
        self.assertFalse(ok_out)

        # Segdup with abnormal span -> SEGDUP_MULTI_COPY
        flags_sd, ok_sd = evaluate_qc_flags(
            presence_call="present",
            structural_state=PRESENT_MULTI_COPY,
            ref_state="host_gene",
            segdup_flag="true",
            extracted_span=6500,
            ref_gap=2000,
            span_delta=4500,
            id_full="HG002#1_alt1",
            nt_identity_vs_ref="0.9900",
            aa_identity_vs_ref="0.9900",
            ref_aa_len=399,
            ref_comparison=ORF_REF_INTACT_HAP_INTACT,
        )
        self.assertIn(QC_FLAG_SEGDUP_MULTI_COPY, flags_sd)
        self.assertFalse(ok_sd)

        # LOW_IDENTITY_COVERAGE on reference-compared coding feature
        flags_cov, ok_cov = evaluate_qc_flags(
            presence_call="present",
            structural_state=PRESENT_PROVIRUS,
            ref_state="provirus",
            extracted_span=9000,
            ref_gap=9000,
            span_delta=0,
            ref_coverage=0.18,
            nt_identity_vs_ref="NA",
            aa_identity_vs_ref="NA",
            ref_aa_len=500,
            ref_comparison=ORF_REF_INTACT_HAP_DISRUPTED,
        )
        self.assertIn(QC_FLAG_LOW_IDENTITY_COVERAGE, flags_cov)
        self.assertFalse(ok_cov)

        # NESTED_TE_PRESENT warning keeps qc_pass=True by default
        flags_te, ok_te = evaluate_qc_flags(
            presence_call="present",
            structural_state=PRESENT_PROVIRUS,
            nested_te_detected=True,
            extracted_span=9305,
            ref_gap=9000,
            span_delta=305,
            nt_identity_vs_ref="0.9800",
            aa_identity_vs_ref="0.9800",
            ref_aa_len=500,
            ref_comparison=ORF_REF_INTACT_HAP_INTACT,
        )
        self.assertIn(QC_FLAG_NESTED_TE_PRESENT, flags_te)
        self.assertTrue(ok_te)

    def test_end_to_end_combine_denominators_and_taxonomic_stratification(self) -> None:
        catalog = [
            LocusRecord(
                locus_id="HERVK_HML2_19p12b",
                chrom="chr19", start=20000000, end=20009471, strand="+", ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV, retroviral_class="Class_II",
                family="HERV-K", subfamily="HML-2", gene_symbol="",
                ref_state="provirus", expected_domains="gag;env", segdup_flag="false",
            ),
            LocusRecord(
                locus_id="HERVK_SOLO_EXPANDED_1q22",
                chrom="chr1", start=155000000, end=155000968, strand="+", ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV, retroviral_class="Class_II",
                family="HERV-K", subfamily="HML-2", gene_symbol="",
                ref_state="solo_ltr", expected_domains="env", segdup_flag="false",
            ),
            LocusRecord(
                locus_id="HERVW_ERVW1",
                chrom="chr7", start=92468380, end=92477946, strand="-", ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV, retroviral_class="Class_I",
                family="HERV-W", subfamily="HERVW", gene_symbol="ERVW-1",
                ref_state="provirus", expected_domains="env", segdup_flag="false",
            ),
            LocusRecord(
                locus_id="META_PNMA2",
                chrom="chr8", start=26504000, end=26506000, strand="-", ref_build="GRCh38",
                element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
                family="PNMA", subfamily="PNMA2", gene_symbol="PNMA2",
                ref_state="host_gene", expected_domains="capsid", segdup_flag="false",
            ),
            LocusRecord(
                locus_id="META_PEG10",
                chrom="chr7", start=94656325, end=94669695, strand="+", ref_build="GRCh38",
                element_class=ELEMENT_CLASS_METAVIRIDAE, retroviral_class="Ty3_Gypsy_Metaviridae",
                family="SIRH_RTL", subfamily="PEG10", gene_symbol="PEG10",
                ref_state="host_gene", expected_domains="capsid;pro", segdup_flag="false",
            ),
        ]

        def _m_row(
            locus_id: str, sample_id: str, hap: str, status: str, detail: str,
            ref_gap: int, span: int,
        ) -> Dict[str, object]:
            return {
                "locus_id": locus_id,
                "sample_id": sample_id,
                "haplotype": hap,
                "id_full": f"{sample_id}#{hap}",
                "ref_build": "GRCh38",
                "extraction_status": status,
                "status_detail": detail,
                "contig": "ctg1",
                "qstart": 1000,
                "qend": 1000 + span,
                "inner_lo": 1500,
                "inner_hi": 1500 + span,
                "strand": "+",
                "ref_gap": ref_gap,
                "extracted_span": span,
                "span_delta": span - ref_gap,
                "anchor_flank_bp": 500,
                "used_bam_prior": "false",
                "fasta_path": "/tmp/a.fa",
                "seq_header": f"{sample_id}#{hap}",
            }

        # At HERVK_HML2_19p12b: 4 haplotypes total:
        #   - HG002#1: OK (present, Ref_Disrupted_Hap_Restored!)
        #   - HG002#2: Insertion_Absent (biological non-carrier)
        #   - HG003#1: FAIL_both_anchors (Technical_Error! MUST NOT enter absence denominator!)
        #   - HG003#2: OK (present, Ref_Intact_Hap_Disrupted with N_RUN >= 20 bp)
        # Therefore: n_total=4, n_technical_error=1, n_interrogated=3, n_present=2, n_biological_absent=1
        # biological_absence_frequency = 1/3 = 0.3333 (NOT 2/4 = 0.5000!)
        # presence_frequency = 2/3 = 0.6667!
        manifest_rows = [
            _m_row("HERVK_HML2_19p12b", "HG002", "1", "OK", "ok_batch_pair", 9471, 9471),
            _m_row("HERVK_HML2_19p12b", "HG002", "2", "Empty_Preintegration_Site", "empty_site_verified", 9471, 6),
            _m_row("HERVK_HML2_19p12b", "HG003", "1", "FAIL_both_anchors", "anchor_alignment_missing", 9471, 0),
            _m_row("HERVK_HML2_19p12b", "HG003", "2", "OK", "ok_batch_pair", 9471, 9471),
            # Solo-LTR expanded locus: HG002#1 carries full provirus with novel intact ORF!
            _m_row("HERVK_SOLO_EXPANDED_1q22", "HG002", "1", "OK", "ok_batch_pair", 968, 9368),
            # ERVW-1: HG002#1 present intact HERV-W env
            _m_row("HERVW_ERVW1", "HG002", "1", "OK", "ok_batch_pair", 9566, 9566),
            # PNMA2 (Metaviridae): HG002#1 present intact capsid
            _m_row("META_PNMA2", "HG002", "1", "OK", "ok_batch_pair", 2000, 2000),
            # PEG10 (Metaviridae): HG002#1 present intact capsid + pro (programmed -1 shift)
            _m_row("META_PEG10", "HG002", "1", "OK", "ok_batch_pair", 13370, 13370),
            # Missing ORF output for an OK extraction -> fail-closed Technical_Error!
            _m_row("META_PNMA2", "HG003", "1", "OK", "ok_batch_pair", 2000, 2000),
        ]

        orf_rows = [
            {
                "locus_id": "HERVK_HML2_19p12b",
                "id_full": "HG002#1",
                "sample_id": "HG002",
                "haplotype": "1",
                "structural_state": PRESENT_PROVIRUS,
                "feature_name": "env",
                "annotation_source": "hmmer_domain",
                "orf_status": ORF_STATUS_INTACT,
                "ref_comparison": ORF_REF_DISRUPTED_HAP_RESTORED,
                "orf_aa_len": 699,
                "ref_aa_len": 350,
                "aa_len_ratio": "1.9971",
                "nt_identity_vs_ref": "0.9950",
                "aa_identity_vs_ref": "0.9920",
                "nonsyn_count": 2,
                "premature_stop_count": 0,
                "frameshift_count": 0,
                "hmmer_domain_hit": "Herv_env",
                "hmmer_evalue": "1.00e-120",
                "max_n_run_bp": 0,
            },
            {
                "locus_id": "HERVK_HML2_19p12b",
                "id_full": "HG003#2",
                "sample_id": "HG003",
                "haplotype": "2",
                "structural_state": PRESENT_PROVIRUS,
                "feature_name": "env",
                "annotation_source": "hmmer_domain",
                "orf_status": ORF_STATUS_DISRUPTED_STOP,
                "ref_comparison": ORF_REF_INTACT_HAP_DISRUPTED,
                "orf_aa_len": 250,
                "ref_aa_len": 699,
                "aa_len_ratio": "0.3577",
                "nt_identity_vs_ref": "0.9900",
                "aa_identity_vs_ref": "0.9850",
                "nonsyn_count": 3,
                "premature_stop_count": 1,
                "frameshift_count": 0,
                "hmmer_domain_hit": "Herv_env",
                "hmmer_evalue": "2.00e-80",
                "max_n_run_bp": 30,  # triggers N_RUN!
            },
            {
                "locus_id": "HERVK_SOLO_EXPANDED_1q22",
                "id_full": "HG002#1",
                "sample_id": "HG002",
                "haplotype": "1",
                "structural_state": PRESENT_PROVIRUS,
                "feature_name": "env",
                "annotation_source": "hmmer_domain",
                "orf_status": ORF_STATUS_INTACT,
                "ref_comparison": ORF_NOVEL_IN_NONREF_INSERTION,
                "orf_aa_len": 699,
                "ref_aa_len": 0,
                "aa_len_ratio": "NA",
                "nt_identity_vs_ref": "NA",
                "aa_identity_vs_ref": "NA",
                "nonsyn_count": 0,
                "premature_stop_count": 0,
                "frameshift_count": 0,
                "hmmer_domain_hit": "Herv_env",
                "hmmer_evalue": "3.00e-115",
            },
            {
                "locus_id": "HERVW_ERVW1",
                "id_full": "HG002#1",
                "sample_id": "HG002",
                "haplotype": "1",
                "structural_state": PRESENT_PROVIRUS,
                "feature_name": "env",
                "annotation_source": "curated_gene_model",
                "orf_status": ORF_STATUS_INTACT,
                "ref_comparison": ORF_REF_INTACT_HAP_INTACT,
                "orf_aa_len": 538,
                "ref_aa_len": 538,
                "aa_len_ratio": "1.0000",
                "nt_identity_vs_ref": "0.9990",
                "aa_identity_vs_ref": "1.0000",
                "nonsyn_count": 0,
                "premature_stop_count": 0,
                "frameshift_count": 0,
                "hmmer_domain_hit": "Syncytin",
                "hmmer_evalue": "1.00e-180",
                "nested_te_detected": "true",
                "nested_te_summary": "SINE/Alu:AluY(305bp)",
            },
            {
                "locus_id": "META_PNMA2",
                "id_full": "HG002#1",
                "sample_id": "HG002",
                "haplotype": "1",
                "structural_state": PRESENT_HOST_GENE,
                "feature_name": "capsid",
                "annotation_source": "curated_gene_model",
                "orf_status": ORF_STATUS_INTACT,
                "ref_comparison": ORF_REF_INTACT_HAP_INTACT,
                "orf_aa_len": 364,
                "ref_aa_len": 364,
                "aa_len_ratio": "1.0000",
                "nt_identity_vs_ref": "1.0000",
                "aa_identity_vs_ref": "1.0000",
                "nonsyn_count": 0,
                "premature_stop_count": 0,
                "frameshift_count": 0,
                "hmmer_domain_hit": "PNMA",
                "hmmer_evalue": "1.00e-140",
            },
            {
                "locus_id": "META_PEG10",
                "id_full": "HG002#1",
                "sample_id": "HG002",
                "haplotype": "1",
                "structural_state": PRESENT_HOST_GENE,
                "feature_name": "capsid",
                "annotation_source": "curated_gene_model",
                "orf_status": ORF_STATUS_INTACT,
                "ref_comparison": ORF_REF_INTACT_HAP_INTACT,
                "orf_aa_len": 325,
                "ref_aa_len": 325,
                "aa_len_ratio": "1.0000",
                "nt_identity_vs_ref": "1.0000",
                "aa_identity_vs_ref": "1.0000",
                "nonsyn_count": 0,
                "premature_stop_count": 0,
                "frameshift_count": 0,
                "hmmer_domain_hit": "Retrotrans_gag",
                "hmmer_evalue": "1.00e-90",
            },
            {
                "locus_id": "META_PEG10",
                "id_full": "HG002#1",
                "sample_id": "HG002",
                "haplotype": "1",
                "structural_state": PRESENT_HOST_GENE,
                "feature_name": "pro",
                "annotation_source": "curated_gene_model",
                "orf_status": ORF_STATUS_INTACT,
                "ref_comparison": ORF_REF_INTACT_HAP_INTACT,
                "orf_aa_len": 383,
                "ref_aa_len": 383,
                "aa_len_ratio": "1.0000",
                "nt_identity_vs_ref": "1.0000",
                "aa_identity_vs_ref": "1.0000",
                "nonsyn_count": 0,
                "premature_stop_count": 0,
                "frameshift_count": 0,
                "hmmer_domain_hit": "RVP",
                "hmmer_evalue": "1.00e-60",
            },
        ]

        # Test via full file-based CLI pipeline to verify atomic TSV writing and schemas!
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cat_tsv = tmp_dir / "catalog.tsv"
            man_tsv = tmp_dir / "manifest.tsv"
            orf_tsv = tmp_dir / "orf_results.tsv"
            out_dir = tmp_dir / "out"

            atomic_write_tsv(cat_tsv, [c.to_row() for c in catalog], LOCUS_CATALOG_COLUMNS)
            atomic_write_tsv(man_tsv, manifest_rows, EXTRACTION_MANIFEST_COLUMNS)
            orf_cols = list(dict.fromkeys([k for r in orf_rows for k in r.keys()]))
            atomic_write_tsv(orf_tsv, orf_rows, orf_cols)

            rc = combine_mod.main([
                "--catalog-tsv", str(cat_tsv),
                "--manifest-tsv", str(man_tsv),
                "--orf-input", str(orf_tsv),
                "--out-dir", str(out_dir),
            ])
            self.assertEqual(rc, 0)

            unified = read_tsv(out_dir / "pan_herv_orf_records.tsv")
            locus_sum = read_tsv(out_dir / "pan_herv_locus_summary.tsv")
            donor_burd = read_tsv(out_dir / "pan_herv_donor_burden.tsv")

            # Verify exact column contracts
            self.assertEqual(tuple(unified[0].keys()), ORF_RECORD_COLUMNS)
            self.assertEqual(tuple(locus_sum[0].keys()), LOCUS_SUMMARY_COLUMNS)
            self.assertEqual(tuple(donor_burd[0].keys()), DONOR_BURDEN_COLUMNS)

            # 1. Verify Technical_Error retention with explicit cause & qc_pass=false
            tech_rows = [r for r in unified if r["presence_call"] == "technical_error"]
            self.assertEqual(len(tech_rows), 2)  # HG003#1 FAIL_both_anchors + HG003#1 missing ORF at META_PNMA2
            by_loc_tech = {(r["locus_id"], r["id_full"]): r for r in tech_rows}
            t_anchor = by_loc_tech[("HERVK_HML2_19p12b", "HG003#1")]
            self.assertEqual(t_anchor["structural_state"], TECHNICAL_ERROR)
            self.assertEqual(t_anchor["structural_detail"], "anchor_alignment_missing")
            self.assertEqual(t_anchor["qc_pass"], "false")
            self.assertIn(QC_FLAG_TECHNICAL_ERROR, t_anchor["qc_flags"])

            t_missing_orf = by_loc_tech[("META_PNMA2", "HG003#1")]
            self.assertEqual(t_missing_orf["structural_state"], TECHNICAL_ERROR)
            self.assertIn("MISSING_ORF_OUTPUT", t_missing_orf["structural_detail"])
            self.assertEqual(t_missing_orf["qc_pass"], "false")

            # 2. Verify N_RUN flag on HG003#2 at HERVK_HML2_19p12b
            nrun_row = [r for r in unified if r["locus_id"] == "HERVK_HML2_19p12b" and r["id_full"] == "HG003#2"][0]
            self.assertIn(QC_FLAG_N_RUN, nrun_row["qc_flags"])
            self.assertEqual(nrun_row["qc_pass"], "false")

            # 3. Verify solo-LTR expanded provirus passes QC cleanly
            exp_row = [r for r in unified if r["locus_id"] == "HERVK_SOLO_EXPANDED_1q22"][0]
            self.assertEqual(exp_row["ref_comparison"], ORF_NOVEL_IN_NONREF_INSERTION)
            self.assertEqual(exp_row["qc_pass"], "true")

            # 4. Verify per-locus denominator strictly excludes Technical_Error!
            loc_by_id = {r["locus_id"]: r for r in locus_sum}
            hml2_s = loc_by_id["HERVK_HML2_19p12b"]
            self.assertEqual(int(hml2_s["n_total_haplotypes"]), 4)
            self.assertEqual(int(hml2_s["n_technical_error"]), 1)
            self.assertEqual(int(hml2_s["n_interrogated_haplotypes"]), 3)  # 2 present + 1 absent (NOT 4!)
            self.assertEqual(int(hml2_s["n_biological_absent"]), 1)
            self.assertEqual(int(hml2_s["n_present_haplotypes"]), 2)
            self.assertEqual(hml2_s["biological_absence_frequency"], "0.3333")  # 1/3, NOT 2/4!
            self.assertEqual(hml2_s["presence_frequency"], "0.6667")            # 2/3
            self.assertEqual(int(hml2_s["n_ref_disrupted_hap_restored"]), 1)
            self.assertEqual(int(hml2_s["n_ref_intact_hap_disrupted"]), 1)

            exp_s = loc_by_id["HERVK_SOLO_EXPANDED_1q22"]
            self.assertEqual(int(exp_s["n_novel_orf_expanded"]), 1)
            self.assertEqual(int(exp_s["n_provirus"]), 1)

            pnma2_s = loc_by_id["META_PNMA2"]
            self.assertEqual(int(pnma2_s["n_host_gene"]), 1)
            self.assertEqual(int(pnma2_s["n_technical_error"]), 1)
            self.assertEqual(int(pnma2_s["n_interrogated_haplotypes"]), 1)

            # 5. Verify per-donor ORF burden cleanly separates HERV_Retroviridae and LTR_Retrotransposon_Metaviridae
            burd_by_key = {(r["sample_id"], r["element_class"], r["family"]): r for r in donor_burd}
            self.assertIn(("HG002", ELEMENT_CLASS_HERV, "HERV-K"), burd_by_key)
            self.assertIn(("HG002", ELEMENT_CLASS_HERV, "HERV-W"), burd_by_key)
            self.assertIn(("HG002", ELEMENT_CLASS_METAVIRIDAE, "PNMA"), burd_by_key)
            self.assertIn(("HG002", ELEMENT_CLASS_METAVIRIDAE, "SIRH_RTL"), burd_by_key)

            hg002_hervk = burd_by_key[("HG002", ELEMENT_CLASS_HERV, "HERV-K")]
            self.assertEqual(int(hg002_hervk["n_intact_orfs"]), 2)
            self.assertEqual(int(hg002_hervk["n_intact_env"]), 2)
            self.assertEqual(int(hg002_hervk["n_ref_disrupted_hap_restored"]), 1)
            self.assertEqual(int(hg002_hervk["n_novel_orf_expanded"]), 1)
            self.assertEqual(int(hg002_hervk["n_haplotypes_biological_absent"]), 1)

            hg002_pnma = burd_by_key[("HG002", ELEMENT_CLASS_METAVIRIDAE, "PNMA")]
            self.assertEqual(int(hg002_pnma["n_intact_orfs"]), 1)
            self.assertEqual(int(hg002_pnma["n_intact_capsid"]), 1)
            self.assertEqual(int(hg002_pnma["n_intact_env"]), 0)

            hg002_peg10 = burd_by_key[("HG002", ELEMENT_CLASS_METAVIRIDAE, "SIRH_RTL")]
            self.assertEqual(int(hg002_peg10["n_intact_orfs"]), 2)  # capsid + pro
            self.assertEqual(int(hg002_peg10["n_intact_capsid"]), 1)
            self.assertEqual(int(hg002_peg10["n_intact_pro"]), 1)


if __name__ == "__main__":
    unittest.main()
