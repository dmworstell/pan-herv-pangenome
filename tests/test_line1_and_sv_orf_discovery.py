"""Unit tests for LINE-1 ORF1p/ORF2p support, CDS compaction, dynamic span, and SV-ORF discovery."""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from pan_herv.catalog.build_catalog import (
    build_catalog,
    extract_full_length_line1_from_rmsk,
    parse_gencode_gtf,
    parse_rmsk,
)
from pan_herv.catalog.pilot_sets import select_pilot_loci
from pan_herv.extraction.assembly_extract import AnchorTierMeta, PafHit, select_pair
from pan_herv.extraction.discovery import cluster_and_classify_discoveries
from pan_herv.extraction.repeat_mask import RepeatIndex, RepeatRecord
from pan_herv.extraction.sv_orf_discovery import (
    SVInsertionRecord,
    annotate_sv_insertions,
    annotated_insertions_to_candidates,
    extract_paf_insertions,
    extract_vcf_insertion_alleles,
    parse_hprc_mei_bed,
    translate_insertion_orfs,
)
from pan_herv.orf.combine import combine_records
from pan_herv.orf.domain_annotator import DomainHit, classify_domain
from pan_herv.orf.gene_models import get_gene_model, match_gene_model_for_locus
from pan_herv.schema import (
    DISCOVERY_NONREF_INSERTION,
    DISCOVERY_SOLO_LTR_HIDING_PROVIRUS,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_RETRO,
    LocusRecord,
)


def _make_orf_dna(aa_len: int) -> str:
    """Create a deterministic start-to-stop coding DNA sequence of ``aa_len`` codons."""
    # ATG + (aa_len - 1) GCT (Ala) + TAA
    return "ATG" + ("GCT" * (aa_len - 1)) + "TAA"


class TestLine1AndRetrotransposonSupport(unittest.TestCase):
    def test_line1_gene_models_and_pfam_domain_mappings(self) -> None:
        l1hs = get_gene_model("L1HS")
        self.assertIsNotNone(l1hs)
        assert l1hs is not None
        self.assertEqual(l1hs.element_class, ELEMENT_CLASS_LINE1)
        feat_names = {f.feature_name for f in l1hs.features}
        self.assertEqual(feat_names, {"orf1p", "orf2p"})

        l1td1 = get_gene_model("ECAT11")
        self.assertIsNotNone(l1td1)
        assert l1td1 is not None
        self.assertEqual(l1td1.gene_symbol, "L1TD1")
        self.assertEqual(l1td1.element_class, ELEMENT_CLASS_LINE1)

        m_orf1 = classify_domain("Transposase_22", "PF02994.19")
        self.assertIsNotNone(m_orf1)
        assert m_orf1 is not None
        self.assertEqual(m_orf1.feature_name, "orf1p")
        self.assertEqual(m_orf1.taxonomic_hint, ELEMENT_CLASS_LINE1)

        m_en = classify_domain("Exo_endo_phos_2", "PF14529.11")
        self.assertIsNotNone(m_en)
        assert m_en is not None
        self.assertEqual(m_en.feature_name, "orf2p_en")
        self.assertEqual(m_en.taxonomic_hint, ELEMENT_CLASS_LINE1)

        # Accession fallback when profile name is unfamiliar
        m_acc = classify_domain("Unknown_L1_RBD", "PF02994.99")
        self.assertIsNotNone(m_acc)
        assert m_acc is not None
        self.assertEqual(m_acc.feature_name, "orf1p")

    def test_gencode_giant_intron_cds_envelope_compaction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            gtf = Path(tmp) / "test.gtf"
            # RTL4 with 370 kb UTR intron but compact 900 bp CDS
            gtf.write_text(
                "\n".join(
                    [
                        'chrX\tHAVANA\tgene\t112100000\t112476000\t.\t-\t.\tgene_id "ENSG00000182070.1"; gene_name "RTL4"; gene_type "protein_coding";',
                        'chrX\tHAVANA\tCDS\t112103000\t112103900\t.\t-\t0\tgene_id "ENSG00000182070.1"; gene_name "RTL4";',
                        'chr1\tHAVANA\tgene\t62200000\t62205000\t.\t+\t.\tgene_id "ENSG00000240563.1"; gene_name "L1TD1"; gene_type "protein_coding";',
                        'chr1\tHAVANA\tCDS\t62201000\t62203600\t.\t+\t0\tgene_id "ENSG00000240563.1"; gene_name "L1TD1";',
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            recs = parse_gencode_gtf(gtf, ref_build="GRCh38")
            by_sym = {r.gene_symbol: r for r in recs}
            self.assertIn("RTL4", by_sym)
            self.assertIn("L1TD1", by_sym)

            rtl4 = by_sym["RTL4"]
            # Compacted around CDS [112102999-500, 112103900+500] -> ~1,901 bp, not 376 kb!
            self.assertLess(rtl4.end - rtl4.start, 3000)
            self.assertIn("anchored_on_cds_envelope", rtl4.notes)

            l1td1 = by_sym["L1TD1"]
            self.assertEqual(l1td1.element_class, ELEMENT_CLASS_LINE1)
            self.assertEqual(match_gene_model_for_locus(l1td1).gene_symbol, "L1TD1")

    def test_dynamic_eff_max_span_in_select_pair(self) -> None:
        # Reference locus span is 120 kb (larger than default max_span=80 kb),
        # so select_pair must allow ref_gap + max_ins instead of FAIL_span_too_big.
        meta = AnchorTierMeta(
            locus_id="LONG_HOST_GENE",
            flank_tier=5000,
            a5_start=100000,
            a5_end=105000,
            a3_start=225000,
            a3_end=230000,
            ref_gap=120000,
            chrom="chrX",
            ref_build="GRCh38",
            expected_strand="+",
            a5_name="LONG_HOST_GENE|tier=5000|side=5p",
            a3_name="LONG_HOST_GENE|tier=5000|side=3p",
        )
        h5 = PafHit("LONG_HOST_GENE|tier=5000|side=5p", 5000, 0, 5000, "+", "ctg1", 500000, 100000, 105000, 4980, 5000, 60)
        h3 = PafHit("LONG_HOST_GENE|tier=5000|side=3p", 5000, 0, 5000, "+", "ctg1", 500000, 225500, 230500, 4980, 5000, 60)
        sel = select_pair([h5], [h3], ref_gap=120000, max_span=80000, max_ins=50000)
        self.assertIsNotNone(sel, msg="Expected valid PairSelection for 120kb host gene")
        assert sel is not None
        self.assertEqual(sel.span, 120500)

    def test_build_catalog_include_line1_and_other_retro_and_pilot_selection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            rmsk_bed = tmp_p / "hg38_rmsk.bed"
            # Full-length L1HS (6020 bp), short L1HS fragment (1200 bp, excluded), full-length L1PA2 (5800 bp)
            rmsk_bed.write_text(
                "\n".join(
                    [
                        "chr1\t100000\t106020\tL1HS\t5000\t+\tLINE\tL1",
                        "chr1\t200000\t201200\tL1HS\t1000\t+\tLINE\tL1",
                        "chr2\t300000\t305800\tL1PA2\t4800\t-\tLINE\tL1",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            geve_tsv = tmp_p / "Hsap38.txt"
            geve_tsv.write_text(
                "\n".join(
                    [
                        "ID\tchr\tstart\tend\tstrand\tAA_length\tHMM_profile\tRetroTector\tRepbase",
                        "Hsap38.chr3.1000.3800.+\t3\t1000\t3800\t+\t933\tpol,RVT_1\t.\tL1PA3|LINE/L1",
                        # Regression test: pure LINE-1 with stray RetroTector BLV_Gag hit must stay LINE-1, not HERV!
                        "Hsap38.chr6.10000.12000.-\t6\t10000\t12000\t-\t660\tpol,RVT_1\tGag|d|BLV_Gag_BLVCG\tL1PA2|LINE/L1",
                        # Regression test: LINE-1 RVT_1 overlapping flanking MamGypsy2-LTR must stay LINE-1, not Metaviridae!
                        "Hsap38.chr8.29598799.29600349.-\t8\t29598799\t29600349\t-\t517\tpol,RVT_1\t.\tMamGypsy2-LTR|LTR/Gypsy L1PA3|LINE/L1",
                        "Hsap38.chr4.5000.6500.-\t4\t5000\t6500\t-\t500\tpol,RVT_1\t.\tL2a|LINE/L2",
                        "Hsap38.chr5.8000.9500.+\t5\t8000\t9500\t+\t500\tenv,TLV_coat\t.\tHERVH-int|LTR/ERV1",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            _stitched, rmsk_ivs = parse_rmsk(rmsk_bed, ref_build="GRCh38")
            l1_rmsk = extract_full_length_line1_from_rmsk(
                rmsk_ivs,
                ref_build="GRCh38",
                subfamilies=("L1HS", "L1PA2"),
                min_len_bp=4500,
            )
            self.assertEqual(len(l1_rmsk), 2)
            self.assertEqual({r.subfamily for r in l1_rmsk}, {"L1HS", "L1PA2"})

            recs, summary = build_catalog(
                geve_tsv_path=geve_tsv,
                rmsk_path=rmsk_bed,
                include_line1=True,
                line1_subfamilies=("L1HS", "L1PA2"),
                line1_min_len=4500,
                min_geve_line1_aa=500,
                include_other_retro=True,
                min_other_retro_aa=300,
                ref_build="GRCh38",
            )
            by_cls = summary["by_element_class"]
            self.assertEqual(by_cls.get(ELEMENT_CLASS_LINE1), 5)       # 2 rmsk + 3 gEVE LINE-1 (incl. BLV/MamGypsy2 regressions)
            self.assertEqual(by_cls.get(ELEMENT_CLASS_OTHER_RETRO), 1) # 1 gEVE L2a
            self.assertEqual(by_cls.get(ELEMENT_CLASS_HERV), 1)        # 1 gEVE HERVH
            self.assertEqual(by_cls.get(ELEMENT_CLASS_METAVIRIDAE, 0), 0)

            pilot, pilot_sum = select_pilot_loci(recs, target_size=5)
            self.assertEqual(len(pilot), 5)
            self.assertGreaterEqual(pilot_sum["attribute_coverage"]["line1_retrotransposon"], 2)

    def test_combine_stratified_donor_burden_tracks_line1_orf1p_and_orf2p(self) -> None:
        loci = [
            LocusRecord(
                locus_id="L1HS_chr1_100000",
                chrom="chr1",
                start=100000,
                end=106020,
                strand="+",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_LINE1,
                retroviral_class="NonLTR_LINE1",
                family="LINE-1",
                subfamily="L1HS",
                ref_state="full_length_l1",
                locus_origin="rmsk_line1_full_length",
                expected_domains="orf1p;orf2p_en;pol",
            ),
            LocusRecord(
                locus_id="CURATED_ERVW1",
                chrom="chr7",
                start=92468380,
                end=92477946,
                strand="-",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV,
                retroviral_class="Class_I",
                family="HERV-W",
                subfamily="ERVW-1",
                gene_symbol="ERVW-1",
                ref_state="provirus",
                locus_origin="gencode_curated",
                expected_domains="env",
            ),
        ]
        manifest_rows = [
            {
                "locus_id": "L1HS_chr1_100000",
                "sample_id": "HG00097",
                "haplotype": "hap1",
                "id_full": "HG00097#hap1",
                "ref_build": "GRCh38",
                "extraction_status": "OK",
                "status_detail": "ok",
                "extracted_span": 6020,
                "ref_gap": 6020,
                "span_delta": 0,
            },
            {
                "locus_id": "CURATED_ERVW1",
                "sample_id": "HG00097",
                "haplotype": "hap1",
                "id_full": "HG00097#hap1",
                "ref_build": "GRCh38",
                "extraction_status": "OK",
                "status_detail": "ok",
                "extracted_span": 9500,
                "ref_gap": 9566,
                "span_delta": -66,
            },
        ]
        orf_rows = [
            {
                "locus_id": "L1HS_chr1_100000",
                "sample_id": "HG00097",
                "haplotype": "hap1",
                "id_full": "HG00097#hap1",
                "feature_name": "orf1p",
                "orf_status": "Intact",
                "orf_aa_len": 338,
                "ref_aa_len": 338,
                "hmmer_domain_hit": "Transposase_22",
            },
            {
                "locus_id": "L1HS_chr1_100000",
                "sample_id": "HG00097",
                "haplotype": "hap1",
                "id_full": "HG00097#hap1",
                "feature_name": "orf2p",
                "orf_status": "Intact",
                "orf_aa_len": 1275,
                "ref_aa_len": 1275,
                "hmmer_domain_hit": "Exo_endo_phos;RVT_1",
            },
            {
                "locus_id": "CURATED_ERVW1",
                "sample_id": "HG00097",
                "haplotype": "hap1",
                "id_full": "HG00097#hap1",
                "feature_name": "env",
                "orf_status": "Intact",
                "orf_aa_len": 538,
                "ref_aa_len": 538,
                "hmmer_domain_hit": "TLV_coat",
            },
        ]

        _unified, _locus_sum, burden_rows = combine_records(loci, manifest_rows, orf_rows)
        by_cls = {r["element_class"]: r for r in burden_rows}
        self.assertIn(ELEMENT_CLASS_LINE1, by_cls)
        self.assertIn(ELEMENT_CLASS_HERV, by_cls)
        self.assertEqual(int(by_cls[ELEMENT_CLASS_LINE1]["n_intact_orf1p"]), 1)
        self.assertEqual(int(by_cls[ELEMENT_CLASS_LINE1]["n_intact_orf2p"]), 1)
        self.assertEqual(int(by_cls[ELEMENT_CLASS_HERV]["n_intact_env"]), 1)
        self.assertEqual(int(by_cls[ELEMENT_CLASS_HERV]["n_intact_orf1p"]), 0)


class TestSVORFDiscovery(unittest.TestCase):
    def test_parse_hprc_mei_bed_herv_and_line1(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bed = Path(tmp) / "washu_mei.bed"
            bed.write_text(
                "\n".join(
                    [
                        "chr1\t59598\t59599\tAluY\t315\t-\tINS\tHG00097:1|0\tINTACT",
                        "chr1\t683233\t683234\tSVA\t2747\t+\tINS\tHG00097:0|1\tINTACT_3end",
                        "chr2\t100000\t100001\tLTR5_Hs\t968\t+\tINS\tHG00097:1|0\tsoloLTR",
                        "chr12\t8787592\t8787593\tHERV9NC-int\t7456\t+\tINS\tHG00097:1|0,HG00099:1|1\tERV-LTR",
                        "chr17\t11972899\t11972900\tHERVH-int\t9315\t+\tINS\tHG00126:0|1\tLTR-ERV-LTR",
                        "chr5\t5000000\t5000001\tL1HS\t6089\t-\tINS\tHG00097:1|0\tINTACT",
                        "chr5\t6000000\t6000001\tL1HS\t1500\t-\tINS\tHG00097:1|0\tINTACT_3end",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            cands = parse_hprc_mei_bed(bed, min_herv_ins_bp=1000, min_line1_ins_bp=4000)
            # 3 haps for HERV9NC-int + 1 hap for HERVH-int + 1 hap for full-length L1HS (short 1500bp L1HS excluded)
            self.assertEqual(len(cands), 5)
            fams = {c.family for c in cands}
            self.assertIn("HERV-9", fams)
            self.assertIn("HERV-H", fams)
            self.assertIn("LINE-1", fams)

    def test_vcf_sv_orf_discovery_nonref_line1_and_solo_ltr_herv_expansion(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            # 1) Non-reference 6000 bp L1HS insertion carrying ORF1p (338aa) + ORF2p (1275aa)
            #    landing right next to an ancient reference solo-LTR (must NOT be misclassified as solo-LTR expansion!)
            l1_seq = ("A" * 100) + _make_orf_dna(340) + ("C" * 60) + _make_orf_dna(1280) + ("T" * 1000)
            # 2) GRCh38 LTR17 solo-LTR expanding by 7000 bp with HERV-W Gag + Env ORFs
            hervw_seq = ("G" * 100) + _make_orf_dna(400) + ("A" * 100) + _make_orf_dna(540) + ("C" * 4000)

            vcf = tmp_p / "hprc_wave.vcf"
            vcf.write_text(
                "\n".join(
                    [
                        "##fileformat=VCFv4.2",
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG00097\tHG00099",
                        f"chr3\t500001\t.\tA\tA{l1_seq}\t60\tPASS\tSVTYPE=INS\tGT\t1|0\t0|1",
                        f"chr7\t200201\t.\tC\tC{hervw_seq}\t60\tPASS\tSVTYPE=INS\tGT\t0|1\t1|1",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            ins_recs = extract_vcf_insertion_alleles(vcf, min_ins_bp=1000)
            self.assertEqual(len(ins_recs), 2)
            all_orfs, orf_index = translate_insertion_orfs(ins_recs, min_orf_aa=200)

            # Build realistic precomputed HMMER hits matching the translated ORFs
            pre_hits = []
            for orf in all_orfs:
                rec, _ = orf_index[orf.orf_id]
                if rec.ref_chrom == "chr3" and orf.aa_len == 340:
                    pre_hits.append(
                        DomainHit(orf.orf_id, "Transposase_22", "PF02994.19", 340, 200, 1e-40, 130.0, 1, 1, 1e-40, 1e-40, 130.0, 1, 200, 50, 250, 45, 255, 0.99, "LINE-1 ORF1p", "orf1p", "orf1p", ELEMENT_CLASS_LINE1)
                    )
                elif rec.ref_chrom == "chr3" and orf.aa_len == 1280:
                    pre_hits.append(
                        DomainHit(orf.orf_id, "Exo_endo_phos", "PF03372.28", 1280, 220, 1e-50, 160.0, 1, 2, 1e-50, 1e-50, 160.0, 1, 220, 10, 230, 8, 235, 0.99, "Endonuclease", "orf2p_en", "orf2p", ELEMENT_CLASS_LINE1)
                    )
                    pre_hits.append(
                        DomainHit(orf.orf_id, "RVT_1", "PF00078.27", 1280, 240, 1e-70, 220.0, 2, 2, 1e-70, 1e-70, 220.0, 1, 240, 500, 740, 495, 745, 0.99, "Reverse transcriptase", "pol", "pol", "Shared_Retroid")
                    )
                elif rec.ref_chrom == "chr7" and orf.aa_len == 540:
                    pre_hits.append(
                        DomainHit(orf.orf_id, "TLV_coat", "PF00429.20", 540, 180, 1e-35, 115.0, 1, 1, 1e-35, 1e-35, 115.0, 1, 180, 300, 480, 295, 485, 0.99, "Retroviral env", "env", "env", ELEMENT_CLASS_HERV)
                    )

            # Reference RepeatMasker has a solo LTR17 at chr7:200000-200780 AND an unrelated ancient LTR near chr3:500000
            ref_idx = RepeatIndex.from_records(
                [
                    RepeatRecord("chr7", 200000, 200780, "+", "LTR17", "LTR", "ERV1"),
                    RepeatRecord("chr3", 499800, 500200, "+", "MLT1A", "LTR", "ERVL-MaLR"),
                ]
            )
            out_faa = tmp_p / "ins_orfs.faa"
            annotated = annotate_sv_insertions(
                ins_recs,
                precomputed_hits=pre_hits,
                ref_repeat_index=ref_idx,
                min_orf_aa=200,
                out_orf_fasta=out_faa,
            )
            self.assertTrue(out_faa.exists() and out_faa.stat().st_size > 0)
            self.assertEqual(len(annotated), 2)
            by_chr = {a.record.ref_chrom: a for a in annotated}
            self.assertEqual(by_chr["chr3"].element_class, ELEMENT_CLASS_LINE1)
            self.assertEqual(by_chr["chr3"].subfamily, "L1HS_ORF1_ORF2_candidate")
            self.assertEqual(by_chr["chr7"].element_class, ELEMENT_CLASS_HERV)
            self.assertEqual(by_chr["chr7"].family, "HERV-W")

            cands = annotated_insertions_to_candidates(annotated)
            clusters = cluster_and_classify_discoveries(cands, ref_idx, ref_build="GRCh38")
            cl_by_chr = {c.chrom: c for c in clusters}
            self.assertEqual(cl_by_chr["chr3"].classification, DISCOVERY_NONREF_INSERTION)
            self.assertEqual(cl_by_chr["chr3"].discovery_support_haps, 2)
            self.assertEqual(cl_by_chr["chr7"].classification, DISCOVERY_SOLO_LTR_HIDING_PROVIRUS)
            self.assertEqual(cl_by_chr["chr7"].discovery_support_haps, 3)
            self.assertEqual(cl_by_chr["chr7"].start, 200000)
            self.assertEqual(cl_by_chr["chr7"].end, 200780)

    def test_paf_cigar_and_split_alignment_insertion_extraction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "asm.fa"
            ins_a = _make_orf_dna(400)  # 1203 bp
            ins_b = _make_orf_dna(500)  # 1503 bp
            ctg_seq = ("A" * 1000) + ins_a + ("C" * 2000) + ins_b + ("G" * 1000)
            fa.write_text(f">ctg1\n{ctg_seq}\n", encoding="utf-8")

            # Hit 1 has CIGAR I of len(ins_a) at asm [1000, 1000+len(ins_a))
            # Split between Hit 1 (qe=1000+len(ins_a)+2000) and Hit 2 (qs=qe+len(ins_b)) has ref_gap=0
            end1 = 1000 + len(ins_a) + 2000
            start2 = end1 + len(ins_b)
            hits = [
                PafHit("ctg1", len(ctg_seq), 0, end1, "+", "chr1", 100000, 10000, 13000, 3000, 3000, 60, tags={"cg": f"1000M{len(ins_a)}I2000M"}),
                PafHit("ctg1", len(ctg_seq), start2, len(ctg_seq), "+", "chr1", 100000, 13000, 14000, 1000, 1000, 60, tags={"cg": "1000M"}),
            ]
            recs = extract_paf_insertions("HG00097#hap1", hits, fa, min_ins_bp=1000, flank_pad=50)
            modes = {r.source_mode for r in recs}
            self.assertEqual(modes, {"paf_cigar_ins", "paf_split_ins"})
            self.assertEqual(len(recs), 2)

    def test_5prime_truncated_line1_near_malr_and_non_autonomous_malr_guard(self) -> None:
        from pan_herv.extraction.sv_orf_discovery import SVInsertionRecord, infer_taxonomy_from_domains
        from pan_herv.orf.orf_caller import CalledORF

        ref_idx = RepeatIndex.from_records(
            [
                RepeatRecord("chr2", 16352000, 16352400, "+", "MSTA", "LTR", "ERVL-MaLR"),
                RepeatRecord("chr5", 95706500, 95706900, "+", "MSTA", "LTR", "ERVL-MaLR"),
            ]
        )
        # 1) 5'-truncated L1HS (RVT_1 only, carrying canonical O00370 RT/C-term motifs) near an ancient MSTA MaLR
        l1_trunc_prot = "M" + ("A" * 200) + "KLSLFADDMIVY" + ("G" * 150) + "PKDYKSCCYK" + ("L" * 300)
        l1_orf = CalledORF("o1", "+", 0, 0, len(l1_trunc_prot) * 3, 0, len(l1_trunc_prot) * 3, len(l1_trunc_prot), True, True, "met_to_stop", "ATG", l1_trunc_prot)
        rvt_hit = DomainHit("o1", "RVT_1", "PF00078.27", len(l1_trunc_prot), 240, 1e-60, 190.0, 1, 1, 1e-60, 1e-60, 190.0, 1, 240, 150, 390, 145, 395, 0.99, "RT", "pol", "pol", "Shared_Retroid")
        l1_ins = SVInsertionRecord("ins1", "vcf_alt_ins", "chr2", 16352280, 16352280, 3700, "C" * 3650 + "A" * 50, ("HG00097#hap1",))
        ann_l1 = infer_taxonomy_from_domains(l1_ins, [(rvt_hit, l1_orf)], ref_repeat_index=ref_idx)
        self.assertIsNotNone(ann_l1)
        assert ann_l1 is not None
        self.assertEqual(ann_l1.element_class, ELEMENT_CLASS_LINE1)
        self.assertEqual(ann_l1.subfamily, "L1_5prime_truncated_ORF2")
        self.assertIn("l1_5prime_truncated=true", ann_l1.notes)

        # 2) True HERV Gag_p30 near an unrelated ancient MSTA MaLR must stay HERV, NOT family=MaLR!
        gag_orf = CalledORF("o2", "-", 0, 0, 1353, 0, 1353, 451, True, True, "met_to_stop", "ATG", "M" + "G" * 450)
        gag_hit = DomainHit("o2", "Gag_p30", "PF02093", 451, 200, 1e-45, 150.0, 1, 1, 1e-45, 1e-45, 150.0, 1, 200, 50, 250, 45, 255, 0.99, "Gag", "gag", "gag", ELEMENT_CLASS_HERV)
        herv_ins = SVInsertionRecord("ins2", "vcf_alt_ins", "chr5", 95706733, 95706733, 7074, "A" * 7074, ("HG00097#hap1",))
        ann_herv = infer_taxonomy_from_domains(herv_ins, [(gag_hit, gag_orf)], ref_repeat_index=ref_idx)
        self.assertIsNotNone(ann_herv)
        assert ann_herv is not None
        self.assertEqual(ann_herv.element_class, ELEMENT_CLASS_HERV)
        self.assertNotEqual(ann_herv.family, "MaLR")


class TestPolymorphicSoloLTRCatalog(unittest.TestCase):
    def test_tri_allelic_hml2_and_nonuniform_ref_solo_ltrs(self) -> None:
        from pan_herv.extraction.polymorphic_ltr import build_polymorphic_solo_ltr_catalog

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            # Reference LTRs:
            # 1) chr12:55333430-55334399 LTR5_Hs -> tri-allelic (DEL empty_site + ERV-LTR provirus INS)
            # 2) chr7:158236782-158237756 LTR5_Hs -> bi-allelic empty <-> solo_ltr (VCF full 974bp deletion)
            # 3) chr2:100000-101500 LTR12C -> structurally non-uniform internal 200bp deletion in VCF
            ref_idx = RepeatIndex.from_records(
                [
                    RepeatRecord("chr12", 55333430, 55334399, "+", "LTR5_Hs", "LTR", "ERVK"),
                    RepeatRecord("chr7", 158236782, 158237756, "+", "LTR5_Hs", "LTR", "ERVK"),
                    RepeatRecord("chr2", 100000, 101500, "+", "LTR12C", "LTR", "ERV1"),
                ]
            )
            mei_bed = tmp_p / "mei.bed"
            mei_bed.write_text(
                "\n".join(
                    [
                        "chr12\t55333425\t55334399\tLTR5_Hs\t974\t+\tDEL\tHG00097:1|0,HG00099:1|1\tsoloLTR",
                        "chr12\t55333430\t55333451\tHERVK-int\t8212\t+\tINS\tHG00126:0|1\tERV-LTR",
                        "chr15\t63082393\t63082394\tLTR5_Hs\t974\t-\tINS\tHG00097:0|1\tsoloLTR",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            vcf = tmp_p / "wave.vcf"
            del974 = "A" * 975
            del200 = "C" * 201
            vcf.write_text(
                "\n".join(
                    [
                        "##fileformat=VCFv4.2",
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG00097\tHG00099",
                        f"chr7\t158236783\t.\t{del974}\tA\t60\tPASS\t.\tGT\t1|0\t0|0",
                        f"chr2\t100501\t.\t{del200}\tC\t60\tPASS\t.\tGT\t0|1\t1|1",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            rows, promoted, summary = build_polymorphic_solo_ltr_catalog(
                ref_idx,
                mei_bed_path=mei_bed,
                sv_vcf_path=vcf,
                ref_build="GRCh38",
                min_sv_bp=50,
            )
            self.assertEqual(len(rows), 4)
            self.assertEqual(len(promoted), 4)
            by_chr = {r["chrom"]: r for r in rows}
            self.assertEqual(by_chr["chr12"]["polymorphism_class"], "tri_allelic_empty_solo_provirus")
            self.assertEqual(by_chr["chr12"]["sv_specificity"], "CLEAN_LTR_INDEL")
            self.assertEqual(by_chr["chr12"]["is_hml2"], "true")
            self.assertEqual(by_chr["chr15"]["polymorphism_class"], "bi_allelic_empty_solo_ltr")
            self.assertEqual(by_chr["chr15"]["sv_specificity"], "CLEAN_LTR_INDEL")
            self.assertEqual(by_chr["chr7"]["polymorphism_class"], "bi_allelic_empty_solo_ltr")
            self.assertEqual(by_chr["chr7"]["sv_specificity"], "CLEAN_LTR_INDEL")
            self.assertEqual(by_chr["chr2"]["polymorphism_class"], "solo_ltr_internal_sv_nonuniform")
            self.assertEqual(by_chr["chr2"]["sv_specificity"], "INTERNAL_LTR_SV")
            self.assertEqual(by_chr["chr2"]["is_hml2"], "false")
            self.assertEqual(summary["hml2_total"], 3)


class TestHML2InStreamScanner(unittest.TestCase):
    def test_cluster_and_classify_all_hml2_polymorphism_states(self) -> None:
        from pan_herv.extraction.hml2_scanner import (
            classify_projected_hml2_hits,
            cluster_kcon_paf_hits,
        )

        # 4 synthetic HML-2 elements on asm contig ctg1:
        # 1) Full provirus (LTR5_Hs + HERVK_int + LTR5_Hs) at 10000..19472 -> maps to ref empty site
        # 2) Full provirus at 50000..59472 -> maps to ref solo LTR5_Hs
        # 3) Solo LTR5_Hs at 90000..90968 -> maps to ref empty site (novel polymorphic solo-LTR!)
        # 4) Solo LTR5_Hs at 120000..120968 -> maps to ref full HERVK-int provirus (reduced to solo-LTR!)
        kcon_hits = [
            PafHit("KCON_LTR5_Hs", 968, 0, 968, "+", "ctg1", 200000, 10000, 10968, 950, 968, 60),
            PafHit("KCON_HERVK_int", 7536, 0, 7536, "+", "ctg1", 200000, 10968, 18504, 7400, 7536, 60),
            PafHit("KCON_LTR5_Hs", 968, 0, 968, "+", "ctg1", 200000, 18504, 19472, 950, 968, 60),
            PafHit("KCON_LTR5_Hs", 968, 0, 968, "+", "ctg1", 200000, 50000, 50968, 950, 968, 60),
            PafHit("KCON_HERVK_int", 7536, 0, 7536, "+", "ctg1", 200000, 50968, 58504, 7400, 7536, 60),
            PafHit("KCON_LTR5_Hs", 968, 0, 968, "+", "ctg1", 200000, 58504, 59472, 950, 968, 60),
            PafHit("KCON_LTR5_Hs", 968, 0, 968, "+", "ctg1", 200000, 90000, 90968, 950, 968, 60),
            PafHit("KCON_LTR5_Hs", 968, 0, 968, "+", "ctg1", 200000, 120000, 120968, 950, 968, 60),
        ]
        asm_hits = cluster_kcon_paf_hits(kcon_hits)
        self.assertEqual(len(asm_hits), 4)
        self.assertEqual([h.element_type for h in asm_hits], ["HML2_PROVIRUS", "HML2_PROVIRUS", "HML2_SOLO_LTR", "HML2_SOLO_LTR"])
        self.assertTrue(asm_hits[0].has_5p_ltr and asm_hits[0].has_3p_ltr)

        flank_hits = [
            # Hit 1 -> empty site chr1:100000..100000
            PafHit("HML2_00001|side=L", 3000, 0, 3000, "+", "chr1", 500000, 97000, 100000, 2980, 3000, 60),
            PafHit("HML2_00001|side=R", 3000, 0, 3000, "+", "chr1", 500000, 100000, 103000, 2980, 3000, 60),
            # Hit 2 -> ref solo LTR5_Hs chr2:200000..200968
            PafHit("HML2_00002|side=L", 3000, 0, 3000, "+", "chr2", 500000, 197000, 200000, 2980, 3000, 60),
            PafHit("HML2_00002|side=R", 3000, 0, 3000, "+", "chr2", 500000, 200968, 203968, 2980, 3000, 60),
            # Hit 3 -> empty site chr3:300000..300000
            PafHit("HML2_00003|side=L", 3000, 0, 3000, "+", "chr3", 500000, 297000, 300000, 2980, 3000, 60),
            PafHit("HML2_00003|side=R", 3000, 0, 3000, "+", "chr3", 500000, 300000, 303000, 2980, 3000, 60),
            # Hit 4 -> ref full provirus chr4:400000..409472
            PafHit("HML2_00004|side=L", 3000, 0, 3000, "+", "chr4", 500000, 397000, 400000, 2980, 3000, 60),
            PafHit("HML2_00004|side=R", 3000, 0, 3000, "+", "chr4", 500000, 409472, 412472, 2980, 3000, 60),
        ]
        ref_idx = RepeatIndex.from_records(
            [
                RepeatRecord("chr2", 200000, 200968, "+", "LTR5_Hs", "LTR", "ERVK"),
                RepeatRecord("chr4", 400000, 400968, "+", "LTR5_Hs", "LTR", "ERVK"),
                RepeatRecord("chr4", 400968, 408504, "+", "HERVK-int", "LTR", "ERVK"),
                RepeatRecord("chr4", 408504, 409472, "+", "LTR5_Hs", "LTR", "ERVK"),
            ]
        )
        rows = classify_projected_hml2_hits("HG00106#hap1", asm_hits, flank_hits, ref_idx)
        by_id = {r["hit_id"]: r["classification"] for r in rows}
        self.assertEqual(by_id["HML2_00001"], "NOVEL_NONREF_HML2_PROVIRUS")
        self.assertEqual(by_id["HML2_00002"], "SOLO_LTR_HIDING_HML2_PROVIRUS")
        self.assertEqual(by_id["HML2_00003"], "NOVEL_NONREF_LTR5_HS_SOLO_LTR")
        self.assertEqual(by_id["HML2_00004"], "REF_PROVIRUS_REDUCED_TO_SOLO_LTR")


if __name__ == "__main__":
    unittest.main()
