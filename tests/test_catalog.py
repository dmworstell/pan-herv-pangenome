"""Unit tests for Phase 0 pan_herv catalog, curated seeds, pilot sets, and SLURM templates."""
from __future__ import annotations

import gzip
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

from pan_herv.catalog.build_catalog import (
    annotate_segdup,
    annotate_with_rmsk,
    build_catalog,
    deduplicate_loci,
    main as build_catalog_main,
    parse_discovery_tsv,
    parse_gencode_gtf,
    parse_geve_tsv,
    parse_hml2_loci,
    parse_retrotector_tsv,
    parse_rmsk,
    parse_segdup_bed,
)
from pan_herv.catalog.curated_seeds import (
    CURATED_CODING_GENES,
    HERV_FAMILY_REGISTRY,
    RETROVIRAL_CLASS_I,
    RETROVIRAL_CLASS_II,
    RETROVIRAL_CLASS_III,
    RETROVIRAL_CLASS_TY3_GYPSY,
    lookup_curated_gene,
    lookup_rmsk_family,
)
from pan_herv.catalog.pilot_sets import main as pilot_main, select_pilot_loci
from pan_herv.schema import (
    DISCOVERY_ALREADY_IN_CATALOG,
    DISCOVERY_NONREF_INSERTION,
    DISCOVERY_REF_PROVIRUS_UNLISTED,
    DISCOVERY_SOLO_LTR_HIDING_PROVIRUS,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    LOCUS_CATALOG_COLUMNS,
    ORIGIN_CURATED_FUNCTIONAL,
    ORIGIN_DOMESTICATED_GENE,
    ORIGIN_GEVE_ORF,
    ORIGIN_NONREF_INSERTION,
    ORIGIN_RETROTECTOR,
    ORIGIN_RMSK_PROVIRUS_UNLISTED,
    ORIGIN_SOLO_LTR_EXPANDED,
    LocusRecord,
    load_locus_catalog,
)

_HML2_LOCI_CANDIDATES = (
    Path(
        "/Users/Daniel/Documents/HML-2 manuscript work/HML2_ProjectResources/"
        "cluster_pipeline_source/shared/hml2_loci.tsv"
    ),
    Path("/cluster/tufts/coffinlab/dworst01/HML2_project/scripts/hprc/hml2_loci.tsv"),
)
REAL_HML2_LOCI_TSV = next((p for p in _HML2_LOCI_CANDIDATES if p.exists()), _HML2_LOCI_CANDIDATES[0])
SLURM_DIR = Path(__file__).resolve().parent.parent / "slurm"


class TestCuratedSeeds(unittest.TestCase):
    def test_herv_family_registry_completeness_and_rmsk_lookup(self) -> None:
        expected_keys = {
            "HML-1", "HML-2", "HML-3", "HML-4", "HML-5",
            "HML-6", "HML-7", "HML-8", "HML-9", "HML-10",
            "HERV-W", "HERV-H", "HERV-E", "HERV-FRD", "HERV-R",
            "HERV-Fb1", "HERV-Fc1", "HERV-T", "HERV-V", "HERV-P(b)",
            "HERV-I", "HERV-L",
        }
        self.assertTrue(expected_keys.issubset(set(HERV_FAMILY_REGISTRY.keys())))

        self.assertEqual(
            lookup_rmsk_family("LTR5_Hs"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-2", True),
        )
        self.assertEqual(
            lookup_rmsk_family("HERVK-int"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-2", False),
        )
        self.assertEqual(
            lookup_rmsk_family("HERVK9-int"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-3", False),
        )
        self.assertEqual(
            lookup_rmsk_family("HERVK3-int"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-6", False),
        )
        self.assertEqual(
            lookup_rmsk_family("MER11A"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-8", True),
        )
        self.assertEqual(
            lookup_rmsk_family("HERVKC4-int"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-10", False),
        )
        self.assertEqual(
            lookup_rmsk_family("LTR17"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-W", "HERVW", True),
        )
        self.assertEqual(
            lookup_rmsk_family("HERV17-int"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-W", "HERVW", False),
        )
        self.assertEqual(
            lookup_rmsk_family("LTR7Y"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-H", "HERVH", True),
        )
        self.assertEqual(
            lookup_rmsk_family("MER50I"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-FRD", "HERVFRD", False),
        )
        self.assertEqual(
            lookup_rmsk_family("MLT2A1"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_III, "HERV-L", "HERVL", True),
        )
        self.assertEqual(
            lookup_rmsk_family("HERVL-int"),
            (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_III, "HERV-L", "HERVL", False),
        )
        self.assertIsNone(lookup_rmsk_family("AluY"))
        self.assertIsNone(lookup_rmsk_family("L1HS"))

    def test_curated_coding_genes_taxonomy_and_no_hardcoded_coords(self) -> None:
        required_hervs = {
            "ERVW-1", "ERVFRD-1", "ERV3-1", "ERVH48-1", "ERVFC1-1",
            "ERVV-1", "ERVV-2", "ERVPABLB", "ERVT", "ERVMER34-1",
            "ERVK-6", "ERVK-7", "ERVK-9", "ERVK-19", "ERVK-21", "ERVK-25",
        }
        required_metaviridae = {
            "PNMA1", "PNMA2", "PNMA3", "MOAP1", "PNMA5",
            "PNMA6A", "PNMA6E", "PNMA6F", "PNMA8A", "PNMA8B", "PNMA8C",
            "ZCCHC12", "ZCCHC18", "CCDC8", "LDOC1",
            "PEG10", "RTL1", "RTL3", "RTL4", "RTL5", "RTL6",
            "RTL8A", "RTL8B", "RTL8C", "RTL9", "RTL10",
            "ARC",
        }
        self.assertTrue(required_hervs.issubset(set(CURATED_CODING_GENES.keys())))
        self.assertTrue(required_metaviridae.issubset(set(CURATED_CODING_GENES.keys())))

        for sym in required_hervs:
            spec = CURATED_CODING_GENES[sym]
            self.assertEqual(spec.element_class, ELEMENT_CLASS_HERV)
            self.assertFalse(hasattr(spec, "start"))
            self.assertFalse(hasattr(spec, "end"))
            self.assertFalse(hasattr(spec, "chrom"))

        for sym in required_metaviridae:
            spec = CURATED_CODING_GENES[sym]
            self.assertEqual(spec.element_class, ELEMENT_CLASS_METAVIRIDAE)
            self.assertEqual(spec.retroviral_class, RETROVIRAL_CLASS_TY3_GYPSY)
            self.assertEqual(spec.ltr_rmsk_names, ())

        # Alias lookups
        self.assertEqual(lookup_curated_gene("PNMA4").gene_symbol, "MOAP1")
        self.assertEqual(lookup_curated_gene("syncytin1").gene_symbol, "ERVW-1")
        self.assertEqual(lookup_curated_gene("SIRH1").gene_symbol, "PEG10")


class TestRealHML2Ingestion(unittest.TestCase):
    def test_ingest_real_hml2_loci_tsv(self) -> None:
        self.assertTrue(
            REAL_HML2_LOCI_TSV.exists(),
            f"Real HML-2 locus table missing at {REAL_HML2_LOCI_TSV}",
        )
        records = parse_hml2_loci(REAL_HML2_LOCI_TSV)
        self.assertIn(len(records), (101, 102))

        by_id = {r.locus_id: r for r in records}
        # 1-based inclusive -> 0-based half-open conversion check
        loc_1p31a = by_id["HML-2_1p31.1a"]
        self.assertEqual(loc_1p31a.chrom, "chr1")
        self.assertEqual(loc_1p31a.start, 72962779)
        self.assertEqual(loc_1p31a.end, 72971964)
        self.assertEqual(loc_1p31a.ref_build, "CHM13")
        self.assertEqual(loc_1p31a.family, "HERV-K")
        self.assertEqual(loc_1p31a.subfamily, "HML-2")
        self.assertEqual(loc_1p31a.ref_state, "provirus")
        self.assertIn("np9", loc_1p31a.expected_domains)

        # Reference solo-LTR HML-2 loci (968-969 bp)
        for solo_id in ("HML-2_1p31.1b", "HML-2_5q11.2", "HML-2_11q22.1", "HML-2_8q11.23_new"):
            self.assertEqual(by_id[solo_id].ref_state, "solo_ltr")
            self.assertIn(by_id[solo_id].end - by_id[solo_id].start, {968, 969})

        # GRCh38-anchored loci (*_hg38 + HML-2_8q24.3c exception)
        hg38_ids = {r.locus_id for r in records if r.ref_build == "GRCh38"}
        self.assertEqual(
            hg38_ids,
            {
                "HML-2_3q24_hg38",
                "HML-2_4q35.2_hg38",
                "HML-2_17p13.1_hg38",
                "HML-2_8p23.1a_hg38",
                "HML-2_8q24.3c",
            },
        )
        self.assertEqual(sum(1 for r in records if r.ref_build == "CHM13"), len(records) - 5)

        # Custom padding preserved in notes, TypeII gets rec
        loc_7p22 = by_id["HML-2_7p22.1"]
        self.assertIn("custom_padding_bp=50000", loc_7p22.notes)
        self.assertIn("rec", loc_7p22.expected_domains)


class TestGencodeGTFParsing(unittest.TestCase):
    def test_synthetic_gencode_gtf_plain_and_gzip(self) -> None:
        gtf_lines = [
            "##description: synthetic test GTF (coordinates are synthetic test spans)",
            'chr7\tHAVANA\tgene\t10001\t20000\t.\t-\t.\tgene_id "ENSG00000242950.1"; gene_name "ERVW-1";',
            'chr7_KI270803v1_alt\tHAVANA\tgene\t5001\t15000\t.\t-\t.\tgene_id "ENSG_ALT"; gene_name "ERVW-1";',
            'chr7\tHAVANA\tgene\t30001\t42000\t.\t-\t.\tgene_id "ENSG00000213462.1"; gene_name "ERV3-1";',
            'chr8\tHAVANA\tgene\t50001\t58000\t.\t-\t.\tgene_id "ENSG00000240694.1"; gene_name "PNMA2";',
            '14\tHAVANA\tgene\t60001\t65000\t.\t-\t.\tgene_id "ENSG00000165943.1"; gene_name "PNMA4";',
            'chr7\tHAVANA\tgene\t70001\t84000\t.\t+\t.\tgene_id "ENSG00000242265.1"; gene_name "PEG10";',
            'chr8\tHAVANA\tgene\t90001\t94000\t.\t-\t.\tgene_id "ENSG00000198576.1"; gene_name "ARC";',
            'chr17\tHAVANA\tgene\t100001\t120000\t.\t-\t.\tgene_id "ENSG00000141510.1"; gene_name "TP53";',
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            gz_path = Path(tmpdir) / "synthetic.gtf.gz"
            with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
                fh.write("\n".join(gtf_lines) + "\n")

            recs = parse_gencode_gtf(gz_path, ref_build="GRCh38")
            self.assertEqual(len(recs), 6)
            by_sym = {r.gene_symbol: r for r in recs}
            self.assertEqual(
                set(by_sym.keys()),
                {"ERVW-1", "ERV3-1", "PNMA2", "MOAP1", "PEG10", "ARC"},
            )

            # Verify 1-based -> 0-based half-open conversion & alt contig filtered
            self.assertEqual(by_sym["ERVW-1"].chrom, "chr7")
            self.assertEqual((by_sym["ERVW-1"].start, by_sym["ERVW-1"].end), (10000, 20000))
            self.assertEqual(by_sym["ERVW-1"].element_class, ELEMENT_CLASS_HERV)
            self.assertEqual(by_sym["ERVW-1"].locus_origin, ORIGIN_CURATED_FUNCTIONAL)

            # Verify bare chrom "14" normalized to "chr14" and alias PNMA4 -> MOAP1
            self.assertEqual(by_sym["MOAP1"].chrom, "chr14")
            self.assertEqual((by_sym["MOAP1"].start, by_sym["MOAP1"].end), (60000, 65000))
            self.assertEqual(by_sym["MOAP1"].element_class, ELEMENT_CLASS_METAVIRIDAE)
            self.assertEqual(by_sym["MOAP1"].locus_origin, ORIGIN_DOMESTICATED_GENE)
            self.assertIn("gtf_alias=PNMA4", by_sym["MOAP1"].notes)

            self.assertEqual(by_sym["PEG10"].family, "SIRH_RTL")
            self.assertEqual(by_sym["ARC"].family, "ARC")
            self.assertEqual(by_sym["PNMA2"].family, "PNMA")


class TestRetroTectorGeveRmskSegdup(unittest.TestCase):
    def test_retrotector_geve_rmsk_nested_te_and_segdup(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)

            # 1. Synthetic RetroTector TSV (one below min_score filtered out)
            rt_path = tmp / "retrotector.tsv"
            rt_path.write_text(
                "locus_id\tchrom\tstart\tend\tstrand\tclade\tscore\tgenes\n"
                "RT_E1\tchr2\t100000\t108500\t+\tHERV-E\t850\tgag,pro,pol,env\n"
                "RT_LOW\tchr2\t200000\t205000\t+\tHERV-E\t120\tgag\n",
                encoding="utf-8",
            )
            rt_recs = parse_retrotector_tsv(rt_path, ref_build="GRCh38", min_score=300.0)
            self.assertEqual(len(rt_recs), 1)
            self.assertEqual(rt_recs[0].family, "HERV-E")
            self.assertEqual(rt_recs[0].locus_origin, ORIGIN_RETROTECTOR)
            self.assertEqual(rt_recs[0].expected_domains, "gag;pro;pol;env")

            # 2. Synthetic gEVE TSV: two ORFs in same provirus collapsed; one short ORF (<150 aa) dropped
            geve_path = tmp / "geve.tsv"
            geve_path.write_text(
                "chrom\tstart\tend\tstrand\torf_id\taa_len\tdomain\tfamily\n"
                "chr3\t300000\t301200\t+\tGEVE_1\t400\tgag\tHERV-H\n"
                "chr3\t301800\t303300\t+\tGEVE_2\t500\tenv\tHERV-H\n"
                "chr3\t304000\t304330\t+\tGEVE_SHORT\t110\tpol\tHERV-H\n"
                "chr3\t500000\t500900\t-\tGEVE_3\t300\tpol\tHERV-L\n",
                encoding="utf-8",
            )
            geve_recs = parse_geve_tsv(geve_path, ref_build="GRCh38", min_aa=150)
            self.assertEqual(len(geve_recs), 2)
            by_start = {r.start: r for r in geve_recs}
            self.assertEqual(by_start[300000].end, 303300)
            self.assertEqual(by_start[300000].family, "HERV-H")
            self.assertEqual(by_start[300000].expected_domains, "gag;env")
            self.assertEqual(by_start[300000].locus_origin, ORIGIN_GEVE_ORF)
            self.assertEqual(by_start[500000].family, "HERV-L")

            # 3. Synthetic UCSC rmsk.txt.gz (17-col format)
            # - chr4 HERV-W provirus split by nested AluY inside it
            # - chr5 clean HERV-H provirus with no nested TE
            rmsk_rows = [
                # bin swScore mDiv mDel mIns genoName genoStart genoEnd genoLeft strand repName repClass repFamily repStart repEnd repLeft id
                "585\t4000\t50\t0\t0\tchr4\t100000\t100780\t-1\t+\tLTR17\tLTR\tERV1\t1\t780\t0\t1",
                "585\t9000\t60\t0\t0\tchr4\t100780\t103500\t-1\t+\tHERV17-int\tLTR\tERV1\t1\t2720\t0\t2",
                "585\t2500\t40\t0\t0\tchr4\t103500\t103810\t-1\t-\tAluY\tSINE\tAlu\t1\t310\t0\t3",
                "585\t9000\t60\t0\t0\tchr4\t103810\t107500\t-1\t+\tHERV17-int\tLTR\tERV1\t2721\t6410\t0\t4",
                "585\t4000\t50\t0\t0\tchr4\t107500\t108280\t-1\t+\tLTR17\tLTR\tERV1\t1\t780\t0\t5",
                # Clean HERV-H on chr5
                "585\t3500\t50\t0\t0\tchr5\t200000\t200450\t-1\t-\tLTR7\tLTR\tERV1\t1\t450\t0\t6",
                "585\t8000\t70\t0\t0\tchr5\t200450\t205500\t-1\t-\tHERVH-int\tLTR\tERV1\t1\t5050\t0\t7",
                "585\t3500\t50\t0\t0\tchr5\t205500\t205950\t-1\t-\tLTR7\tLTR\tERV1\t1\t450\t0\t8",
                # RepeatMasker annotation overlapping RT_E1 on chr2 + nested L1HS
                "585\t3000\t50\t0\t0\tchr2\t100000\t100500\t-1\t+\tLTR2\tLTR\tERV1\t1\t500\t0\t9",
                "585\t7000\t60\t0\t0\tchr2\t100500\t108500\t-1\t+\tHERVE-int\tLTR\tERV1\t1\t8000\t0\t10",
                "585\t5000\t10\t0\t0\tchr2\t102000\t104000\t-1\t+\tL1HS\tLINE\tL1\t1\t2000\t0\t11",
            ]
            rmsk_gz = tmp / "rmsk.txt.gz"
            with gzip.open(rmsk_gz, "wt", encoding="utf-8") as fh:
                fh.write("\n".join(rmsk_rows) + "\n")

            # 4. Synthetic UCSC genomicSuperDups (binned format) overlapping chr4 HERV-W only
            segdup_path = tmp / "genomicSuperDups.txt"
            segdup_path.write_text(
                "585\tchr4\t95000\t120000\tchr19:1000\t0\t+\n",
                encoding="utf-8",
            )

            records, summary = build_catalog(
                retrotector_tsv_path=rt_path,
                geve_tsv_path=geve_path,
                min_geve_aa=150,
                rmsk_path=rmsk_gz,
                families=["HERV-W", "HERV-H", "HERV-E", "HERV-L"],
                segdup_bed_path=segdup_path,
                ref_build="GRCh38",
            )
            by_chrom_start = {(r.chrom, r.start): r for r in records}

            # chr4 HERV-W stitched across nested AluY, flagged nested_te=true and segdup=true
            w_rec = by_chrom_start[("chr4", 100000)]
            self.assertEqual(w_rec.end, 108280)
            self.assertEqual(w_rec.family, "HERV-W")
            self.assertEqual(w_rec.ltr_rmsk_names, "LTR17")
            self.assertEqual(w_rec.int_rmsk_names, "HERV17-int")
            self.assertEqual(w_rec.nested_te_flag, "true")
            self.assertEqual(w_rec.segdup_flag, "true")

            # chr5 HERV-H clean provirus: nested_te=false, segdup=false
            h_rec = by_chrom_start[("chr5", 200000)]
            self.assertEqual(h_rec.end, 205950)
            self.assertEqual(h_rec.nested_te_flag, "false")
            self.assertEqual(h_rec.segdup_flag, "false")

            # chr2 RT_E1 merged/annotated with RMSK LTR2 + HERVE-int + nested L1HS
            e_rec = by_chrom_start[("chr2", 100000)]
            self.assertEqual(e_rec.locus_id, "RT_E1")
            self.assertEqual(e_rec.ltr_rmsk_names, "LTR2")
            self.assertEqual(e_rec.int_rmsk_names, "HERVE-int")
            self.assertEqual(e_rec.nested_te_flag, "true")
            self.assertEqual(e_rec.segdup_flag, "false")
            self.assertEqual(summary["segdup_counts"]["true"], 1)
            self.assertEqual(summary["nested_te_counts"]["true"], 2)


class TestDiscoveryPromotionMerge(unittest.TestCase):
    def test_discovery_merge_and_dedup_determinism(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rt_path = tmp / "base_rt.tsv"
            rt_path.write_text(
                "locus_id\tchrom\tstart\tend\tstrand\tclade\tscore\n"
                "RT_BASE_W1\tchr6\t100000\t108000\t+\tHERV-W\t900\n",
                encoding="utf-8",
            )
            disc_path = tmp / "discoveries.tsv"
            disc_path.write_text(
                "classification\tchrom\tstart\tend\tstrand\tref_build\trep_name\tsupport_haps\tlocus_origin\tnotes\n"
                f"{DISCOVERY_SOLO_LTR_HIDING_PROVIRUS}\tchr1\t250000\t250968\t+\tGRCh38\tLTR5_Hs\t14\t\tsolo_ltr_expanded_to_9.4kb\n"
                f"{DISCOVERY_NONREF_INSERTION}\tchr4\t500000\t500000\t.\tGRCh38\tHERV17-int\t9\t\tnonref_ins_7.8kb\n"
                f"{DISCOVERY_REF_PROVIRUS_UNLISTED}\tchr9\t600000\t607500\t-\tGRCh38\tHERVH-int\t31\t\tunlisted_ref_provirus\n"
                f"{DISCOVERY_ALREADY_IN_CATALOG}\tchr6\t100200\t107900\t+\tGRCh38\tHERV17-int\t23\tpangenome_sv_validated\tconfirmed_in_23_haps\n",
                encoding="utf-8",
            )

            out_cat = tmp / "loci_catalog.tsv"
            out_sum = tmp / "loci_catalog_summary.json"
            rc = build_catalog_main([
                "--retrotector-tsv", str(rt_path),
                "--discovery-tsv", str(disc_path),
                "--ref-build", "GRCh38",
                "--out-catalog", str(out_cat),
                "--out-summary", str(out_sum),
            ])
            self.assertEqual(rc, 0)

            loaded = load_locus_catalog(out_cat)
            # 1 baseline + 3 new discoveries (ALREADY_IN_CATALOG merged into RT_BASE_W1!)
            self.assertEqual(len(loaded), 4)

            by_chrom = {r.chrom: r for r in loaded}
            # Existing baseline locus merged cleanly without duplication
            base_w = by_chrom["chr6"]
            self.assertEqual(base_w.locus_id, "RT_BASE_W1")
            self.assertEqual((base_w.start, base_w.end), (100000, 108000))
            self.assertEqual(base_w.discovery_support_haps, 23)
            self.assertIn(ORIGIN_RETROTECTOR, base_w.locus_origin)
            self.assertIn("pangenome_sv_validated", base_w.locus_origin)

            # Solo-LTR hiding provirus promoted cleanly
            solo_disc = by_chrom["chr1"]
            self.assertEqual(solo_disc.ref_state, "solo_ltr")
            self.assertEqual(solo_disc.locus_origin, ORIGIN_SOLO_LTR_EXPANDED)
            self.assertEqual(solo_disc.discovery_support_haps, 14)
            self.assertEqual(solo_disc.family, "HERV-K")
            self.assertEqual(solo_disc.subfamily, "HML-2")

            # Non-ref insertion promoted cleanly
            nonref_disc = by_chrom["chr4"]
            self.assertEqual(nonref_disc.ref_state, "empty_site")
            self.assertEqual(nonref_disc.locus_origin, ORIGIN_NONREF_INSERTION)
            self.assertEqual(nonref_disc.discovery_support_haps, 9)
            self.assertEqual(nonref_disc.family, "HERV-W")

            # Unlisted ref provirus promoted cleanly
            ref_disc = by_chrom["chr9"]
            self.assertEqual(ref_disc.locus_origin, ORIGIN_RMSK_PROVIRUS_UNLISTED)
            self.assertEqual(ref_disc.family, "HERV-H")

            summary = json.loads(out_sum.read_text(encoding="utf-8"))
            self.assertEqual(summary["total_loci"], 4)
            self.assertEqual(summary["discovery_promoted_count"], 2)

    def test_distinct_curated_genes_never_merged_and_order_determinism(self) -> None:
        r1 = LocusRecord(
            locus_id="CURATED_ERVV-1", chrom="chr19", start=10000, end=15000,
            strand="+", ref_build="GRCh38", element_class=ELEMENT_CLASS_HERV,
            family="HERV-V", subfamily="HERVV", gene_symbol="ERVV-1",
            locus_origin=ORIGIN_CURATED_FUNCTIONAL,
        )
        r2 = LocusRecord(
            locus_id="CURATED_ERVV-2", chrom="chr19", start=10200, end=15100,
            strand="+", ref_build="GRCh38", element_class=ELEMENT_CLASS_HERV,
            family="HERV-V", subfamily="HERVV", gene_symbol="ERVV-2",
            locus_origin=ORIGIN_CURATED_FUNCTIONAL,
        )
        r3 = LocusRecord(
            locus_id="RT_DUP_A", chrom="chr1", start=50000, end=58000,
            strand="+", ref_build="GRCh38", element_class=ELEMENT_CLASS_HERV,
            family="HERV-W", subfamily="HERVW", locus_origin=ORIGIN_RETROTECTOR,
            discovery_support_haps=5,
        )
        r4 = LocusRecord(
            locus_id="GEVE_DUP_B", chrom="chr1", start=51000, end=57500,
            strand="+", ref_build="GRCh38", element_class=ELEMENT_CLASS_HERV,
            family="HERV-W", subfamily="HERVW", locus_origin=ORIGIN_GEVE_ORF,
            discovery_support_haps=11,
        )
        out_fwd = deduplicate_loci([r1, r2, r3, r4])
        out_rev = deduplicate_loci([r4, r3, r2, r1])
        self.assertEqual(out_fwd, out_rev)
        self.assertEqual(len(out_fwd), 3)
        syms = {r.gene_symbol for r in out_fwd if r.gene_symbol}
        self.assertEqual(syms, {"ERVV-1", "ERVV-2"})
        merged_w = [r for r in out_fwd if r.chrom == "chr1"][0]
        self.assertEqual(merged_w.discovery_support_haps, 11)
        self.assertIn(ORIGIN_RETROTECTOR, merged_w.locus_origin)
        self.assertIn(ORIGIN_GEVE_ORF, merged_w.locus_origin)

    def test_incremental_existing_catalog_and_discovery_audit_schema(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            seed_cat = tmp / "seed.tsv"
            audit_tsv = tmp / "discovery_audit.tsv"
            out_cat = tmp / "merged.tsv"

            from pan_herv.schema import atomic_write_tsv
            seed_rec = LocusRecord(
                locus_id="CURATED_ERVW-1",
                chrom="chr7",
                start=10000,
                end=19000,
                strand="-",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV,
                retroviral_class=RETROVIRAL_CLASS_I,
                family="HERV-W",
                subfamily="HERVW",
                gene_symbol="ERVW-1",
                ltr_rmsk_names="LTR17",
                int_rmsk_names="HERV17-int",
                ref_state="provirus",
                locus_origin=ORIGIN_CURATED_FUNCTIONAL,
                expected_domains="env",
            )
            atomic_write_tsv(seed_cat, [seed_rec.to_row()], LOCUS_CATALOG_COLUMNS)

            # Exact DISCOVERY_AUDIT_COLUMNS-style row using cluster_id & matched_catalog_id
            audit_tsv.write_text(
                "cluster_id\tclassification\tmatched_catalog_id\tref_build\tchrom\tstart\tend\tstrand\t"
                "element_class\tretroviral_class\tfamily\tsubfamily\tltr_rmsk_names\tint_rmsk_names\t"
                "ref_state\tlocus_origin\tdiscovery_support_haps\tnested_te_flag\tnotes\n"
                f"CLUST_001\t{DISCOVERY_ALREADY_IN_CATALOG}\tCURATED_ERVW-1\tGRCh38\tchr7\t10050\t18950\t-\t"
                f"{ELEMENT_CLASS_HERV}\t{RETROVIRAL_CLASS_I}\tHERV-W\tHERVW\tLTR17\tHERV17-int\t"
                "provirus\tpangenome_rmsk_validated\t42\tfalse\tconfirmed\n"
                f"CLUST_002\t{DISCOVERY_SOLO_LTR_HIDING_PROVIRUS}\t\tGRCh38\tchr10\t80000\t80968\t+\t"
                f"{ELEMENT_CLASS_HERV}\t{RETROVIRAL_CLASS_II}\tHERV-K\tHML-2\tLTR5_Hs\tHERVK-int\t"
                f"solo_ltr\t{ORIGIN_SOLO_LTR_EXPANDED}\t7\ttrue\tsolo_expanded\n",
                encoding="utf-8",
            )

            rc = build_catalog_main([
                "--existing-catalog", str(seed_cat),
                "--discovery-tsv", str(audit_tsv),
                "--ref-build", "GRCh38",
                "--out-catalog", str(out_cat),
            ])
            self.assertEqual(rc, 0)
            loaded = load_locus_catalog(out_cat)
            self.assertEqual(len(loaded), 2)
            by_id = {r.locus_id: r for r in loaded}
            self.assertIn("CURATED_ERVW-1", by_id)
            self.assertEqual(by_id["CURATED_ERVW-1"].discovery_support_haps, 42)
            self.assertIn("pangenome_rmsk_validated", by_id["CURATED_ERVW-1"].locus_origin)
            self.assertEqual(by_id["CLUST_002"].nested_te_flag, "true")
            self.assertEqual(by_id["CLUST_002"].discovery_support_haps, 7)


class TestPilotSelection(unittest.TestCase):
    def test_deterministic_balanced_pilot_selection(self) -> None:
        records = parse_hml2_loci(REAL_HML2_LOCI_TSV)

        # Add synthetic curated coding HERVs, domesticated Metaviridae, HERV-W/H/E, segdup, and discoveries
        extras = [
            LocusRecord("CURATED_ERVW-1", "chr7", 10000, 19000, "-", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-W", "HERVW", "ERVW-1", "LTR17", "HERV17-int", "provirus", ORIGIN_CURATED_FUNCTIONAL, "env", "false", "false", 0, ""),
            LocusRecord("CURATED_ERVFRD-1", "chr6", 20000, 29000, "-", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-FRD", "HERVFRD", "ERVFRD-1", "MER50", "MER50I", "provirus", ORIGIN_CURATED_FUNCTIONAL, "env", "false", "false", 0, ""),
            LocusRecord("CURATED_ERV3-1", "chr7", 30000, 39000, "-", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-R", "HERVR", "ERV3-1", "LTR15", "HERV3-int", "provirus", ORIGIN_CURATED_FUNCTIONAL, "env", "false", "false", 0, ""),
            LocusRecord("CURATED_ERVH48-1", "chr21", 40000, 48000, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-Fb1", "HERVFb1", "ERVH48-1", "LTR48", "HERVH48-int", "provirus", ORIGIN_CURATED_FUNCTIONAL, "env", "false", "false", 0, ""),
            LocusRecord("CURATED_ERVV-1", "chr19", 50000, 56000, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-V", "HERVV", "ERVV-1", "MER66", "HERVV-int", "provirus", ORIGIN_CURATED_FUNCTIONAL, "env", "true", "false", 0, "known_segdup_risk"),
            LocusRecord("CURATED_ERVV-2", "chr19", 60000, 66000, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-V", "HERVV", "ERVV-2", "MER66", "HERVV-int", "provirus", ORIGIN_CURATED_FUNCTIONAL, "env", "true", "false", 0, "known_segdup_risk"),
            LocusRecord("CURATED_PNMA2", "chr8", 70000, 74000, "-", "GRCh38", ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, "PNMA", "PNMA2", "PNMA2", "", "", "host_gene", ORIGIN_DOMESTICATED_GENE, "gag;capsid", "false", "false", 0, ""),
            LocusRecord("CURATED_MOAP1", "chr14", 80000, 84000, "-", "GRCh38", ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, "PNMA", "MOAP1", "MOAP1", "", "", "host_gene", ORIGIN_DOMESTICATED_GENE, "gag;capsid", "false", "false", 0, ""),
            LocusRecord("CURATED_PEG10", "chr7", 90000, 99000, "+", "GRCh38", ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, "SIRH_RTL", "PEG10", "PEG10", "", "", "host_gene", ORIGIN_DOMESTICATED_GENE, "gag;pro;pol;capsid", "false", "false", 0, ""),
            LocusRecord("CURATED_RTL1", "chr14", 100000, 105000, "-", "GRCh38", ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, "SIRH_RTL", "RTL1", "RTL1", "", "", "host_gene", ORIGIN_DOMESTICATED_GENE, "gag;pro;pol;capsid", "false", "false", 0, ""),
            LocusRecord("CURATED_ARC", "chr8", 110000, 114000, "-", "GRCh38", ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, "ARC", "ARC", "ARC", "", "", "host_gene", ORIGIN_DOMESTICATED_GENE, "gag;capsid", "false", "false", 0, ""),
            LocusRecord("DISC_SOLO_1", "chr1", 200000, 200968, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", "HML-2", "", "LTR5_Hs", "", "solo_ltr", ORIGIN_SOLO_LTR_EXPANDED, "gag;pro;pol;env", "false", "false", 18, ""),
            LocusRecord("DISC_NONREF_1", "chr2", 300000, 300000, ".", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-W", "HERVW", "", "LTR17", "HERV17-int", "empty_site", ORIGIN_NONREF_INSERTION, "gag;pro;pol;env", "false", "false", 11, ""),
        ]
        for i in range(5):
            extras.append(LocusRecord(f"RT_HERVW_{i}", "chr3", 400000 + i * 20000, 408000 + i * 20000, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-W", "HERVW", "", "LTR17", "HERV17-int", "provirus", ORIGIN_RETROTECTOR, "gag;pro;pol;env", "true" if i == 0 else "false", "true" if i == 1 else "false", 0, ""))
            extras.append(LocusRecord(f"RT_HERVH_{i}", "chr4", 500000 + i * 20000, 507000 + i * 20000, "-", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-H", "HERVH", "", "LTR7", "HERVH-int", "provirus", ORIGIN_RETROTECTOR, "gag;pro;pol;env", "true" if i == 0 else "false", "true" if i == 1 else "false", 0, ""))
            extras.append(LocusRecord(f"RT_HERVE_{i}", "chr5", 600000 + i * 20000, 608500 + i * 20000, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, "HERV-E", "HERVE", "", "LTR2", "HERVE-int", "provirus", ORIGIN_RETROTECTOR, "gag;pro;pol;env", "true" if i == 0 else "false", "false", 0, ""))
            extras.append(LocusRecord(f"RT_HERVL_{i}", "chr6", 700000 + i * 20000, 706000 + i * 20000, "+", "GRCh38", ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_III, "HERV-L", "HERVL", "", "MLT2A1", "HERVL-int", "provirus", ORIGIN_RETROTECTOR, "gag;pro;pol", "false", "false", 0, ""))

        full = records + extras
        pilot_a, summary_a = select_pilot_loci(full, target_size=40)
        pilot_b, summary_b = select_pilot_loci(list(reversed(full)), target_size=40)

        self.assertEqual(pilot_a, pilot_b)
        self.assertEqual(summary_a, summary_b)
        self.assertEqual(len(pilot_a), 40)
        self.assertEqual(len({r.locus_id for r in pilot_a}), 40)

        cov = summary_a["attribute_coverage"]
        self.assertGreaterEqual(cov["hml2_controls"], 4)
        self.assertGreaterEqual(cov["coding_hervs"], 5)
        self.assertGreaterEqual(cov["domesticated_metaviridae"], 5)
        self.assertGreaterEqual(cov["herv_w"], 3)
        self.assertGreaterEqual(cov["herv_h"], 3)
        self.assertGreaterEqual(cov["herv_e"], 3)
        self.assertGreaterEqual(cov["segdup_true"], 3)
        self.assertGreaterEqual(cov["discovery_solo_ltr_expanded"], 1)
        self.assertGreaterEqual(cov["discovery_nonref_insertion"], 1)

        # CLI round-trip test
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            cat_path = tmp / "catalog.tsv"
            pilot_path = tmp / "pilot.tsv"
            sum_path = tmp / "pilot_summary.json"
            from pan_herv.schema import atomic_write_tsv
            atomic_write_tsv(cat_path, (r.to_row() for r in full), LOCUS_CATALOG_COLUMNS)
            rc = pilot_main([
                "--catalog", str(cat_path),
                "--out-pilot", str(pilot_path),
                "--out-summary", str(sum_path),
                "--target-size", "36",
            ])
            self.assertEqual(rc, 0)
            loaded_pilot = load_locus_catalog(pilot_path)
            self.assertEqual(len(loaded_pilot), 36)


class TestSlurmTemplatesSyntax(unittest.TestCase):
    def test_slurm_scripts_pass_bash_syntax_check(self) -> None:
        expected_scripts = [
            "run_pan_herv_discovery.sbatch",
            "run_pan_herv_extract_batch.sbatch",
            "run_pan_herv_orf_combine.sbatch",
        ]
        for name in expected_scripts:
            script_path = SLURM_DIR / name
            self.assertTrue(script_path.exists(), f"Missing SLURM template: {script_path}")
            proc = subprocess.run(
                ["bash", "-n", str(script_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(
                proc.returncode,
                0,
                f"bash -n failed for {name}: {proc.stderr}",
            )
            text = script_path.read_text(encoding="utf-8")
            self.assertIn("/cluster/tufts/coffinlab/dworst01/", text)
            self.assertIn("pangenome_analysis", text)
            self.assertIn("GENERATION_ID", text)

    def test_official_geve_hsap38_excludes_line1_and_converts_1based(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            geve = Path(tmp) / "Hsap38.txt"
            geve.write_text(
                "ID\tchr\tstart\tend\tstrand\tAA_length\tmethod\tN_cnt\tMetID\tMet_AA_length\tHMM_profile\tViral_BLAST\tNR_BLAST\tEVE_BLAST\tRetroTector\tRepbase\n"
                "Hsap38.chr1.74855.76774.+\t1\t74855\t76774\t+\t640\t6\t0\tM1\t598\tpol,RVT_1\t-\t-\t-\t.\tL1PA2|LINE/L1 L1MC5a|LINE/L1\n"
                "Hsap38.chr1.895601.896266.-\t1\t895601\t896266\t-\t222\t7\t0\tM2\t123\tINT,INT_betaretroviridae|RT,RT_betaretroviridae\t-\t-\t-\tPol|b|HERV-K10\tHERVK9-int|LTR/ERVK\n",
                encoding="utf-8",
            )
            recs = parse_geve_tsv(geve, ref_build="GRCh38", min_aa=150)
            self.assertEqual(len(recs), 1)
            self.assertEqual(recs[0].chrom, "chr1")
            self.assertEqual(recs[0].start, 895600)
            self.assertEqual(recs[0].end, 896266)
            self.assertEqual(recs[0].family, "HERV-K")
            self.assertEqual(recs[0].subfamily, "HML-3")
            self.assertIn("pol", recs[0].expected_domains)


if __name__ == "__main__":
    unittest.main()
