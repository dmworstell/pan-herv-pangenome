"""Unit tests for production scaling: --slices-fasta, ORF dedup & frameshift rescue,
streaming combine parity, shard_runner collation/execution, and HML-2 scan aggregation.
"""
from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from pan_herv.extraction.assembly_extract import (
    AnchorTierMeta,
    PafHit,
    extract_assembly_batch,
)
from pan_herv.extraction.hml2_scanner import (
    HML2_SCAN_COLUMNS,
    aggregate_hml2_scan_dir,
)
from pan_herv.orf.combine import run_combine_pipeline
from pan_herv.orf.domain_annotator import DomainHit, summarize_orf_domains
from pan_herv.orf.orf_caller import (
    evaluate_frameshift_rescue_orfs,
    main as orf_caller_main,
    read_fasta,
    write_fasta,
)
from pan_herv.orf.shard_runner import collate_to_shards, run_orf_shard
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    LOCUS_CATALOG_COLUMNS,
    atomic_write_tsv,
    read_tsv,
)


class TestProductionScaling(unittest.TestCase):
    def test_slices_fasta_single_file_per_assembly(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            asm_fa = root / "asm.fa"
            # Two synthetic loci on ctg1
            seq = "A" * 500 + ("GCT" * 100) + "C" * 500 + ("TGC" * 100) + "G" * 500
            write_fasta(asm_fa, [("ctg1", seq)])

            meta = {
                "LOC_A": [
                    AnchorTierMeta(
                        locus_id="LOC_A", flank_tier=200, a5_start=800, a5_end=1000, a3_start=1300, a3_end=1500,
                        ref_gap=300, chrom="chr1", ref_build="GRCh38", expected_strand="+",
                        a5_name="LOC_A|5p|f200", a3_name="LOC_A|3p|f200", locus_start=1000, locus_end=1300,
                    )
                ],
                "LOC_B": [
                    AnchorTierMeta(
                        locus_id="LOC_B", flank_tier=200, a5_start=2800, a5_end=3000, a3_start=3300, a3_end=3500,
                        ref_gap=300, chrom="chr1", ref_build="GRCh38", expected_strand="-",
                        a5_name="LOC_B|5p|f200", a3_name="LOC_B|3p|f200", locus_start=3000, locus_end=3300,
                    )
                ],
            }
            hits = {
                "LOC_A|5p|f200": [PafHit("LOC_A|5p|f200", 200, 0, 200, "+", "ctg1", len(seq), 300, 500, 200, 200, 60)],
                "LOC_A|3p|f200": [PafHit("LOC_A|3p|f200", 200, 0, 200, "+", "ctg1", len(seq), 800, 1000, 200, 200, 60)],
                "LOC_B|5p|f200": [PafHit("LOC_B|5p|f200", 200, 0, 200, "+", "ctg1", len(seq), 1100, 1300, 200, 200, 60)],
                "LOC_B|3p|f200": [PafHit("LOC_B|3p|f200", 200, 0, 200, "+", "ctg1", len(seq), 1600, 1800, 200, 200, 60)],
            }
            out_mf = root / "asm.manifest.tsv"
            out_fa = root / "asm.slices.fa"
            rows = extract_assembly_batch(
                meta,
                hits,
                sample_id="HG002",
                haplotype="1",
                out_manifest=out_mf,
                asm_fasta=asm_fa,
                slices_fasta=out_fa,
                pad=50,
                default_inner_buffer=0,
            )
            self.assertEqual(len(rows), 2)
            self.assertTrue(all(r["extraction_status"] == "OK" for r in rows))
            self.assertTrue(all(r["fasta_path"] == str(out_fa) for r in rows))
            recs = read_fasta(out_fa)
            self.assertEqual(len(recs), 2)
            ids = {hdr.split()[0] for hdr, _ in recs}
            self.assertEqual(ids, {"LOC_A|HG002#1", "LOC_B|HG002#1"})

    def test_orf_dedup_and_frameshift_rescue(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Non-ATG stop-to-stop frame of 132 aa in frame 0 only (stops in frames +1 and +2)
            fs_body = "CTTGACCTAATC" * 33
            dna = "TAA" + fs_body + "TGA"
            hap_fa = root / "haps.fa"
            write_fasta(hap_fa, [
                ("LOC1|HG001#1", dna),
                ("LOC1|HG002#1", dna),
            ])
            out_tsv = root / "loc1.orf.tsv"
            out_faa = root / "loc1.orf.faa"
            orf_caller_main([
                "--hap-fasta", str(hap_fa),
                "--output-tsv", str(out_tsv),
                "--output-faa", str(out_faa),
                "--mode", "met_to_stop",
                "--min-aa-len", "100",
                "--strand", "+",
                "--rescue-frameshift-orfs",
            ])
            rows = read_tsv(out_tsv)
            self.assertEqual(len(rows), 2)
            self.assertEqual([r["id_full"] for r in rows], ["HG001#1", "HG002#1"])
            self.assertEqual(rows[0]["orf_id"], "LOC1|HG001#1_fs_orf_1")
            self.assertEqual(rows[1]["orf_id"], "LOC1|HG002#1_fs_orf_1")
            self.assertTrue(all(r["annotation_source"] == "stop_to_stop_frameshift_rescue" for r in rows))

            # Also test evaluate_frameshift_rescue_orfs against reference
            rescued = evaluate_frameshift_rescue_orfs(dna, dna, [], min_aa_len=100, strands=("+",))
            self.assertEqual(len(rescued), 1)
            self.assertEqual(rescued[0].annotation_source, "stop_to_stop_frameshift_rescue")
            self.assertEqual(rescued[0].orf_aa_len, 132)

    def test_domain_summary_orf2p_and_coords(self) -> None:
        hits = {
            "L1|HG002#1__orf_1": [
                DomainHit("L1|HG002#1__orf_1", "Exo_endo_phos", "PF03372", 1275, 220, 1e-40, 140.0, 1, 1, 1e-40, 1e-40, 140.0, 1, 220, 15, 235, 14, 236, 0.99, "EN", "orf2p_en", "orf2p", ELEMENT_CLASS_LINE1),
                DomainHit("L1|HG002#1__orf_1", "RVT_1", "PF00078", 1275, 250, 1e-60, 210.0, 1, 1, 1e-60, 1e-60, 210.0, 1, 250, 500, 750, 498, 752, 0.99, "RT", "pol", "pol", "Shared_Retroid"),
            ]
        }
        summaries = summarize_orf_domains(hits)
        s = summaries["L1|HG002#1__orf_1"]
        self.assertEqual(s.primary_feature, "orf2p")
        self.assertEqual(s.domain_hits_str, "Exo_endo_phos;RVT_1")
        self.assertEqual(s.domain_coords_str, "Exo_endo_phos:15-235;RVT_1:500-750")

    def test_shard_runner_and_streaming_combine_parity(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Synthetic reference with 2 intact loci
            orf_a = "ATG" + ("GCT" * 120) + "TAA"
            orf_b = "ATG" + ("TGC" * 110) + "TGA"
            ref_seq = ("N" * 50) + orf_a + ("N" * 100) + orf_b + ("N" * 50)
            ref_fa = root / "ref.fa"
            write_fasta(ref_fa, [("chr1", ref_seq)])

            cat_path = root / "catalog.tsv"
            cat_rows = [
                {
                    "locus_id": "LOC_A", "chrom": "chr1", "start": 50, "end": 50 + len(orf_a), "strand": "+",
                    "ref_build": "GRCh38", "element_class": ELEMENT_CLASS_HERV, "retroviral_class": "Class_II",
                    "family": "HERV-K", "subfamily": "HML-2", "gene_symbol": "", "ltr_rmsk_names": "LTR5_Hs",
                    "int_rmsk_names": "HERVK-int", "ref_state": "provirus", "locus_origin": "test",
                    "expected_domains": "gag", "segdup_flag": "false", "nested_te_flag": "false",
                    "discovery_support_haps": 0, "notes": "",
                },
                {
                    "locus_id": "LOC_B", "chrom": "chr1", "start": 50 + len(orf_a) + 100, "end": 50 + len(orf_a) + 100 + len(orf_b), "strand": "+",
                    "ref_build": "GRCh38", "element_class": ELEMENT_CLASS_LINE1, "retroviral_class": "NonLTR_LINE1",
                    "family": "LINE-1", "subfamily": "L1HS", "gene_symbol": "", "ltr_rmsk_names": "",
                    "int_rmsk_names": "L1HS", "ref_state": "provirus", "locus_origin": "test",
                    "expected_domains": "orf1p;orf2p", "segdup_flag": "false", "nested_te_flag": "false",
                    "discovery_support_haps": 0, "notes": "",
                },
            ]
            atomic_write_tsv(cat_path, cat_rows, LOCUS_CATALOG_COLUMNS)

            # Two assembly multi-FASTAs + combined manifest
            s1_fa = root / "HG001.1.slices.fa"
            s2_fa = root / "HG002.1.slices.fa"
            write_fasta(s1_fa, [("LOC_A|HG001#1", orf_a), ("LOC_B|HG001#1", orf_b)])
            write_fasta(s2_fa, [("LOC_A|HG002#1", orf_a)])

            mf_path = root / "manifest.tsv"
            mf_cols = (
                "locus_id", "sample_id", "haplotype", "id_full", "ref_build",
                "extraction_status", "status_detail", "contig", "qstart", "qend",
                "inner_lo", "inner_hi", "strand", "ref_gap", "extracted_span",
                "span_delta", "anchor_flank_bp", "used_bam_prior", "fasta_path", "seq_header",
            )
            mf_rows = [
                {"locus_id": "LOC_A", "sample_id": "HG001", "haplotype": "1", "id_full": "HG001#1", "ref_build": "GRCh38", "extraction_status": "OK", "status_detail": "ok_batch_pair", "contig": "c1", "qstart": 0, "qend": len(orf_a), "inner_lo": 0, "inner_hi": len(orf_a), "strand": "+", "ref_gap": len(orf_a), "extracted_span": len(orf_a), "span_delta": 0, "anchor_flank_bp": 2500, "used_bam_prior": "false", "fasta_path": str(s1_fa), "seq_header": "LOC_A|HG001#1"},
                {"locus_id": "LOC_B", "sample_id": "HG001", "haplotype": "1", "id_full": "HG001#1", "ref_build": "GRCh38", "extraction_status": "OK", "status_detail": "ok_batch_pair", "contig": "c1", "qstart": 0, "qend": len(orf_b), "inner_lo": 0, "inner_hi": len(orf_b), "strand": "+", "ref_gap": len(orf_b), "extracted_span": len(orf_b), "span_delta": 0, "anchor_flank_bp": 2500, "used_bam_prior": "false", "fasta_path": str(s1_fa), "seq_header": "LOC_B|HG001#1"},
                {"locus_id": "LOC_A", "sample_id": "HG002", "haplotype": "1", "id_full": "HG002#1", "ref_build": "GRCh38", "extraction_status": "OK", "status_detail": "ok_batch_pair", "contig": "c1", "qstart": 0, "qend": len(orf_a), "inner_lo": 0, "inner_hi": len(orf_a), "strand": "+", "ref_gap": len(orf_a), "extracted_span": len(orf_a), "span_delta": 0, "anchor_flank_bp": 2500, "used_bam_prior": "false", "fasta_path": str(s2_fa), "seq_header": "LOC_A|HG002#1"},
                {"locus_id": "LOC_B", "sample_id": "HG002", "haplotype": "1", "id_full": "HG002#1", "ref_build": "GRCh38", "extraction_status": "Insertion_Absent", "status_detail": "empty_preintegration_site", "contig": "c1", "qstart": 0, "qend": 10, "inner_lo": 0, "inner_hi": 10, "strand": "+", "ref_gap": len(orf_b), "extracted_span": 10, "span_delta": -len(orf_b) + 10, "anchor_flank_bp": 2500, "used_bam_prior": "false", "fasta_path": "", "seq_header": ""},
            ]
            atomic_write_tsv(mf_path, mf_rows, mf_cols)

            # Collate into 2 shards & run both shards
            shard_dir = root / "shards"
            col_stats = collate_to_shards(catalog_tsv=cat_path, manifest_tsv=mf_path, ref_build="GRCh38", out_dir=shard_dir, num_shards=2)
            self.assertEqual(col_stats["records_collated"], 3)
            self.assertEqual(col_stats["loci_collated"], 2)

            orf_dir = root / "shard_orfs"
            dom_dir = root / "shard_doms"
            for s in (1, 2):
                run_orf_shard(
                    shard_fasta=shard_dir / f"shard_{s:03d}.slices.fa",
                    worklist_tsv=shard_dir / f"shard_{s:03d}.worklist.tsv",
                    ref_fasta=ref_fa,
                    out_orf_tsv=orf_dir / f"shard_{s:03d}.orf.tsv",
                    out_domains_tsv=dom_dir / f"shard_{s:03d}.domains.tsv",
                    threads=1,
                )

            # Compare in-memory vs streaming combine outputs
            mem_u, mem_l, mem_d = root / "mem_u.tsv", root / "mem_l.tsv", root / "mem_d.tsv"
            str_u, str_l, str_d = root / "str_u.tsv", root / "str_l.tsv", root / "str_d.tsv"
            run_combine_pipeline(catalog_tsv=cat_path, manifest_tsv=mf_path, orf_inputs=[orf_dir], out_unified_tsv=mem_u, out_locus_summary_tsv=mem_l, out_donor_burden_tsv=mem_d, streaming=False)
            run_combine_pipeline(catalog_tsv=cat_path, manifest_tsv=mf_path, orf_inputs=[orf_dir], out_unified_tsv=str_u, out_locus_summary_tsv=str_l, out_donor_burden_tsv=str_d, streaming=True)

            self.assertEqual(mem_l.read_text(encoding="utf-8"), str_l.read_text(encoding="utf-8"))
            self.assertEqual(mem_d.read_text(encoding="utf-8"), str_d.read_text(encoding="utf-8"))
            mem_u_rows = sorted(read_tsv(mem_u), key=lambda r: (r["locus_id"], r["id_full"], r["feature_name"]))
            str_u_rows = sorted(read_tsv(str_u), key=lambda r: (r["locus_id"], r["id_full"], r["feature_name"]))
            self.assertEqual(mem_u_rows, str_u_rows)

    def test_aggregate_hml2_scan_dir(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sdir = root / "scans"
            sdir.mkdir()
            for hap in ("HG001#1", "HG002#2"):
                rows = [{
                    "haplotype_id": hap, "hit_id": "HML2_00001", "element_type": "HML2_PROVIRUS",
                    "classification": "NOVEL_NONREF_HML2_PROVIRUS", "matched_catalog_id": "",
                    "ref_build": "GRCh38", "ref_chrom": "chr5", "ref_start": 100000, "ref_end": 100020,
                    "ref_span": 20, "asm_contig": "ctg1", "asm_start": 5000, "asm_end": 14400,
                    "asm_span": 9400, "span_delta": 9380, "strand": "+", "ltr_bp": 1936, "internal_bp": 7464,
                    "has_5p_ltr": "true", "has_3p_ltr": "true", "ref_rmsk_summary": "", "flank_mapq_min": 60, "notes": "segments=3",
                }]
                atomic_write_tsv(sdir / f"{hap.replace('#', '.')}.GRCh38.hml2_scan.tsv", rows, HML2_SCAN_COLUMNS)
            out_all = root / "all.tsv"
            out_sum = root / "sum.tsv"
            stats = aggregate_hml2_scan_dir(sdir, out_all_tsv=out_all, out_summary_tsv=out_sum)
            self.assertEqual(stats["total_hits"], 2)
            self.assertEqual(stats["clustered_loci"], 1)
            srows = read_tsv(out_sum)
            self.assertEqual(srows[0]["n_haplotypes"], "2")
            self.assertEqual(srows[0]["n_unique_donors"], "2")
            self.assertEqual(srows[0]["n_with_both_ltrs"], "2")


if __name__ == "__main__":
    unittest.main()
