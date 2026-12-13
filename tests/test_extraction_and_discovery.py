"""Comprehensive unit and integration tests for pan_herv.extraction modules."""
from __future__ import annotations

import gzip
import random
import tempfile
import unittest
from pathlib import Path
from typing import List

from pan_herv.extraction import (
    ANCHOR_METADATA_COLUMNS,
    DISCOVERY_AUDIT_COLUMNS,
    AnchorTierMeta,
    FastaReader,
    PafHit,
    PositionalPrior,
    RepeatIndex,
    RepeatRecord,
    anchor_inner_in_asm,
    best_unique,
    build_batch_anchors,
    classify_component_type,
    classify_element_class,
    classify_nested_te,
    clean_anchor,
    cluster_and_classify_discoveries,
    derive_priors_from_global_paf,
    detect_repeat_format,
    discover_via_rmsk_crosscheck,
    extract_assembly_batch,
    is_erv_internal,
    is_erv_or_ltr_retroelement,
    is_ltr_component,
    load_anchor_metadata,
    load_positional_priors,
    load_repeats,
    make_anchor_name,
    parse_anchor_name,
    parse_bed,
    parse_paf,
    parse_paf_lines,
    parse_repeatmasker_out,
    parse_ucsc_rmsk,
    revcomp,
    run_haplotype_discovery,
    scan_paf_cigar_insertions,
    scan_vcf_insertions,
    select_pair,
    stitch_assembly_elements,
    write_discovery_outputs,
    write_fai,
)
from pan_herv.extraction import assembly_extract, discovery, flank_anchors, repeat_mask
from pan_herv.schema import (
    BIOLOGICAL_ABSENCE,
    DISCOVERY_ALREADY_IN_CATALOG,
    DISCOVERY_NONREF_INSERTION,
    DISCOVERY_REF_PROVIRUS_UNLISTED,
    DISCOVERY_SOLO_LTR_HIDING_PROVIRUS,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_LTR,
    EXTRACTION_MANIFEST_COLUMNS,
    LOCUS_CATALOG_COLUMNS,
    ORIGIN_NONREF_INSERTION,
    ORIGIN_RMSK_PROVIRUS_UNLISTED,
    ORIGIN_SOLO_LTR_EXPANDED,
    TECHNICAL_ERROR,
    LocusRecord,
    atomic_write_tsv,
    load_locus_catalog,
    read_tsv,
)


def _deterministic_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=length))


def _write_wrapped_fasta(path: Path, records: List[tuple], wrap: int = 60, crlf: bool = False) -> None:
    eol = "\r\n" if crlf else "\n"
    with path.open("w", encoding="utf-8", newline="") as fh:
        for name, seq in records:
            fh.write(f">{name}{eol}")
            for i in range(0, len(seq), wrap):
                fh.write(seq[i : i + wrap] + eol)


def _make_paf_hit(
    qname: str,
    qlen: int,
    qs: int,
    qe: int,
    strand: str,
    ctg: str,
    tlen: int,
    ts: int,
    te: int,
    nmatch: int,
    blen: int,
    mapq: int,
    tags: dict | None = None,
) -> PafHit:
    return PafHit(
        qname=qname,
        qlen=qlen,
        qs=qs,
        qe=qe,
        strand=strand,
        ctg=ctg,
        tlen=tlen,
        ts=ts,
        te=te,
        nmatch=nmatch,
        blen=blen,
        mapq=mapq,
        tags=tags or {},
    )


class TestRepeatMask(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_parse_rmsk_out_and_gz(self) -> None:
        rmsk_out_text = (
            "   SW   perc perc perc  query      position in query           matching       repeat              position in repeat\n"
            "score   div. del. ins.  sequence    begin     end    (left)    repeat         class/family      begin  end    (left)   ID\n"
            "\n"
            " 8200    1.2  0.1  0.0  chr1        1001     1968 (248954454) +  LTR5_Hs        LTR/ERVK             1  968      (0)  101\n"
            "45000    2.5  0.3  0.2  chr1        1969     9500 (248946922) C  HERVK-int      LTR/ERVK           (0) 7532        1  101 *\n"
            " 2300    8.0  0.0  0.0  chr1       12001    12300 (248944122) +  AluY           SINE/Alu             1  300      (5)  102\n"
            "15000    4.1  0.5  0.1  chr2       20001    23500 (242170029) C  Gypsy1-I       LTR/Gypsy          (0) 3500        1  103\n"
            " 4100    5.0  0.0  0.0  chr2       30001    31800 (242161729) +  SVA_D          Retroposon/SVA       1 1800      (0)  104\n"
            "12000    3.3  0.2  0.1  chr2       40001    46000 (242147529) +  L1HS           LINE/L1              1 6000      (0)  105\n"
        )
        out_path = self.tmp / "sample.out"
        out_path.write_text(rmsk_out_text, encoding="utf-8")
        gz_path = self.tmp / "sample.out.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
            fh.write(rmsk_out_text)

        self.assertEqual(detect_repeat_format(out_path), "rmsk_out")
        self.assertEqual(detect_repeat_format(gz_path), "rmsk_out")

        recs = list(parse_repeatmasker_out(out_path))
        recs_gz = list(load_repeats(gz_path))
        self.assertEqual(recs, recs_gz)
        self.assertEqual(len(recs), 6)

        # 1-based inclusive -> 0-based half-open conversion and C -> - normalization
        self.assertEqual((recs[0].chrom, recs[0].start, recs[0].end, recs[0].strand), ("chr1", 1000, 1968, "+"))
        self.assertEqual((recs[1].chrom, recs[1].start, recs[1].end, recs[1].strand), ("chr1", 1968, 9500, "-"))
        self.assertEqual(recs[1].rmsk_id, "101")
        self.assertTrue(is_ltr_component(recs[0]))
        self.assertTrue(is_erv_internal(recs[1]))
        self.assertEqual(classify_element_class(recs[0]), ELEMENT_CLASS_HERV)
        self.assertEqual(classify_element_class(recs[3]), ELEMENT_CLASS_METAVIRIDAE)
        self.assertTrue(is_erv_internal(recs[3]))
        self.assertEqual(classify_nested_te(recs[2]), "SINE/Alu")
        self.assertEqual(classify_nested_te(recs[4]), "Retroposon/SVA")
        self.assertEqual(classify_nested_te(recs[5]), "LINE/L1")
        self.assertIsNone(classify_element_class(recs[2]))

    def test_parse_ucsc_rmsk_gz_and_bed(self) -> None:
        ucsc_lines = [
            "\t".join(["585", "8200", "12", "1", "0", "chr1", "1000", "1968", "-100", "+", "LTR5_Hs", "LTR", "ERVK", "1", "968", "0", "1"]),
            "\t".join(["585", "4100", "35", "2", "1", "chr1", "5000", "6200", "-100", "C", "HERV17-int", "LTR", "ERV1", "-10", "1200", "1", "2"]),
            "\t".join(["585", "1200", "90", "0", "0", "chr3", "8000", "8500", "-100", "-", "Copia1_LTR", "LTR", "Copia", "1", "500", "0", "3"]),
        ]
        ucsc_gz = self.tmp / "rmsk.txt.gz"
        with gzip.open(ucsc_gz, "wt", encoding="utf-8") as fh:
            fh.write("\n".join(ucsc_lines) + "\n")

        self.assertEqual(detect_repeat_format(ucsc_gz), "ucsc_rmsk")
        recs = list(parse_ucsc_rmsk(ucsc_gz))
        self.assertEqual(len(recs), 3)
        self.assertEqual((recs[0].start, recs[0].end, recs[0].div_pct), (1000, 1968, 1.2))
        self.assertEqual(recs[1].strand, "-")
        self.assertEqual(classify_component_type(recs[1]), "internal")
        self.assertEqual(classify_element_class(recs[2]), ELEMENT_CLASS_OTHER_LTR)

        bed_path = self.tmp / "repeats.bed"
        bed_path.write_text(
            "track name=rmsk\n"
            "chr1\t1000\t1968\tLTR5_Hs|LTR/ERVK\t8200\t+\n"
            "chr1\t2000\t3000\tHERVH-int\t5000\tC\n"
            "chr1\t4000\t4300\tAluSx\n",
            encoding="utf-8",
        )
        bed_recs = list(parse_bed(bed_path))
        self.assertEqual(len(bed_recs), 3)
        self.assertEqual(bed_recs[0].rep_family, "ERVK")
        self.assertEqual((bed_recs[1].strand, bed_recs[1].rep_class), ("-", "LTR"))
        self.assertTrue(is_erv_internal(bed_recs[1]))
        self.assertEqual(classify_nested_te(bed_recs[2]), "SINE/Alu")

    def test_repeat_index_overlaps_with_long_enclosing_interval(self) -> None:
        # Include a very long interval starting way upstream of the query to verify prefix_max_end bisect.
        records = [
            RepeatRecord("chr1", 100, 50000, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("chr1", 2000, 2500, "+", "AluY", "SINE", "Alu"),
            RepeatRecord("chr1", 10000, 11000, "-", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("chr1", 60000, 61000, "+", "LTR7", "LTR", "ERV1"),
        ]
        idx = RepeatIndex.from_records(records)
        self.assertEqual(len(idx), 4)

        hits = idx.overlaps("chr1", 40000, 41000)
        self.assertEqual([h.rep_name for h in hits], ["HERVK-int"])

        # Exact half-open boundary exclusion
        self.assertEqual(idx.overlaps("chr1", 61000, 62000), [])
        self.assertEqual(idx.overlaps("chr1", 59000, 60000), [])
        self.assertEqual([h.rep_name for h in idx.overlaps("chr1", 59999, 60001)], ["LTR7"])

        # Predicate filtering
        erv_hits = idx.overlaps("chr1", 2000, 2600, predicate=is_erv_or_ltr_retroelement)
        self.assertEqual([h.rep_name for h in erv_hits], ["HERVK-int"])

    def test_repeat_mask_cli(self) -> None:
        bed_path = self.tmp / "cli.bed"
        bed_path.write_text(
            "chr1\t1000\t2000\tLTR5_Hs|LTR/ERVK\t500\t+\n"
            "chr1\t3000\t3300\tAluY|SINE/Alu\t200\t+\n",
            encoding="utf-8",
        )
        out_tsv = self.tmp / "rmsk_out.tsv"
        rc = repeat_mask.main(["--input", str(bed_path), "--only-ltr-erv", "--out", str(out_tsv)])
        self.assertEqual(rc, 0)
        rows = read_tsv(out_tsv)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["rep_name"], "LTR5_Hs")
        self.assertEqual(rows[0]["component_type"], "ltr")


class TestFlankAnchors(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_pure_python_fasta_fai_and_memory_and_gzip(self) -> None:
        seq1 = _deterministic_dna(250, seed=1)
        seq2 = _deterministic_dna(185, seed=2)
        fa_path = self.tmp / "ref.fa"
        _write_wrapped_fasta(fa_path, [("chr1", seq1), ("chr2", seq2)], wrap=60, crlf=True)

        # Without .fai -> memory mode
        with FastaReader(fa_path, use_pysam=False) as reader:
            self.assertEqual(reader.mode, "memory")
            self.assertEqual(reader.fetch("chr1", 55, 130), seq1[55:130])
            self.assertEqual(reader.fetch("chr2", 0, 185), seq2)

        # Generate .fai in pure Python -> random-access fai mode across CRLF line breaks
        fai = write_fai(fa_path)
        self.assertTrue(fai.exists())
        with FastaReader(fa_path, use_pysam=False) as reader:
            self.assertEqual(reader.mode, "fai")
            self.assertEqual(reader.get_length("chr1"), 250)
            self.assertEqual(reader.fetch("chr1", 0, 60), seq1[0:60])
            self.assertEqual(reader.fetch("chr1", 59, 62), seq1[59:62])
            self.assertEqual(reader.fetch("chr1", 55, 250), seq1[55:250])
            self.assertEqual(reader.fetch("chr2", 118, 185), seq2[118:185])

        # Gzip FASTA -> memory mode transparently
        gz_fa = self.tmp / "ref.fa.gz"
        with gzip.open(gz_fa, "wt", encoding="utf-8") as fh:
            fh.write(f">chr1\n{seq1}\n")
        with FastaReader(gz_fa, use_pysam=False) as reader:
            self.assertEqual(reader.fetch("chr1", 10, 40), seq1[10:40])

        self.assertEqual(revcomp("ACGTNry"), "ryNACGT")

    def test_clean_anchor_wide_vs_narrow_neighbor_gap(self) -> None:
        # Reference locus at [50000, 59000], inner_buffer=500 -> 5p inner_edge=49500, 3p inner_edge=59500
        # 5p side: separate neighbor LTR at [44500, 45500] -> gap = 49500 - 45500 = 4000 >= 3500 (WIDE!)
        # 3p side: abutting LTR at [59700, 60600] -> gap = 59700 - 59500 = 200 < 3500 (NARROW!)
        # Also place an AluY inside the clean 5p gap -> must NOT trigger walking (non-ERV repeat)
        # Also place a tiny 100bp LTR fragment inside 5p -> must be ignored (< min_repeat_len=200)
        idx = RepeatIndex.from_records([
            RepeatRecord("chr1", 44500, 45500, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("chr1", 47000, 47300, "+", "AluY", "SINE", "Alu"),
            RepeatRecord("chr1", 48000, 48100, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("chr1", 59700, 60600, "+", "LTR5_Hs", "LTR", "ERVK"),
        ])

        # Wide gap on 5p: anchor INSIDE clean gap [45500 + 200, 49500] = [45700, 49500]
        a5s, a5e = clean_anchor(
            idx, "chr1", 49500, "5p", 5000, 100000, target_family="HERV-K", min_gap_anchor=3500
        )
        self.assertEqual((a5s, a5e), (45700, 49500))

        # Narrow gap on 3p: walk OUTWARD past abutting repeat [59700, 60600] -> starts at 60600 + 200 = 60800
        a3s, a3e = clean_anchor(
            idx, "chr1", 59500, "3p", 5000, 100000, target_family="HERV-K", min_gap_anchor=3500
        )
        self.assertEqual((a3s, a3e), (60800, 65800))

    def test_clean_anchor_abutting_plus_distant_separate_neighbor(self) -> None:
        # 5p inner_edge = 50000, flank = 12000 ([38000, 50000]):
        # Abutting repeat at [49200, 49800] (gap 200 < 3500) + distant separate neighbor at [44500, 45200] (3800bp away from 49000).
        idx = RepeatIndex.from_records([
            RepeatRecord("chr1", 44500, 45200, "+", "LTR7", "LTR", "ERV1"),
            RepeatRecord("chr1", 49200, 49800, "+", "LTR7", "LTR", "ERV1"),
        ])
        a5s, a5e = clean_anchor(idx, "chr1", 50000, "5p", 12000, 100000, min_gap_anchor=3500)
        # Should step past [49200, 49800] to inner_edge=49000, then anchor inside the 3800bp gap [45400, 49000]
        self.assertEqual((a5s, a5e), (45400, 49000))

    def test_build_batch_anchors_and_cli(self) -> None:
        ref_fa = self.tmp / "ref.fa"
        chr1_seq = _deterministic_dna(120000, seed=10)
        _write_wrapped_fasta(ref_fa, [("chr1", chr1_seq)])
        write_fai(ref_fa)

        catalog_path = self.tmp / "loci_catalog.tsv"
        loci = [
            LocusRecord(
                locus_id="HML2_1q22",
                chrom="chr1",
                start=50000,
                end=59000,
                strand="-",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV,
                retroviral_class="Class_II",
                family="HERV-K",
                subfamily="HML-2",
                ltr_rmsk_names="LTR5_Hs",
                int_rmsk_names="HERVK-int",
                ref_state="provirus",
                locus_origin="curated_functional",
            ),
            LocusRecord(
                locus_id="MISSING_CHR_LOCUS",
                chrom="chrUn_missing",
                start=1000,
                end=2000,
                strand="+",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV,
            ),
        ]
        atomic_write_tsv(catalog_path, [r.to_row() for r in loci], LOCUS_CATALOG_COLUMNS)

        rmsk_bed = self.tmp / "ref.bed"
        rmsk_bed.write_text("chr1\t50000\t59000\tHERVK-int|LTR/ERVK\t9000\t-\n", encoding="utf-8")

        out_fa = self.tmp / "all_loci_anchors.fa"
        out_meta = self.tmp / "anchor_metadata.tsv"
        rc = flank_anchors.main([
            "--catalog", str(catalog_path),
            "--ref", str(ref_fa),
            "--rmsk", str(rmsk_bed),
            "--out-fasta", str(out_fa),
            "--out-meta", str(out_meta),
            "--flanks", "5000,12000",
            "--inner", "500",
        ])
        self.assertEqual(rc, 0)

        meta_rows = read_tsv(out_meta)
        self.assertEqual(len(meta_rows), 4)  # 2 loci x 2 tiers
        for col in ANCHOR_METADATA_COLUMNS[:10]:
            self.assertIn(col, meta_rows[0])

        meta_by_locus = load_anchor_metadata(out_meta)
        t5 = meta_by_locus["HML2_1q22"][0]
        self.assertEqual((t5.flank_tier, t5.a5_start, t5.a5_end, t5.a3_start, t5.a3_end), (5000, 44500, 49500, 59500, 64500))
        self.assertEqual(t5.ref_gap, 10000)
        self.assertEqual(t5.expected_strand, "-")
        self.assertEqual(meta_by_locus["MISSING_CHR_LOCUS"][0].anchor_status, "FAIL_chrom_not_in_ref")

        # Verify exact sequence written to batched multi-FASTA
        with FastaReader(out_fa, use_pysam=False) as anchor_fa:
            self.assertEqual(anchor_fa.fetch(t5.a5_name, 0, 5000), chr1_seq[44500:49500])
            self.assertEqual(anchor_fa.fetch(t5.a3_name, 0, 5000), chr1_seq[59500:64500])
        self.assertEqual(parse_anchor_name(t5.a5_name), ("HML2_1q22", 5000, "5p"))


class TestAssemblyExtract(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_anchor_inner_and_best_unique(self) -> None:
        h_plus_5 = _make_paf_hit("a5", 5000, 0, 5000, "+", "ctg1", 200000, 10000, 15000, 4900, 5000, 60)
        h_plus_3 = _make_paf_hit("a3", 5000, 0, 5000, "+", "ctg1", 200000, 25000, 30000, 4900, 5000, 60)
        self.assertEqual(anchor_inner_in_asm(h_plus_5, "5p"), 15000)
        self.assertEqual(anchor_inner_in_asm(h_plus_3, "3p"), 25000)

        h_minus_5 = _make_paf_hit("a5", 5000, 0, 5000, "-", "ctg1", 200000, 25000, 30000, 4900, 5000, 60)
        h_minus_3 = _make_paf_hit("a3", 5000, 0, 5000, "-", "ctg1", 200000, 10000, 15000, 4900, 5000, 60)
        self.assertEqual(anchor_inner_in_asm(h_minus_5, "5p"), 25000)
        self.assertEqual(anchor_inner_in_asm(h_minus_3, "3p"), 15000)

        # Global best_unique rejects close runner-up, localized accepts mapq=0 near prior
        dup_a = _make_paf_hit("a5", 5000, 0, 5000, "+", "ctg1", 200000, 10000, 15000, 4900, 5000, 0)
        dup_b = _make_paf_hit("a5", 5000, 0, 5000, "+", "ctg1", 200000, 80000, 85000, 4900, 5000, 0)
        hit, why = best_unique([dup_a, dup_b])
        self.assertIsNone(hit)
        self.assertIn("low_mapq", why)

        hit_loc, why_loc = best_unique([dup_a, dup_b], expect_pos=82500, expect_tol=10000)
        self.assertEqual(hit_loc, dup_b)
        self.assertEqual(why_loc, "ok_localized")

    def test_select_pair_segdup_with_and_without_prior(self) -> None:
        # Two identical tandem copies of ERVV-1/2 (mapq=0): copy A at [20k..30k], copy B at [60k..70k]
        h5_a = _make_paf_hit("a5", 5000, 0, 5000, "+", "ctgX", 200000, 15000, 20000, 4950, 5000, 0)
        h3_a = _make_paf_hit("a3", 5000, 0, 5000, "+", "ctgX", 200000, 30000, 35000, 4950, 5000, 0)
        h5_b = _make_paf_hit("a5", 5000, 0, 5000, "+", "ctgX", 200000, 55000, 60000, 4950, 5000, 0)
        h3_b = _make_paf_hit("a3", 5000, 0, 5000, "+", "ctgX", 200000, 70000, 75000, 4950, 5000, 0)

        # Without positional prior -> fail closed (returns None so wider tier tries or Technical_Error)
        self.assertIsNone(select_pair([h5_a, h5_b], [h3_a, h3_b], ref_gap=10000))

        # With positional prior near copy B -> uniquely resolves copy B (lo=60000, hi=70000)
        pair_b = select_pair([h5_a, h5_b], [h3_a, h3_b], ref_gap=10000, expect_pos=65500, expect_tol=20000)
        self.assertIsNotNone(pair_b)
        assert pair_b is not None
        self.assertEqual((pair_b.lo, pair_b.hi, pair_b.span, pair_b.span_delta, pair_b.used_prior), (60000, 70000, 10000, 0, True))

        # Swapped cross-copy pair alone (5p of B, 3p of A) must be rejected (wrong 5'->3' order)
        self.assertIsNone(select_pair([h5_b], [h3_a], ref_gap=10000, expect_pos=45000, expect_tol=40000))

    def test_extract_batch_full_workflow_and_fail_closed_semantics(self) -> None:
        # Synthetic assembly with two contigs
        ctg1_seq = _deterministic_dna(150000, seed=42)
        ctg2_seq = _deterministic_dna(100000, seed=43)
        asm_fa = self.tmp / "HG002_hap1.fa"
        _write_wrapped_fasta(asm_fa, [("ctg1", ctg1_seq), ("ctg2", ctg2_seq)])
        write_fai(asm_fa)

        # Define 6 test loci covering every state:
        # 1. LOC_SOLO_EXPANDED: solo-LTR in ref (1000bp, ref_gap=2000), expanded provirus in asm (+8500bp -> span=10500), '-' asm strand & '-' expected strand
        # 2. LOC_TIER_WIDEN: ambiguous at 5kb tier (mapq=0), unique at 12kb tier (mapq=60)
        # 3. LOC_SEGDUP_PRIOR: segdup (mapq=0, 2 copies), resolved via positional prior TSV
        # 4. LOC_ABSENT_EMPTY: 15kb ref provirus (ref_gap=16000), completely absent in asm (span=1000 = inner_overhead -> Insertion_Absent!)
        # 5. LOC_TECH_SPLIT: 5p on ctg1, 3p on ctg2 -> Technical_Error (FAIL_split_contigs), NEVER Insertion_Absent!
        # 6. LOC_TECH_NO_PAIR: segdup without prior -> Technical_Error (FAIL_no_pair)
        meta = {
            "LOC_SOLO_EXPANDED": [
                AnchorTierMeta("LOC_SOLO_EXPANDED", 5000, 9500, 14500, 16500, 21500, 2000, "chr1", "GRCh38", "-", make_anchor_name("LOC_SOLO_EXPANDED", 5000, "5p"), make_anchor_name("LOC_SOLO_EXPANDED", 5000, "3p"), 15000, 16000, "solo_ltr"),
            ],
            "LOC_TIER_WIDEN": [
                AnchorTierMeta("LOC_TIER_WIDEN", 5000, 24500, 29500, 39500, 44500, 10000, "chr1", "GRCh38", "+", make_anchor_name("LOC_TIER_WIDEN", 5000, "5p"), make_anchor_name("LOC_TIER_WIDEN", 5000, "3p"), 30000, 39000, "provirus"),
                AnchorTierMeta("LOC_TIER_WIDEN", 12000, 17500, 29500, 39500, 51500, 10000, "chr1", "GRCh38", "+", make_anchor_name("LOC_TIER_WIDEN", 12000, "5p"), make_anchor_name("LOC_TIER_WIDEN", 12000, "3p"), 30000, 39000, "provirus"),
            ],
            "LOC_SEGDUP_PRIOR": [
                AnchorTierMeta("LOC_SEGDUP_PRIOR", 5000, 44500, 49500, 59500, 64500, 10000, "chrX", "GRCh38", "+", make_anchor_name("LOC_SEGDUP_PRIOR", 5000, "5p"), make_anchor_name("LOC_SEGDUP_PRIOR", 5000, "3p"), 50000, 59000, "provirus"),
            ],
            "LOC_ABSENT_EMPTY": [
                AnchorTierMeta("LOC_ABSENT_EMPTY", 5000, 64500, 69500, 85500, 90500, 16000, "chr2", "GRCh38", "+", make_anchor_name("LOC_ABSENT_EMPTY", 5000, "5p"), make_anchor_name("LOC_ABSENT_EMPTY", 5000, "3p"), 70000, 85000, "provirus"),
            ],
            "LOC_TECH_SPLIT": [
                AnchorTierMeta("LOC_TECH_SPLIT", 5000, 94500, 99500, 109500, 114500, 10000, "chr3", "GRCh38", "+", make_anchor_name("LOC_TECH_SPLIT", 5000, "5p"), make_anchor_name("LOC_TECH_SPLIT", 5000, "3p"), 100000, 109000, "provirus"),
            ],
            "LOC_TECH_NO_PAIR": [
                AnchorTierMeta("LOC_TECH_NO_PAIR", 5000, 114500, 119500, 129500, 134500, 10000, "chr4", "GRCh38", "+", make_anchor_name("LOC_TECH_NO_PAIR", 5000, "5p"), make_anchor_name("LOC_TECH_NO_PAIR", 5000, "3p"), 120000, 129000, "provirus"),
            ],
        }

        # Build PAF lines
        paf_lines = [
            # LOC_SOLO_EXPANDED on '-' asm strand: 3p at [10000, 15000], 5p at [25500, 30500] -> inner [15000, 25500] (span=10500, delta=+8500)
            f"{make_anchor_name('LOC_SOLO_EXPANDED', 5000, '5p')}\t5000\t0\t5000\t-\tctg1\t150000\t25500\t30500\t4950\t5000\t60",
            f"{make_anchor_name('LOC_SOLO_EXPANDED', 5000, '3p')}\t5000\t0\t5000\t-\tctg1\t150000\t10000\t15000\t4950\t5000\t60",
            # LOC_TIER_WIDEN: 5kb tier ambiguous (mapq=0, two copies), 12kb tier unique (mapq=60)
            f"{make_anchor_name('LOC_TIER_WIDEN', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t40000\t45000\t4950\t5000\t0",
            f"{make_anchor_name('LOC_TIER_WIDEN', 5000, '3p')}\t5000\t0\t5000\t+\tctg1\t150000\t55000\t60000\t4950\t5000\t0",
            f"{make_anchor_name('LOC_TIER_WIDEN', 12000, '5p')}\t12000\t0\t12000\t+\tctg1\t150000\t33000\t45000\t11900\t12000\t60",
            f"{make_anchor_name('LOC_TIER_WIDEN', 12000, '3p')}\t12000\t0\t12000\t+\tctg1\t150000\t55000\t67000\t11900\t12000\t60",
            # LOC_SEGDUP_PRIOR: two mapq=0 copies on ctg2 at [20k..30k] and [60k..70k]; prior picks [60k..70k]
            f"{make_anchor_name('LOC_SEGDUP_PRIOR', 5000, '5p')}\t5000\t0\t5000\t+\tctg2\t100000\t15000\t20000\t4950\t5000\t0",
            f"{make_anchor_name('LOC_SEGDUP_PRIOR', 5000, '3p')}\t5000\t0\t5000\t+\tctg2\t100000\t30000\t35000\t4950\t5000\t0",
            f"{make_anchor_name('LOC_SEGDUP_PRIOR', 5000, '5p')}\t5000\t0\t5000\t+\tctg2\t100000\t55000\t60000\t4950\t5000\t0",
            f"{make_anchor_name('LOC_SEGDUP_PRIOR', 5000, '3p')}\t5000\t0\t5000\t+\tctg2\t100000\t70000\t75000\t4950\t5000\t0",
            # LOC_ABSENT_EMPTY: inner [90000, 91000] = 1000bp == inner_overhead (0bp element, span_delta=-15000)
            f"{make_anchor_name('LOC_ABSENT_EMPTY', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t85000\t90000\t4950\t5000\t60",
            f"{make_anchor_name('LOC_ABSENT_EMPTY', 5000, '3p')}\t5000\t0\t5000\t+\tctg1\t150000\t91000\t96000\t4950\t5000\t60",
            # LOC_TECH_SPLIT: 5p on ctg1, 3p on ctg2
            f"{make_anchor_name('LOC_TECH_SPLIT', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t100000\t105000\t4950\t5000\t60",
            f"{make_anchor_name('LOC_TECH_SPLIT', 5000, '3p')}\t5000\t0\t5000\t+\tctg2\t100000\t10000\t15000\t4950\t5000\t60",
            # LOC_TECH_NO_PAIR: mapq=0 segdup without prior
            f"{make_anchor_name('LOC_TECH_NO_PAIR', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t110000\t115000\t4950\t5000\t0",
            f"{make_anchor_name('LOC_TECH_NO_PAIR', 5000, '3p')}\t5000\t0\t5000\t+\tctg1\t150000\t125000\t130000\t4950\t5000\t0",
        ]
        paf_path = self.tmp / "anchors.paf"
        paf_path.write_text("\n".join(paf_lines) + "\n", encoding="utf-8")

        priors_tsv = self.tmp / "priors.tsv"
        priors_tsv.write_text(
            "locus_id\tid_full\tcontig\texpect_pos\texpect_tol\n"
            "LOC_SEGDUP_PRIOR\tHG002#1\tctg2\t65200\t15000\n",
            encoding="utf-8",
        )
        priors = load_positional_priors(priors_tsv, id_full="HG002#1")

        out_manifest = self.tmp / "manifest.tsv"
        slices_dir = self.tmp / "slices"
        rows = extract_assembly_batch(
            meta,
            paf_path,
            sample_id="HG002",
            haplotype="1",
            out_manifest=out_manifest,
            asm_fasta=asm_fa,
            slices_dir=slices_dir,
            priors=priors,
            pad=500,
            orient_mode="element",
            use_pysam=False,
        )
        self.assertEqual(len(rows), 6)

        # Verify manifest TSV columns exactly match schema.EXTRACTION_MANIFEST_COLUMNS
        with out_manifest.open("r", encoding="utf-8") as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
        self.assertEqual(tuple(header), EXTRACTION_MANIFEST_COLUMNS)

        by_id = {r["locus_id"]: r for r in read_tsv(out_manifest)}

        # 1. Solo-LTR expanded to provirus: asm_strand='-', expected_strand='-' => XOR=False (no revcomp in element mode!)
        r1 = by_id["LOC_SOLO_EXPANDED"]
        self.assertEqual(r1["extraction_status"], "OK")
        self.assertEqual((int(r1["extracted_span"]), int(r1["span_delta"])), (10500, 8500))
        self.assertEqual((int(r1["qstart"]), int(r1["qend"])), (14500, 26000))
        with FastaReader(r1["fasta_path"], use_pysam=False) as sfa:
            extracted_seq = sfa.fetch(sfa.references[0], 0, 11500)
            self.assertEqual(extracted_seq, ctg1_seq[14500:26000])

        # 2. Tier widening resolved at 12000 bp flank tier
        r2 = by_id["LOC_TIER_WIDEN"]
        self.assertEqual(r2["extraction_status"], "OK")
        self.assertEqual(int(r2["anchor_flank_bp"]), 12000)
        self.assertEqual(int(r2["extracted_span"]), 10000)

        # 3. Segdup disambiguated via positional prior
        r3 = by_id["LOC_SEGDUP_PRIOR"]
        self.assertEqual(r3["extraction_status"], "OK")
        self.assertEqual(r3["used_bam_prior"], "true")
        self.assertEqual(r3["status_detail"], "ok_batch_pair_prior")
        self.assertEqual((int(r3["inner_lo"]), int(r3["inner_hi"])), (60000, 70000))

        # 4. Empty pre-integration site -> Insertion_Absent (NOT Technical_Error!)
        r4 = by_id["LOC_ABSENT_EMPTY"]
        self.assertEqual(r4["extraction_status"], BIOLOGICAL_ABSENCE)
        self.assertEqual(r4["status_detail"], "empty_preintegration_site")
        self.assertEqual((int(r4["extracted_span"]), int(r4["span_delta"])), (1000, -15000))

        # 5 & 6. Technical failures -> Technical_Error (NEVER Insertion_Absent!)
        r5 = by_id["LOC_TECH_SPLIT"]
        self.assertEqual(r5["extraction_status"], TECHNICAL_ERROR)
        self.assertEqual(r5["status_detail"], "FAIL_split_contigs")
        self.assertEqual(r5["fasta_path"], "")

        r6 = by_id["LOC_TECH_NO_PAIR"]
        self.assertEqual(r6["extraction_status"], TECHNICAL_ERROR)
        self.assertEqual(r6["status_detail"], "FAIL_no_pair")

        # Also test orient_mode='ref' revcomps '-' asm_strand regardless of expected_strand
        out_manifest_ref = self.tmp / "manifest_ref.tsv"
        slices_ref = self.tmp / "slices_ref"
        extract_assembly_batch(
            {"LOC_SOLO_EXPANDED": meta["LOC_SOLO_EXPANDED"]},
            paf_path,
            sample_id="HG002",
            haplotype="1",
            out_manifest=out_manifest_ref,
            asm_fasta=asm_fa,
            slices_dir=slices_ref,
            pad=500,
            orient_mode="ref",
            use_pysam=False,
        )
        r1_ref = read_tsv(out_manifest_ref)[0]
        with FastaReader(r1_ref["fasta_path"], use_pysam=False) as sfa:
            self.assertEqual(sfa.fetch(sfa.references[0], 0, 11500), revcomp(ctg1_seq[14500:26000]))

    def test_derive_priors_from_global_paf(self) -> None:
        global_paf = self.tmp / "global.paf"
        # ctg_q maps [0, 100000) to chrX [10000, 110000) on '-' strand
        global_paf.write_text(
            "ctg_q\t100000\t0\t100000\t-\tchrX\t200000\t10000\t110000\t98000\t100000\t60\ttp:A:P\tcg:Z:100000M\n",
            encoding="utf-8",
        )
        meta = {
            "PNMA6_LOC": [
                AnchorTierMeta("PNMA6_LOC", 5000, 29500, 34500, 45500, 50500, 11000, "chrX", "GRCh38", "+", "a5", "a3", 35000, 45000, "host_gene")
            ]
        }
        priors = derive_priors_from_global_paf(global_paf, meta)
        self.assertIn("PNMA6_LOC", priors)
        # ref mid = 40000 -> 30000bp from tstart=10000 -> on '-' strand q = 100000 - 30000 = 70000
        self.assertEqual(priors["PNMA6_LOC"].contig, "ctg_q")
        self.assertEqual(priors["PNMA6_LOC"].expect_pos, 70000)

    def test_assembly_extract_cli_and_all_failure_modes(self) -> None:
        asm_fa = self.tmp / "asm.fa"
        _write_wrapped_fasta(asm_fa, [("ctg1", _deterministic_dna(150000, seed=77))])

        meta_rows = [
            # Empty ref site carrying a +9400bp non-ref provirus -> OK
            {"locus_id": "NONREF_PRESENT", "flank_tier": 5000, "a5_start": 4500, "a5_end": 9500, "a3_start": 10500, "a3_end": 15500, "ref_gap": 1000, "chrom": "chr1", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("NONREF_PRESENT", 5000, "5p"), "a3_name": make_anchor_name("NONREF_PRESENT", 5000, "3p"), "locus_start": 10000, "locus_end": 10000, "ref_state": "empty_site", "anchor_status": "OK"},
            # Empty ref site also absent in haplotype -> Insertion_Absent
            {"locus_id": "NONREF_ABSENT", "flank_tier": 5000, "a5_start": 24500, "a5_end": 29500, "a3_start": 30500, "a3_end": 35500, "ref_gap": 1000, "chrom": "chr1", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("NONREF_ABSENT", 5000, "5p"), "a3_name": make_anchor_name("NONREF_ABSENT", 5000, "3p"), "locus_start": 30000, "locus_end": 30000, "ref_state": "empty_site", "anchor_status": "OK"},
            # Missing both anchors -> FAIL_both_anchors
            {"locus_id": "ERR_BOTH", "flank_tier": 5000, "a5_start": 44500, "a5_end": 49500, "a3_start": 50500, "a3_end": 55500, "ref_gap": 1000, "chrom": "chr1", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("ERR_BOTH", 5000, "5p"), "a3_name": make_anchor_name("ERR_BOTH", 5000, "3p"), "locus_start": 50000, "locus_end": 50000, "ref_state": "provirus", "anchor_status": "OK"},
            # Missing 3p anchor -> FAIL_one_anchor
            {"locus_id": "ERR_ONE", "flank_tier": 5000, "a5_start": 64500, "a5_end": 69500, "a3_start": 70500, "a3_end": 75500, "ref_gap": 1000, "chrom": "chr1", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("ERR_ONE", 5000, "5p"), "a3_name": make_anchor_name("ERR_ONE", 5000, "3p"), "locus_start": 70000, "locus_end": 70000, "ref_state": "provirus", "anchor_status": "OK"},
            # Opposite strands -> FAIL_strand_mismatch
            {"locus_id": "ERR_STRAND", "flank_tier": 5000, "a5_start": 84500, "a5_end": 89500, "a3_start": 90500, "a3_end": 95500, "ref_gap": 1000, "chrom": "chr1", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("ERR_STRAND", 5000, "5p"), "a3_name": make_anchor_name("ERR_STRAND", 5000, "3p"), "locus_start": 90000, "locus_end": 90000, "ref_state": "provirus", "anchor_status": "OK"},
            # Huge span > max_span -> FAIL_span_too_big
            {"locus_id": "ERR_SPAN", "flank_tier": 5000, "a5_start": 104500, "a5_end": 109500, "a3_start": 110500, "a3_end": 115500, "ref_gap": 1000, "chrom": "chr1", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("ERR_SPAN", 5000, "5p"), "a3_name": make_anchor_name("ERR_SPAN", 5000, "3p"), "locus_start": 110000, "locus_end": 110000, "ref_state": "provirus", "anchor_status": "OK"},
            # Chrom not in ref -> FAIL_chrom_not_in_ref
            {"locus_id": "ERR_CHROM", "flank_tier": 5000, "a5_start": 0, "a5_end": 0, "a3_start": 0, "a3_end": 0, "ref_gap": 0, "chrom": "chrBad", "ref_build": "GRCh38", "expected_strand": "+", "a5_name": make_anchor_name("ERR_CHROM", 5000, "5p"), "a3_name": make_anchor_name("ERR_CHROM", 5000, "3p"), "locus_start": 100, "locus_end": 200, "ref_state": "provirus", "anchor_status": "FAIL_chrom_not_in_ref"},
        ]
        meta_path = self.tmp / "anchor_meta.tsv"
        atomic_write_tsv(meta_path, meta_rows, ANCHOR_METADATA_COLUMNS)

        paf_path = self.tmp / "cli_anchors.paf"
        paf_path.write_text(
            "\n".join([
                f"{make_anchor_name('NONREF_PRESENT', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t5000\t10000\t4950\t5000\t60",
                f"{make_anchor_name('NONREF_PRESENT', 5000, '3p')}\t5000\t0\t5000\t+\tctg1\t150000\t20400\t25400\t4950\t5000\t60",
                f"{make_anchor_name('NONREF_ABSENT', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t30000\t35000\t4950\t5000\t60",
                f"{make_anchor_name('NONREF_ABSENT', 5000, '3p')}\t5000\t0\t5000\t+\tctg1\t150000\t36000\t41000\t4950\t5000\t60",
                f"{make_anchor_name('ERR_ONE', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t50000\t55000\t4950\t5000\t60",
                f"{make_anchor_name('ERR_STRAND', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t60000\t65000\t4950\t5000\t60",
                f"{make_anchor_name('ERR_STRAND', 5000, '3p')}\t5000\t0\t5000\t-\tctg1\t150000\t70000\t75000\t4950\t5000\t60",
                f"{make_anchor_name('ERR_SPAN', 5000, '5p')}\t5000\t0\t5000\t+\tctg1\t150000\t1000\t6000\t4950\t5000\t60",
                f"{make_anchor_name('ERR_SPAN', 5000, '3p')}\t5000\t0\t5000\t+\tctg1\t150000\t120000\t125000\t4950\t5000\t60",
            ]) + "\n",
            encoding="utf-8",
        )
        out_manifest = self.tmp / "cli_manifest.tsv"
        slices_dir = self.tmp / "cli_slices"
        rc = assembly_extract.main([
            "--anchor-meta", str(meta_path),
            "--paf", str(paf_path),
            "--asm", str(asm_fa),
            "--sample-id", "HG005",
            "--haplotype", "2",
            "--out-manifest", str(out_manifest),
            "--slices-dir", str(slices_dir),
            "--max-span", "80000",
        ])
        self.assertEqual(rc, 0)
        by_id = {r["locus_id"]: r for r in read_tsv(out_manifest)}
        self.assertEqual(by_id["NONREF_PRESENT"]["extraction_status"], "OK")
        self.assertEqual(int(by_id["NONREF_PRESENT"]["span_delta"]), 9400)
        self.assertEqual(by_id["NONREF_ABSENT"]["extraction_status"], BIOLOGICAL_ABSENCE)
        self.assertEqual((by_id["ERR_BOTH"]["extraction_status"], by_id["ERR_BOTH"]["status_detail"]), (TECHNICAL_ERROR, "FAIL_both_anchors"))
        self.assertEqual((by_id["ERR_ONE"]["extraction_status"], by_id["ERR_ONE"]["status_detail"]), (TECHNICAL_ERROR, "FAIL_one_anchor"))
        self.assertEqual((by_id["ERR_STRAND"]["extraction_status"], by_id["ERR_STRAND"]["status_detail"]), (TECHNICAL_ERROR, "FAIL_strand_mismatch"))
        self.assertEqual((by_id["ERR_SPAN"]["extraction_status"], by_id["ERR_SPAN"]["status_detail"]), (TECHNICAL_ERROR, "FAIL_span_too_big"))
        self.assertEqual((by_id["ERR_CHROM"]["extraction_status"], by_id["ERR_CHROM"]["status_detail"]), (TECHNICAL_ERROR, "FAIL_chrom_not_in_ref"))


class TestDiscovery(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_nested_alu_and_l1_stitching_and_separate_neighbors(self) -> None:
        # Element 1: HML-2 provirus interrupted by a nested AluY (300bp) and nested L1HS (6000bp) -> ONE stitched element!
        # Element 2: Separate HML-2 provirus 4500bp away in unique non-repeat DNA -> NOT stitched with Element 1!
        # Element 3: HERV-H followed closely by HERV-W (different families under ERV1) -> NOT cross-stitched!
        idx = RepeatIndex.from_records([
            RepeatRecord("ctg1", 10000, 10968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg1", 10968, 14000, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg1", 14010, 14310, "-", "AluY", "SINE", "Alu"),
            RepeatRecord("ctg1", 14320, 17000, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg1", 17050, 23050, "+", "L1HS", "LINE", "L1"),
            RepeatRecord("ctg1", 23100, 25000, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg1", 25000, 25968, "+", "LTR5_Hs", "LTR", "ERVK"),
            # Separate HML-2 element 4500bp downstream (clean gap, no nested TE)
            RepeatRecord("ctg1", 30468, 31436, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg1", 31436, 38900, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg1", 38900, 39868, "+", "LTR5_Hs", "LTR", "ERVK"),
            # Distinct ERV1 subfamilies close together: HERV-H vs HERV-W
            RepeatRecord("ctg1", 50000, 54000, "+", "HERVH-int", "LTR", "ERV1"),
            RepeatRecord("ctg1", 54200, 58000, "+", "HERV17-int", "LTR", "ERV1"),
        ])

        stitched = stitch_assembly_elements(idx, max_nested_gap=10000)["ctg1"]
        self.assertEqual(len(stitched), 4)

        e1 = stitched[0]
        self.assertEqual((e1.start, e1.end), (10000, 25968))
        self.assertTrue(e1.has_internal and e1.has_5p_ltr and e1.has_3p_ltr)
        self.assertEqual(e1.family, "HERV-K")
        self.assertIn("SINE/Alu:AluY(300bp)", e1.nested_tes)
        self.assertIn("LINE/L1:L1HS(6000bp)", e1.nested_tes)
        self.assertEqual(e1.nested_te_bp, 6300)

        e2 = stitched[1]
        self.assertEqual((e2.start, e2.end), (30468, 39868))
        self.assertEqual(e2.nested_tes, ())

        # HERV-H and HERV-W kept separate; HERV-W without flanking LTR17s flagged as processed pseudogene!
        e3, e4 = stitched[2], stitched[3]
        self.assertEqual(e3.family, "HERV-H")
        self.assertFalse(e3.is_processed_pseudogene)
        self.assertEqual(e4.family, "HERV-W")
        self.assertTrue(e4.is_processed_pseudogene)
        self.assertIn("HERVW_internal_without_flanking_LTRs", e4.processed_pseudogene_reason)

    def test_hervw_processed_pseudogene_vs_canonical_provirus(self) -> None:
        idx = RepeatIndex.from_records([
            # Processed pseudogene: HERV17-int + (A)n tail, NO LTR17
            RepeatRecord("ctg1", 1000, 6200, "+", "HERV17-int", "LTR", "ERV1"),
            RepeatRecord("ctg1", 6205, 6250, "+", "(A)n", "Simple_repeat", "Simple_repeat"),
            # Canonical HERV-W provirus: LTR17 + HERV17-int + LTR17
            RepeatRecord("ctg1", 20000, 20780, "+", "LTR17", "LTR", "ERV1"),
            RepeatRecord("ctg1", 20780, 26000, "+", "HERV17-int", "LTR", "ERV1"),
            RepeatRecord("ctg1", 26000, 26780, "+", "LTR17", "LTR", "ERV1"),
        ])
        elems = stitch_assembly_elements(idx)["ctg1"]
        self.assertEqual(len(elems), 2)
        self.assertTrue(elems[0].is_processed_pseudogene)
        self.assertIn("polyA_tail_detected", elems[0].processed_pseudogene_reason)
        self.assertFalse(elems[1].is_processed_pseudogene)
        self.assertTrue(elems[1].has_5p_ltr and elems[1].has_3p_ltr)

    def test_four_classification_bins_multi_haplotype_and_promotion_roundtrip(self) -> None:
        # Reference RepeatMasker track on chr1:
        #  1. [10000, 19500): HERV-K provirus ALREADY in seed catalog
        #  2. [30000, 30968): Solo LTR5_Hs (968 bp < 1500 bp), NOT in catalog -> HIDING FULL PROVIRUS in 2 haplotypes!
        #  3. [50000, 50000): Empty reference genome (NO ERV/LTR) -> NONREF Metaviridae/Gypsy insertion in hap1!
        #  4. [70000, 76000): Unlisted HERV-H provirus in ref, NOT in seed catalog -> REF_PROVIRUS_UNLISTED!
        #  5. [85000, 90000): Unlisted HERV-W processed pseudogene in ref (HERV17-int without LTR17) -> REF_PROVIRUS_UNLISTED + processed_pseudogene!
        ref_idx = RepeatIndex.from_records([
            RepeatRecord("chr1", 10000, 10968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("chr1", 10968, 18532, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("chr1", 18532, 19500, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("chr1", 30000, 30968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("chr1", 70000, 70450, "+", "LTR7", "LTR", "ERV1"),
            RepeatRecord("chr1", 70450, 75550, "+", "HERVH-int", "LTR", "ERV1"),
            RepeatRecord("chr1", 75550, 76000, "+", "LTR7", "LTR", "ERV1"),
            RepeatRecord("chr1", 85000, 90000, "+", "HERV17-int", "LTR", "ERV1"),
        ])

        seed_catalog = [
            LocusRecord(
                locus_id="SEED_HML2_1",
                chrom="chr1",
                start=10000,
                end=19500,
                strand="+",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV,
                retroviral_class="Class_II",
                family="HERV-K",
                subfamily="HML-2",
                ltr_rmsk_names="LTR5_Hs",
                int_rmsk_names="HERVK-int",
                ref_state="provirus",
                locus_origin="curated_functional",
            )
        ]

        # Haplotype 1 (HG002#1) on '+' strand:
        # Ref chr1 [0..100000) maps onto ctg_h1 with two insertions:
        #   - +8500bp provirus expansion inside ref solo-LTR at ref 30500 (asm [30500..39000))
        #   - +4200bp non-ref Gypsy retrotransposon insertion at ref 50000 (asm [58500..62700))
        #   - +2000bp non-ERV L1HS insertion at ref 60000 (asm [72700..74700)) -> must be IGNORED by ERV/LTR scanner!
        # CIGAR lengths:
        #   t: 30500M -> 8500I -> 19500M (t=50000) -> 4200I -> 10000M (t=60000) -> 2000I -> 40000M (t=100000)
        #   q total = 30500 + 8500 + 19500 + 4200 + 10000 + 2000 + 40000 = 114700
        h1_paf = self.tmp / "h1.paf"
        h1_paf.write_text(
            "ctg_h1\t114700\t0\t114700\t+\tchr1\t120000\t0\t100000\t98000\t114700\t60\ttp:A:P\t"
            "cg:Z:30500M8500I19500M4200I10000M2000I40000M\n",
            encoding="utf-8",
        )
        # Assembly RepeatMasker coords on ctg_h1:
        #  - Seed HML-2 at [10000, 19500)
        #  - Expanded HML-2 provirus at [30000, 39468): LTR5_Hs [30000, 30968) + HERVK-int [30968, 38500) + LTR5_Hs [38500, 39468)
        #  - Non-ref Gypsy insertion at [58500, 62700): Gypsy1_LTR [58500, 58900) + Gypsy1-I [58900, 62300) + Gypsy1_LTR [62300, 62700)
        #  - Non-ERV L1HS insertion at [72700, 74700)
        #  - Unlisted ref HERV-H at ref [70000..76000) -> asm shift +8500+4200+2000=+14700 -> [84700, 90700)
        #  - Unlisted ref HERV-W processed pseudogene at ref [85000..90000) -> asm [99700, 104700)
        h1_rmsk = RepeatIndex.from_records([
            RepeatRecord("ctg_h1", 10000, 10968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg_h1", 10968, 18532, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg_h1", 18532, 19500, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg_h1", 30000, 30968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg_h1", 30968, 38500, "+", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg_h1", 38500, 39468, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg_h1", 58500, 58900, "+", "Gypsy1_LTR", "LTR", "Gypsy"),
            RepeatRecord("ctg_h1", 58900, 62300, "+", "Gypsy1-I", "LTR", "Gypsy"),
            RepeatRecord("ctg_h1", 62300, 62700, "+", "Gypsy1_LTR", "LTR", "Gypsy"),
            RepeatRecord("ctg_h1", 72700, 74700, "+", "L1HS", "LINE", "L1"),
            RepeatRecord("ctg_h1", 84700, 85150, "+", "LTR7", "LTR", "ERV1"),
            RepeatRecord("ctg_h1", 85150, 90250, "+", "HERVH-int", "LTR", "ERV1"),
            RepeatRecord("ctg_h1", 90250, 90700, "+", "LTR7", "LTR", "ERV1"),
            RepeatRecord("ctg_h1", 99700, 104700, "+", "HERV17-int", "LTR", "ERV1"),
        ])

        # Haplotype 2 (HG005#2) on '-' strand also carries the SAME solo-LTR-hiding-provirus at ref 30000..30968!
        # Let ref [20000..40000) (20000bp) align '-' to ctg_h2 [0..28500) with 8500I at ref 30500:
        #   t: 10500M (t:20000->30500, q:28500->18000) -> 8500I (q:18000->9500) -> 9500M (t:30500->40000, q:9500->0)
        #   ref solo-LTR [30000..30968) + 8500bp expansion sits on ctg_h2 at [9032..18500) on '-' strand!
        h2_paf = self.tmp / "h2.paf"
        h2_paf.write_text(
            "ctg_h2\t28500\t0\t28500\t-\tchr1\t120000\t20000\t40000\t19800\t28500\t60\ttp:A:P\t"
            "cg:Z:10500M8500I9500M\n",
            encoding="utf-8",
        )
        h2_rmsk = RepeatIndex.from_records([
            RepeatRecord("ctg_h2", 9032, 10000, "-", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctg_h2", 10000, 17532, "-", "HERVK-int", "LTR", "ERVK"),
            RepeatRecord("ctg_h2", 17532, 18500, "-", "LTR5_Hs", "LTR", "ERVK"),
        ])

        # Also test SV VCF scanner: non-reference HERV-K insertion on chr2 in 2 haplotypes + non-ERV L1HS (ignored)
        vcf_path = self.tmp / "sv.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\tHG005\n"
            "chr2\t40001\tsv_hervk\tA\t<INS:ME:HERVK>\t60\tPASS\tSVTYPE=INS;SVLEN=9400;REPEAT_NAME=LTR5_Hs,HERVK-int;STRAND=+\tGT\t1|0\t0|1\n"
            "chr2\t60001\tsv_l1\tA\t<INS:ME:L1HS>\t60\tPASS\tSVTYPE=INS;SVLEN=6000;REPEAT_NAME=L1HS\tGT\t1|1\t1|0\n",
            encoding="utf-8",
        )

        cands = []
        cands.extend(run_haplotype_discovery("HG002#1", asm_rmsk=h1_rmsk, paf_path=h1_paf, mode="both"))
        cands.extend(run_haplotype_discovery("HG005#2", asm_rmsk=h2_rmsk, paf_path=h2_paf, mode="both"))
        cands.extend(scan_vcf_insertions(vcf_path, min_ins_bp=1000))

        clusters = cluster_and_classify_discoveries(
            cands, ref_idx, catalog=seed_catalog, ref_build="GRCh38"
        )
        by_class = {}
        for c in clusters:
            by_class.setdefault(c.classification, []).append(c)

        # 1. ALREADY_IN_CATALOG
        self.assertEqual(len(by_class.get(DISCOVERY_ALREADY_IN_CATALOG, [])), 1)
        self.assertEqual(by_class[DISCOVERY_ALREADY_IN_CATALOG][0].matched_catalog_id, "SEED_HML2_1")

        # 2. SOLO_LTR_HIDING_PROVIRUS supported by BOTH HG002#1 and HG005#2, detected by BOTH rmsk & paf_cigar_ins!
        self.assertEqual(len(by_class.get(DISCOVERY_SOLO_LTR_HIDING_PROVIRUS, [])), 1)
        solo_exp = by_class[DISCOVERY_SOLO_LTR_HIDING_PROVIRUS][0]
        self.assertEqual((solo_exp.chrom, solo_exp.start, solo_exp.end), ("chr1", 30000, 30968))
        self.assertEqual(solo_exp.discovery_support_haps, 2)
        self.assertEqual(solo_exp.supporting_haplotypes, "HG002#1;HG005#2")
        self.assertEqual(solo_exp.ref_state, "solo_ltr")
        self.assertEqual(solo_exp.locus_origin, ORIGIN_SOLO_LTR_EXPANDED)
        self.assertEqual(solo_exp.strand, "+")  # '-' on '-' contig flips back to '+' on ref!
        self.assertIn("rmsk_crosscheck", solo_exp.discovery_modes)
        self.assertIn("paf_cigar_ins", solo_exp.discovery_modes)

        # 3. NONREF_INSERTION_DISCOVERY: Gypsy on chr1 (from PAF+rmsk) AND HERV-K on chr2 (from VCF); L1HS ignored!
        nonrefs = by_class.get(DISCOVERY_NONREF_INSERTION, [])
        self.assertEqual(len(nonrefs), 2)
        gypsy = [n for n in nonrefs if n.chrom == "chr1"][0]
        self.assertEqual(gypsy.element_class, ELEMENT_CLASS_METAVIRIDAE)
        self.assertEqual((gypsy.start, gypsy.end), (50000, 50000))
        self.assertEqual(gypsy.ref_state, "empty_site")
        self.assertEqual(gypsy.locus_origin, ORIGIN_NONREF_INSERTION)

        vcf_hervk = [n for n in nonrefs if n.chrom == "chr2"][0]
        self.assertEqual((vcf_hervk.start, vcf_hervk.end), (40000, 40000))
        self.assertEqual(vcf_hervk.discovery_support_haps, 2)
        self.assertEqual(vcf_hervk.supporting_haplotypes, "HG002#1;HG005#2")

        # 4. REF_PROVIRUS_UNLISTED: HERV-H provirus + HERV-W processed pseudogene
        unlisted = by_class.get(DISCOVERY_REF_PROVIRUS_UNLISTED, [])
        self.assertEqual(len(unlisted), 2)
        hervh = [u for u in unlisted if u.family == "HERV-H"][0]
        self.assertEqual((hervh.start, hervh.end, hervh.ref_state), (70000, 76000, "provirus"))
        self.assertEqual(hervh.locus_origin, ORIGIN_RMSK_PROVIRUS_UNLISTED)

        hervw_pseudo = [u for u in unlisted if u.family == "HERV-W"][0]
        self.assertEqual(hervw_pseudo.processed_pseudogene, "true")
        self.assertEqual(hervw_pseudo.ref_state, "processed_pseudogene")

        # Write outputs atomically and verify promotion-ready LocusRecord TSV loads cleanly via schema.load_locus_catalog
        out_audit = self.tmp / "discovery_audit.tsv"
        out_promoted = self.tmp / "promoted_loci.tsv"
        n_audit, n_promoted = write_discovery_outputs(clusters, out_audit, out_promoted)
        self.assertEqual(n_audit, 6)
        self.assertEqual(n_promoted, 5)  # excludes ALREADY_IN_CATALOG

        with out_audit.open("r", encoding="utf-8") as fh:
            self.assertEqual(tuple(fh.readline().rstrip("\r\n").split("\t")), DISCOVERY_AUDIT_COLUMNS)
        with out_promoted.open("r", encoding="utf-8") as fh:
            self.assertEqual(tuple(fh.readline().rstrip("\r\n").split("\t")), LOCUS_CATALOG_COLUMNS)

        promoted_records = load_locus_catalog(out_promoted)
        self.assertEqual(len(promoted_records), 5)

        # Round-trip test: build_batch_anchors directly consumes promoted_loci.tsv!
        ref_fa = self.tmp / "ref.fa"
        _write_wrapped_fasta(
            ref_fa,
            [("chr1", _deterministic_dna(120000, seed=99)), ("chr2", _deterministic_dna(80000, seed=100))],
        )
        n_fa, n_meta = build_batch_anchors(
            promoted_records,
            ref_fa,
            ref_idx,
            self.tmp / "promoted_anchors.fa",
            self.tmp / "promoted_anchors_meta.tsv",
            flank_tiers=(5000,),
            use_pysam=False,
        )
        self.assertEqual(n_meta, 5)
        self.assertEqual(n_fa, 10)

    def test_split_alignment_nonref_discovery_and_cli(self) -> None:
        # Simulate minimap2 splitting the contig alignment into two records around a 9.4kb non-ref HML-2 insertion!
        ref_bed = self.tmp / "ref_rmsk.bed"
        ref_bed.write_text("chr1\t1000\t2000\tLTR7|LTR/ERV1\t500\t+\n", encoding="utf-8")

        asm_bed = self.tmp / "asm_rmsk.bed"
        asm_bed.write_text(
            "ctg_split\t20000\t20968\tLTR5_Hs|LTR/ERVK\t8000\t+\n"
            "ctg_split\t20968\t28500\tHERVK-int|LTR/ERVK\t40000\t+\n"
            "ctg_split\t28500\t29468\tLTR5_Hs|LTR/ERVK\t8000\t+\n",
            encoding="utf-8",
        )
        # Left alignment ends at q=20000, t=50000; right alignment starts at q=29468, t=50005 (5bp TSD)
        split_paf = self.tmp / "split.paf"
        split_paf.write_text(
            "ctg_split\t60000\t0\t20000\t+\tchr1\t100000\t30000\t50000\t19800\t20000\t60\ttp:A:P\n"
            "ctg_split\t60000\t29468\t50000\t+\tchr1\t100000\t50005\t70537\t20300\t20532\t60\ttp:A:P\n",
            encoding="utf-8",
        )

        haps_tsv = self.tmp / "haps.tsv"
        haps_tsv.write_text(
            f"haplotype_id\tasm_rmsk\tpaf\nHG002#1\t{asm_bed}\t{split_paf}\n",
            encoding="utf-8",
        )
        out_audit = self.tmp / "cli_audit.tsv"
        out_promoted = self.tmp / "cli_promoted.tsv"
        rc = discovery.main([
            "--ref-rmsk", str(ref_bed),
            "--haplotypes-tsv", str(haps_tsv),
            "--mode", "rmsk",
            "--out-audit", str(out_audit),
            "--out-promoted", str(out_promoted),
        ])
        self.assertEqual(rc, 0)
        audit_rows = read_tsv(out_audit)
        self.assertEqual(len(audit_rows), 1)
        self.assertEqual(audit_rows[0]["classification"], DISCOVERY_NONREF_INSERTION)
        self.assertEqual((int(audit_rows[0]["start"]), int(audit_rows[0]["end"])), (50000, 50005))

    def test_liftover_static_vs_nonref_solo_ltr_explicit_vcf_and_filters(self) -> None:
        # Reference has a static 968bp solo LTR at chr1 [10000..10968) and nothing at chr1 40000
        ref_idx = RepeatIndex.from_records([
            RepeatRecord("chr1", 10000, 10968, "+", "LTR5_Hs", "LTR", "ERVK"),
        ])
        # Assembly has:
        #   - static solo LTR at [10000..10968) lifting to chr1 [10000..10968) -> should be SKIPPED (unexpanded static solo LTR)
        #   - non-ref solo LTR at [40000..40968) lifting to chr1 [40000..40000) -> DISCOVERED as NONREF_INSERTION_DISCOVERY!
        #   - HERV-W processed pseudogene at [60000..65000) lifting to chr1 [60000..65000) -> flagged processed_pseudogene
        asm_idx = RepeatIndex.from_records([
            RepeatRecord("ctgA", 10000, 10968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctgA", 40000, 40968, "+", "LTR5_Hs", "LTR", "ERVK"),
            RepeatRecord("ctgA", 60000, 65000, "+", "HERV17-int", "LTR", "ERV1"),
            RepeatRecord("ctgA", 80000, 82500, "+", "HERVK-int", "LTR", "ERVK"),
        ])
        liftover_tsv = self.tmp / "liftover.tsv"
        liftover_tsv.write_text(
            "contig\tasm_start\tasm_end\tref_chrom\tref_start\tref_end\tstrand\n"
            "ctgA\t10000\t10968\tchr1\t10000\t10968\t+\n"
            "ctgA\t40000\t40968\tchr1\t40000\t40000\t+\n"
            "ctgA\t60000\t65000\tchr1\t60000\t65000\t+\n",
            encoding="utf-8",
        )

        # Explicit sequence ALT VCF using ASM_CONTIG/ASM_START/ASM_END intersected against asm_idx
        vcf_gz = self.tmp / "explicit.vcf.gz"
        with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            fh.write(
                f"chr1\t80001\tins1\tA\tA{'C' * 2500}\t60\tPASS\t"
                "ASM_CONTIG=ctgA;ASM_START=80000;ASM_END=82500\n"
            )

        cands = run_haplotype_discovery(
            "HG002#1",
            asm_rmsk=asm_idx,
            liftover_path=liftover_tsv,
            vcf_path=vcf_gz,
            mode="both",
            min_ins_bp=1000,
        )
        clusters = cluster_and_classify_discoveries(cands, ref_idx, ref_build="GRCh38")
        # Static solo LTR at 10000 must NOT be emitted; 3 discoveries emitted (40000 nonref solo LTR, 60000 HERV-W pseudo, 80000 VCF HERVK)
        self.assertEqual(len(clusters), 3)
        self.assertTrue(all(c.start != 10000 for c in clusters))
        nonref_solo = [c for c in clusters if c.start == 40000][0]
        self.assertEqual(nonref_solo.classification, DISCOVERY_NONREF_INSERTION)
        vcf_hit = [c for c in clusters if c.start == 80000][0]
        self.assertEqual(vcf_hit.classification, DISCOVERY_NONREF_INSERTION)
        self.assertEqual(vcf_hit.family, "HERV-K")

        # Verify exclude_processed_pseudogenes=True drops the HERV-W processed pseudogene from promoted catalog
        audit_f = self.tmp / "filtered_audit.tsv"
        promo_f = self.tmp / "filtered_promo.tsv"
        n_audit, n_promo = write_discovery_outputs(
            clusters, audit_f, promo_f, exclude_processed_pseudogenes=True
        )
        self.assertEqual((n_audit, n_promo), (3, 2))

    def test_pax_custom_dfam_unspecified_out(self) -> None:
        """Verify Pax rm_discovery custom-Dfam .out rows (Unspecified class, bare HERVK names)."""
        from pan_herv.extraction.repeat_mask import infer_family_subfamily
        pax_out = self.tmp / "pax_dfam.out"
        pax_out.write_text(
            "  bit   perc perc perc  query                 position in query                 matching         repeat           position in repeat\n"
            "score   div. del. ins.  sequence              begin     end            (left)   repeat           class/family  begin  end    (left)      ID\n"
            "\n"
            " 1446    5.0  0.1  0.3  HG00097#1#CM094060.1    3402937   3404117 (248157814) C HERVK13          Unspecified      (0)   8116    6939   1715\n"
            " 5000    1.2  0.0  0.0  HG00097#1#CM094060.1    4000001   4006500 (240000000) + HERVK            Unspecified      1     6500    (0)    1716\n"
            " 1200    2.0  0.0  0.0  HG00097#1#CM094060.1    4006501   4007468 (240000000) + LTR5_Hs          Unspecified      1      968    (0)    1717\n"
            " 1100    4.5  0.0  0.0  HG00097#1#CM094060.1    5000001   5001000 (240000000) + MER11A           Unspecified      1     1000    (0)    1718\n"
            " 1100    4.5  0.0  0.0  HG00097#1#CM094060.1    5001001   5007000 (240000000) + HERVK11          Unspecified      1     6000    (0)    1719\n",
            encoding="utf-8",
        )
        recs = list(load_repeats(pax_out))
        self.assertEqual(len(recs), 5)
        by_name = {r.rep_name: r for r in recs}
        self.assertEqual(classify_element_class(by_name["HERVK"]), ELEMENT_CLASS_HERV)
        self.assertTrue(is_erv_internal(by_name["HERVK"]))
        self.assertTrue(is_erv_internal(by_name["HERVK13"]))
        self.assertTrue(is_erv_internal(by_name["HERVK11"]))
        self.assertTrue(is_ltr_component(by_name["LTR5_Hs"]))
        self.assertTrue(is_ltr_component(by_name["MER11A"]))
        self.assertEqual(infer_family_subfamily("HERVK")[1], "HML-2")
        self.assertEqual(infer_family_subfamily("HERVK13")[1], "HML-4")
        self.assertEqual(infer_family_subfamily("MER11A")[1], "HML-8")


if __name__ == "__main__":
    unittest.main()
