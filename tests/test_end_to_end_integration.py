"""End-to-end cross-module integration test for pan_herv.

Exercises the full handoff chain across all three packages:
  1. Seed catalog + assembly RepeatMasker discovery (GRCh38 solo-LTR hiding a
     full-length provirus with an intact viral ORF)
  2. build_catalog incremental merge (preserving seeds + promoting solo-LTR expansion)
  3. RepeatMasker-masked flank_anchors -> assembly_extract (orient_mode=element)
  4. orf_caller (handling minus-strand element-sense normalization, Ref_Disrupted_Hap_Restored,
     and Novel_ORF_NonRef_Or_Expanded)
  5. HMMER domain summary join -> combine.py (unified table, locus summary, and
     taxonomically stratified per-donor burden separating HERV_Retroviridae vs
     LTR_Retrotransposon_Metaviridae)
"""
from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from pan_herv.catalog.build_catalog import main as build_catalog_main
from pan_herv.extraction import assembly_extract, discovery, flank_anchors
from pan_herv.orf import combine, orf_caller
from pan_herv.orf.orf_caller import reverse_complement
from pan_herv.schema import (
    DISCOVERY_SOLO_LTR_HIDING_PROVIRUS,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    LOCUS_CATALOG_COLUMNS,
    ORF_NOVEL_IN_NONREF_INSERTION,
    ORF_REF_DISRUPTED_HAP_RESTORED,
    ORF_REF_INTACT_HAP_INTACT,
    LocusRecord,
    atomic_write_tsv,
    read_tsv,
)


def _deterministic_dna(length: int, seed: int) -> str:
    """Deterministic pseudo-random DNA free of homopolymers/stops for anchors."""
    bases = "ACGT"
    state = seed
    out = []
    for _ in range(length):
        state = (1103515245 * state + 12345) & 0x7FFFFFFF
        out.append(bases[(state >> 16) & 3])
    return "".join(out)


def _make_clean_orf_dna(n_codons: int, *, stop_at_codon: int = -1) -> str:
    """Create an ATG-to-TAA coding sequence of n_codons sense codons (plus stop)."""
    safe_codons = ("GCT", "GCC", "GAA", "GAC", "TTC", "GGT", "ATC", "AAG", "CTG", "CCG", "CGT", "ACC")
    codons = ["ATG"]
    for i in range(1, n_codons):
        if i == stop_at_codon:
            codons.append("TAG")
        else:
            codons.append(safe_codons[i % len(safe_codons)])
    codons.append("TAA")
    return "".join(codons)


class TestEndToEndIntegration(unittest.TestCase):
    def test_full_pipeline_solo_ltr_discovery_minus_strand_and_hmmer_join(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            # Build three distinct loci along synthetic chr1:
            # 1) HERVW_disrupted (+ strand): GRCh38 has premature stop at codon 60; HG002#1 restores intact 140-aa ORF.
            # 2) PNMA2_minus (- strand, Metaviridae): intact 130-aa ORF on minus strand in both ref and HG002#1.
            # 3) Solo-LTR in GRCh38 (968 bp LTR5_Hs), hiding a 5,000 bp full provirus with an intact 150-aa ORF in HG002#1!
            hervw_ref_orf = _make_clean_orf_dna(140, stop_at_codon=60)
            hervw_hap_orf = _make_clean_orf_dna(140)
            pnma2_sense_orf = _make_clean_orf_dna(130)
            pnma2_genomic_minus = reverse_complement(pnma2_sense_orf)
            solo_ltr_seq = _deterministic_dna(968, seed=101)
            expanded_provirus_body = (
                solo_ltr_seq
                + _deterministic_dna(1200, seed=202)
                + _make_clean_orf_dna(150)
                + _deterministic_dna(1400, seed=303)
                + solo_ltr_seq
            )

            # Assemble synthetic reference chr1 with unique flanks around each locus
            ref_parts = []
            cursor = 0

            def add_ref(seq: str) -> tuple[int, int]:
                nonlocal cursor
                s = cursor
                ref_parts.append(seq)
                cursor += len(seq)
                return s, cursor

            add_ref(_deterministic_dna(8000, seed=11))
            hervw_start, hervw_end = add_ref(
                _deterministic_dna(300, seed=12) + hervw_ref_orf + _deterministic_dna(300, seed=13)
            )
            add_ref(_deterministic_dna(12000, seed=21))
            pnma2_start, pnma2_end = add_ref(
                _deterministic_dna(200, seed=22) + pnma2_genomic_minus + _deterministic_dna(200, seed=23)
            )
            add_ref(_deterministic_dna(12000, seed=31))
            solo_start, solo_end = add_ref(solo_ltr_seq)
            add_ref(_deterministic_dna(8000, seed=41))

            ref_seq = "".join(ref_parts)
            ref_fa = root / "ref.fa"
            ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")

            # Assemble synthetic HG002#1 contig1 with restored HERV-W, intact PNMA2, and expanded solo-LTR provirus
            asm_parts = []
            acursor = 0

            def add_asm(seq: str) -> tuple[int, int]:
                nonlocal acursor
                s = acursor
                asm_parts.append(seq)
                acursor += len(seq)
                return s, acursor

            add_asm(ref_seq[:hervw_start])
            a_hervw_s, a_hervw_e = add_asm(
                ref_seq[hervw_start:hervw_start + 300]
                + hervw_hap_orf
                + ref_seq[hervw_end - 300:hervw_end]
            )
            add_asm(ref_seq[hervw_end:pnma2_start])
            a_pnma2_s, a_pnma2_e = add_asm(ref_seq[pnma2_start:pnma2_end])
            add_asm(ref_seq[pnma2_end:solo_start])
            a_prov_s, a_prov_e = add_asm(expanded_provirus_body)
            add_asm(ref_seq[solo_end:])

            asm_seq = "".join(asm_parts)
            asm_fa = root / "HG002#1.fa"
            asm_fa.write_text(f">ctg1\n{asm_seq}\n", encoding="utf-8")

            # Reference UCSC rmsk (contains solo LTR5_Hs at solo_start..solo_end and HERV17-int at hervw)
            ref_rmsk = root / "ref_rmsk.txt"
            ref_rmsk.write_text(
                f"1\t1000\t10\t0\t0\tchr1\t{hervw_start}\t{hervw_end}\t0\t+\tHERV17-int\tLTR\tERV1\t1\t1000\t0\t1\n"
                f"2\t900\t5\t0\t0\tchr1\t{solo_start}\t{solo_end}\t0\t+\tLTR5_Hs\tLTR\tERVK\t1\t968\t0\t2\n",
                encoding="utf-8",
            )

            # Assembly RepeatMasker .out (1-based inclusive): shows full LTR5_Hs + HERVK-int + LTR5_Hs at a_prov_s..a_prov_e
            asm_rmsk = root / "HG002#1.out"
            body_s = a_prov_s + 968
            body_e = a_prov_e - 968
            asm_rmsk.write_text(
                "   SW   perc perc perc  query  position in query     matching   repeat      position in repeat\n"
                "score   div. del. ins.  sequence begin    end   (left)  repeat    class/family begin  end (left)  ID\n"
                "\n"
                f" 5000   1.0  0.0  0.0  ctg1   {a_prov_s + 1}  {a_prov_s + 968} (1000) + LTR5_Hs    LTR/ERVK   1  968 (0)  1\n"
                f" 9000   1.5  0.0  0.0  ctg1   {body_s + 1}  {body_e} (1000) + HERVK-int  LTR/ERVK   1  3050 (0) 2\n"
                f" 5000   1.0  0.0  0.0  ctg1   {body_e + 1}  {a_prov_e} (1000) + LTR5_Hs    LTR/ERVK   1  968 (0)  3\n",
                encoding="utf-8",
            )

            # Seed catalog has ONLY HERVW_disrupted and PNMA2_minus (does NOT include the solo-LTR!)
            seed_catalog = root / "seed_catalog.tsv"
            atomic_write_tsv(
                seed_catalog,
                [
                    LocusRecord(
                        locus_id="HERVW_chr1_disrupted",
                        chrom="chr1",
                        start=hervw_start,
                        end=hervw_end,
                        strand="+",
                        ref_build="GRCh38",
                        element_class=ELEMENT_CLASS_HERV,
                        retroviral_class="Class_I",
                        family="HERV-W",
                        subfamily="HERVW",
                        gene_symbol="ERVW-1",
                        int_rmsk_names="HERV17-int",
                        ref_state="provirus",
                        locus_origin="curated_functional",
                        expected_domains="env",
                    ).to_row(),
                    LocusRecord(
                        locus_id="PNMA2_chr1_minus",
                        chrom="chr1",
                        start=pnma2_start,
                        end=pnma2_end,
                        strand="-",
                        ref_build="GRCh38",
                        element_class=ELEMENT_CLASS_METAVIRIDAE,
                        retroviral_class="Ty3_Gypsy_Metaviridae",
                        family="PNMA",
                        subfamily="PNMA2",
                        gene_symbol="PNMA2",
                        ref_state="host_gene",
                        locus_origin="domesticated_host_gene",
                        expected_domains="capsid",
                    ).to_row(),
                ],
                LOCUS_CATALOG_COLUMNS,
            )

            # Liftover TSV projecting the assembly's expanded provirus onto GRCh38 solo_start..solo_end
            liftover_tsv = root / "liftover.tsv"
            liftover_tsv.write_text(
                "contig\tasm_start\tasm_end\tref_chrom\tref_start\tref_end\tref_strand\n"
                f"ctg1\t{a_prov_s}\t{a_prov_e}\tchr1\t{solo_start}\t{solo_end}\t+\n",
                encoding="utf-8",
            )
            haps_tsv = root / "haplotypes.tsv"
            haps_tsv.write_text(
                "haplotype_id\tasm_rmsk\trmsk_format\tpaf\tliftover_tsv\tvcf\n"
                f"HG002#1\t{asm_rmsk}\trmsk_out\t\t{liftover_tsv}\t\n",
                encoding="utf-8",
            )

            # Step 1: Run discovery cross-checker -> must detect SOLO_LTR_HIDING_PROVIRUS!
            disc_audit = root / "disc_audit.tsv"
            disc_promoted = root / "disc_promoted.tsv"
            discovery.main([
                "--catalog", str(seed_catalog),
                "--ref-rmsk", str(ref_rmsk),
                "--ref-build", "GRCh38",
                "--haplotypes-tsv", str(haps_tsv),
                "--mode", "rmsk",
                "--out-audit", str(disc_audit),
                "--out-promoted", str(disc_promoted),
            ])
            audit_rows = read_tsv(disc_audit)
            self.assertEqual(len(audit_rows), 1)
            self.assertEqual(audit_rows[0]["classification"], DISCOVERY_SOLO_LTR_HIDING_PROVIRUS)

            # Step 2: Merge discovery promotion into unified catalog via build_catalog
            merged_catalog = root / "loci_catalog.tsv"
            build_catalog_main([
                "--existing-catalog", str(seed_catalog),
                "--discovery-tsv", str(disc_promoted),
                "--ref-build", "GRCh38",
                "--out-catalog", str(merged_catalog),
            ])
            cat_rows = read_tsv(merged_catalog)
            self.assertEqual(len(cat_rows), 3)
            promoted_id = [r["locus_id"] for r in cat_rows if r["ref_state"] == "solo_ltr"][0]

            # Step 3: Build batched RepeatMasker-screened flank anchors
            anchor_fa = root / "anchors.fa"
            anchor_meta = root / "anchors.meta.tsv"
            flank_anchors.main([
                "--catalog", str(merged_catalog),
                "--ref", str(ref_fa),
                "--rmsk", str(ref_rmsk),
                "--flanks", "3000",
                "--inner", "200",
                "--out-fasta", str(anchor_fa),
                "--out-meta", str(anchor_meta),
            ])

            # Synthesize exact minimap2 PAF for the generated anchor coordinates on ctg1
            meta_rows = read_tsv(anchor_meta)
            paf_lines = []
            shift_after_solo = len(expanded_provirus_body) - len(solo_ltr_seq)

            def ref_to_asm_coord(pos: int) -> int:
                # HERV-W and PNMA2 kept identical lengths; positions >= solo_end shifted by expansion delta
                return pos + shift_after_solo if pos >= solo_end else pos

            for m in meta_rows:
                for side, s_col, e_col, name_col in (
                    ("5p", "a5_start", "a5_end", "a5_name"),
                    ("3p", "a3_start", "a3_end", "a3_name"),
                ):
                    rs, re = int(m[s_col]), int(m[e_col])
                    qlen = re - rs
                    ts, te = ref_to_asm_coord(rs), ref_to_asm_coord(re)
                    paf_lines.append(
                        f"{m[name_col]}\t{qlen}\t0\t{qlen}\t+\tctg1\t{len(asm_seq)}\t{ts}\t{te}\t{qlen}\t{qlen}\t60"
                    )
            anchors_paf = root / "anchors.paf"
            anchors_paf.write_text("\n".join(paf_lines) + "\n", encoding="utf-8")

            # Step 4: Run assembly_extract (orient_mode=element)
            manifest_tsv = root / "HG002#1.manifest.tsv"
            slices_dir = root / "slices"
            assembly_extract.main([
                "--anchor-meta", str(anchor_meta),
                "--paf", str(anchors_paf),
                "--asm", str(asm_fa),
                "--sample-id", "HG002",
                "--haplotype", "1",
                "--pad", "0",
                "--out-manifest", str(manifest_tsv),
                "--slices-dir", str(slices_dir),
            ])
            manifest_rows = read_tsv(manifest_tsv)
            self.assertEqual(len(manifest_rows), 3)
            by_loc = {r["locus_id"]: r for r in manifest_rows}
            self.assertEqual(by_loc[promoted_id]["extraction_status"], "OK")
            self.assertGreater(int(by_loc[promoted_id]["span_delta"]), 3000)

            # Step 5: Run orf_caller per locus (normalizing minus-strand ref to element sense, matching SLURM script)
            orf_dir = root / "orf_tsv"
            orf_dir.mkdir()
            for row in cat_rows:
                lid = row["locus_id"]
                s0, e0 = int(row["start"]), int(row["end"])
                rseq = ref_seq[s0:e0]
                if row["strand"] == "-":
                    rseq = reverse_complement(rseq)
                lref_fa = root / f"{lid}.ref.fa"
                lref_fa.write_text(f">{lid}_ref\n{rseq}\n", encoding="utf-8")
                orf_caller.main([
                    "--hap-fasta", by_loc[lid]["fasta_path"],
                    "--ref-fasta", str(lref_fa),
                    "--output-tsv", str(orf_dir / f"{lid}.orf.tsv"),
                    "--locus-id", lid,
                    "--strand", "+",
                    "--min-aa-len", "100",
                    "--ref-state", row["ref_state"],
                ])

            # Step 6: Synthetic HMMER domain summary TSVs joined via --domain-input
            dom_dir = root / "domains"
            dom_dir.mkdir()
            # Read actual feature names emitted by orf_caller to map HMMER hits cleanly
            hervw_feat = read_tsv(orf_dir / "HERVW_chr1_disrupted.orf.tsv")[0]["feature_name"]
            pnma2_feat = read_tsv(orf_dir / "PNMA2_chr1_minus.orf.tsv")[0]["feature_name"]
            prom_feat = read_tsv(orf_dir / f"{promoted_id}.orf.tsv")[0]["feature_name"]
            (dom_dir / "all.domains.tsv").write_text(
                "orf_id\tprimary_feature\tsupergroups\tdomain_hits\tbest_profile\tbest_ievalue\ttaxonomic_hint\tn_domains\n"
                f"HERVW_chr1_disrupted|HG002#1__{hervw_feat}\tenv\tenv\tHerv_env\tHerv_env\t1.2e-40\tHERV_Retroviridae\t1\n"
                f"PNMA2_chr1_minus|HG002#1__{pnma2_feat}\tcapsid\tcapsid\tPNMA\tPNMA\t3.5e-55\tLTR_Retrotransposon_Metaviridae\t1\n"
                f"{promoted_id}|HG002#1__{prom_feat}\tpol\tpol\tRVT_1\tRVT_1\t8.1e-35\tHERV_Retroviridae\t1\n",
                encoding="utf-8",
            )

            # Step 7: Run combine.py end-to-end with --domain-input
            out_unified = root / "unified.tsv"
            out_locus = root / "locus_summary.tsv"
            out_donor = root / "donor_burden.tsv"
            combine.main([
                "--catalog-tsv", str(merged_catalog),
                "--manifest-tsv", str(manifest_tsv),
                "--orf-input", str(orf_dir),
                "--domain-input", str(dom_dir),
                "--out-unified-tsv", str(out_unified),
                "--out-locus-summary-tsv", str(out_locus),
                "--out-donor-burden-tsv", str(out_donor),
            ])

            unified = {r["locus_id"]: r for r in read_tsv(out_unified)}
            self.assertEqual(unified["HERVW_chr1_disrupted"]["ref_comparison"], ORF_REF_DISRUPTED_HAP_RESTORED)
            self.assertEqual(unified["HERVW_chr1_disrupted"]["hmmer_domain_hit"], "Herv_env")
            self.assertEqual(unified["HERVW_chr1_disrupted"]["feature_name"], "env")

            self.assertEqual(unified["PNMA2_chr1_minus"]["ref_comparison"], ORF_REF_INTACT_HAP_INTACT)
            self.assertEqual(unified["PNMA2_chr1_minus"]["hmmer_domain_hit"], "PNMA")
            self.assertEqual(unified["PNMA2_chr1_minus"]["feature_name"], "capsid")

            self.assertEqual(unified[promoted_id]["ref_comparison"], ORF_NOVEL_IN_NONREF_INSERTION)
            self.assertEqual(unified[promoted_id]["hmmer_domain_hit"], "RVT_1")
            self.assertEqual(unified[promoted_id]["feature_name"], "pol")

            # Verify donor burden separates HERV_Retroviridae vs LTR_Retrotransposon_Metaviridae
            burden = read_tsv(out_donor)
            classes_seen = {r["element_class"] for r in burden}
            self.assertEqual(classes_seen, {ELEMENT_CLASS_HERV, ELEMENT_CLASS_METAVIRIDAE})
            meta_row = [r for r in burden if r["element_class"] == ELEMENT_CLASS_METAVIRIDAE][0]
            self.assertEqual(int(meta_row["n_intact_capsid"]), 1)


if __name__ == "__main__":
    unittest.main()
