import math
import unittest

import numpy as np

from pan_herv.functional.audit_hml3_ebv_locus import find_first_orf_disruption_context
from pan_herv.functional.conditional_finemap_sololtr import (
    extract_inserted_and_tsd,
    joint_two_predictor_ols,
    translate_longest_atg_orf,
)
from pan_herv.functional.longread_junction_audit import classify_aligned_read


class TestDeepDiveLanes(unittest.TestCase):
    def test_joint_two_predictor_ols_identifies_true_causal_variant(self):
        rng = np.random.default_rng(42)
        n = 120
        x_causal = rng.integers(0, 3, size=n).astype(np.float64)
        # x_tag is in strong LD with x_causal (~85% identical, 15% recombinant discordant!)
        x_tag = x_causal.copy()
        flip_idx = rng.choice(n, size=18, replace=False)
        x_tag[flip_idx] = (x_tag[flip_idx] + 1) % 3
        cov = rng.normal(0, 1, size=(n, 2))
        y = 1.2 * x_causal + 0.5 * cov[:, 0] + rng.normal(0, 0.5, size=n)

        res = joint_two_predictor_ols(x_causal, x_tag, y, cov)
        self.assertGreater(res["r2_raw"], 0.45)
        self.assertLess(res["joint"]["p1_given_2"], 1e-10)
        self.assertGreater(res["joint"]["p2_given_1"], 0.05)
        self.assertLess(res["delta_aic_m1_minus_m2"], -10.0)

    def test_extract_inserted_and_tsd_finds_canonical_ltr_and_p53_motif(self):
        left = "ACGTACGTACGTACGTTTAG"  # ends with 4-bp TSD TTAG
        right = "GGCCTTAAGGCCTTAAGGCC"
        # Canonical 5'-TG...CA-3' LTR with embedded p53 half-site RRRCWWGYYY (AGGCATGCCC) and TATA box
        ltr = "TG" + "CCGG" + "AGGCATGCCC" + "AATTT" + "TATAAA" + "CCCGGG" * 8 + "CA"
        empty = left + right
        present = left + ltr + "TTAG" + right
        info = extract_inserted_and_tsd(present, empty)
        self.assertEqual(info["pure_elem_len_bp"], len(ltr))
        self.assertEqual(info["tsd"], "TTAG")
        self.assertIn("TG..CA_fwd", info["tg_ca_termini"])
        self.assertIn("p53_halfsite_RRRCWWGYYY", info["motif_hits"])
        self.assertIn("TATA_box", info["motif_hits"])

    def test_classify_aligned_read_distinguishes_intron_skip_from_chimeric_splice(self):
        # Element at [10000, 15000] on '+' strand
        # 1) Intron skip completely over element (like 1q23.3 counterexample)
        c_skip = classify_aligned_read(
            blocks=[(9000, 9500), (16000, 16500)],
            introns=[(9500, 16000)],
            elem_start=10000,
            elem_end=15000,
            mapq=60,
            read_is_reverse=False,
            elem_on_asm_strand="+",
        )
        self.assertEqual(c_skip["read_class"], "INTRON_SKIP_OVER_ELEMENT")
        self.assertEqual(c_skip["internal_bp"], 0)

        # 2) Chimeric spliced read from inside 5' LTR to downstream host exon (like 1p31.1b -> SLC44A5)
        c_chim = classify_aligned_read(
            blocks=[(10200, 10800), (16500, 17200)],
            introns=[(10800, 16500)],
            elem_start=10000,
            elem_end=15000,
            mapq=60,
            read_is_reverse=False,
            elem_on_asm_strand="+",
        )
        self.assertEqual(c_chim["read_class"], "CHIMERIC_SPLICED_INTO_ELEMENT")
        self.assertEqual(c_chim["rel_strand"], "SENSE")
        self.assertEqual(len(c_chim["chimeric_junctions"]), 1)
        self.assertEqual(c_chim["chimeric_junctions"][0][2], "ELEM_TO_RIGHT_FLANK")

        # 3) Boundary-crossing unspliced readthrough on antisense strand
        c_bnd = classify_aligned_read(
            blocks=[(9600, 10800)],
            introns=[],
            elem_start=10000,
            elem_end=15000,
            mapq=60,
            read_is_reverse=True,
            elem_on_asm_strand="+",
        )
        self.assertEqual(c_bnd["read_class"], "BOUNDARY_CROSSING_UNSPLICED")
        self.assertEqual(c_bnd["rel_strand"], "ANTISENSE")

        # 4) Internal unique with internal splice junction (e.g. Env/Rec)
        c_int = classify_aligned_read(
            blocks=[(10200, 10700), (13800, 14600)],
            introns=[(10700, 13800)],
            elem_start=10000,
            elem_end=15000,
            mapq=60,
            read_is_reverse=False,
            elem_on_asm_strand="+",
        )
        self.assertEqual(c_int["read_class"], "ELEMENT_INTERNAL_EXONIC_UNIQUE")
        self.assertEqual(len(c_int["internal_junctions"]), 1)

        # 5) Internal multimapper kept separate
        c_mm = classify_aligned_read(
            blocks=[(11000, 12000)],
            introns=[],
            elem_start=10000,
            elem_end=15000,
            mapq=0,
            read_is_reverse=False,
            elem_on_asm_strand="+",
        )
        self.assertEqual(c_mm["read_class"], "ELEMENT_INTERNAL_MULTIMAP")

    def test_find_first_orf_disruption_context_detects_homopolymer_frameshift(self):
        flank = "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC"
        # Intact 180-aa ORF with an 8-bp poly-A tract followed by identical downstream sequence containing out-of-frame TGA ("CTGATG")
        prefix_nt = "ATG" + "GCT" * 30 + "GAAAAAAAA"  # 8 A's
        body_nt = "CCTGATG" + "GCT" * 148 + "TAA"
        seq_intact = flank + prefix_nt + body_nt + flank
        # Insert 1 extra 'A' inside the poly-A tract -> downstream body_nt is identical, now hitting in-frame TGA stop!
        seq_lost = flank + prefix_nt + "A" + body_nt + flank

        aa_i, _, _, _ = translate_longest_atg_orf(seq_intact, min_aa=150)
        self.assertGreaterEqual(len(aa_i), 180)

        info = find_first_orf_disruption_context(seq_intact, seq_lost, min_aa=150)
        self.assertEqual(info["status"], "aligned")
        self.assertTrue(info["lesion_type"].startswith("1bp_INS(+A_in_polyA_"))
        self.assertGreaterEqual(info["homopolymer_run_len_intact"], 8)
        self.assertEqual(info["flank_1kb_mismatches"], 0)


if __name__ == "__main__":
    unittest.main()
