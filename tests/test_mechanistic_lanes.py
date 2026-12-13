import random
import unittest

from pan_herv.functional.audit_all_sololtr_purity import (
    classify_sololtr_purity,
    compute_tandem_periodicity,
    count_span_delta_modes,
    inspect_inserted_sequence,
)
from pan_herv.functional.mechanistic_epigenome_footprint import assign_11zone_bin
from pan_herv.functional.mechanistic_gtex_sqtl_protein import (
    classify_intron_geometry,
    vid_to_gtex_variant_id,
)


class TestMechanisticLanes(unittest.TestCase):
    def test_sololtr_purity_separates_canonical_ltr_from_vntr_and_large_sv(self):
        # 1) Canonical non-repetitive HML-2 LTR5_Hs insertion with 6-bp TSD and TG..CA termini
        rng = random.Random(42)
        body = "".join(rng.choices("ACGT", k=900))
        left = "GCTAGCTAGCTAGCTAAGGTAG"
        right = "CCGGTTAACCGGAATTCCGGTT"
        ltr = "TGTGGGGAAAAGCAAGAGAGATCAGATTGTTACTG" + body + "CCCACCCCTACA"
        empty = left + right
        present = left + ltr + "AGGTAG" + right
        d = inspect_inserted_sequence(present, empty)
        cls = classify_sololtr_purity(
            n_modes=2, q90_minus_q10_bp=970, net_ins_bp=d["total_net_ins_bp"],
            primary_ins_bp=d["primary_ins_bp"], tandem_self_sim=d["tandem_self_sim"],
            tsd=d["tsd"], tg_ca=d["tg_ca_termini"], hml2_sig=d["hml2_ltr5hs_sig"],
            n_ins_blocks=d["n_ins_blocks"],
        )
        self.assertEqual(cls, "CANONICAL_SOLO_LTR_HIGH")
        self.assertEqual(d["tsd"], "AGGTAG")
        self.assertTrue(d["hml2_ltr5hs_sig"])

        # 2) Hyperpolymorphic 57-bp VNTR (like LTR10A chr19:2.82Mb)
        unit57 = "GTCACCTGCTCTGACCTTAGTTATCCTTGGTCACCTGCTCTGTTCTTAGTCACCCTT"
        vntr_seq = unit57 * 8
        per, sim = compute_tandem_periodicity(vntr_seq)
        self.assertIn(per, (28, 29, 57))
        self.assertGreater(sim, 0.85)
        cls_vntr = classify_sololtr_purity(
            n_modes=6, q90_minus_q10_bp=1200, net_ins_bp=456,
            primary_ins_bp=456, tandem_self_sim=sim,
            tsd="", tg_ca="none", hml2_sig=False, n_ins_blocks=2,
        )
        self.assertEqual(cls_vntr, "LTR_ADJACENT_VNTR")

        # 3) Large 9.57-kb structural variant (like THE1B chr9:101.36Mb)
        cls_sv = classify_sololtr_purity(
            n_modes=2, q90_minus_q10_bp=9560, net_ins_bp=9570,
            primary_ins_bp=9570, tandem_self_sim=0.25,
            tsd="", tg_ca="none", hml2_sig=False, n_ins_blocks=1,
        )
        self.assertEqual(cls_sv, "LARGE_SV_OR_PROVIRUS")

    def test_count_span_delta_modes_bimodal_vs_multimodal(self):
        bimodal = [10] * 100 + [-955] * 80
        n_m, _ = count_span_delta_modes(bimodal)
        self.assertEqual(n_m, 2)
        multi = [-420] * 50 + [-360] * 40 + [10] * 60 + [70] * 45 + [680] * 20
        n_mm, _ = count_span_delta_modes(multi)
        self.assertGreaterEqual(n_mm, 4)

    def test_gtex_vid_and_sqtl_intron_geometry(self):
        self.assertEqual(vid_to_gtex_variant_id("7:108340388:G:GT"), "chr7_108340388_G_GT_b38")
        self.assertEqual(classify_intron_geometry(143253209, 143253210, 143200000, 143300000), ("ELEMENT_INSIDE_SPLICED_INTRON", 0))
        self.assertEqual(classify_intron_geometry(1000, 2000, 1800, 5000), ("ELEMENT_OVERLAPS_5P_SPLICE_SITE", 0))
        self.assertEqual(classify_intron_geometry(1000, 2000, 5000, 9000), ("ELEMENT_UPSTREAM_OF_INTRON", 3000))

    def test_assign_11zone_bin_respects_strand_orientation(self):
        # Element [10000, 13000] on '+' strand: 9600 is up_500_0, 10500 is elem_5p, 13400 is dn_0_500
        self.assertEqual(assign_11zone_bin(9600, 10000, 13000, "+"), "up_500_0")
        self.assertEqual(assign_11zone_bin(10500, 10000, 13000, "+"), "elem_5p")
        self.assertEqual(assign_11zone_bin(13400, 10000, 13000, "+"), "dn_0_500")
        # Element [10000, 13000] on '-' strand: 13400 is up_500_0 (5' upstream!), 12500 is elem_5p, 9600 is dn_0_500
        self.assertEqual(assign_11zone_bin(13400, 10000, 13000, "-"), "up_500_0")
        self.assertEqual(assign_11zone_bin(12500, 10000, 13000, "-"), "elem_5p")
        self.assertEqual(assign_11zone_bin(9600, 10000, 13000, "-"), "dn_0_500")


if __name__ == "__main__":
    unittest.main()
