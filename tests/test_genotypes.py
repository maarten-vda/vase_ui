"""VCF parsing and the distinct eligibility rules used by each VASE output."""

import unittest

from vase_ui.genotypes import hemizygous_if_x_linked, parse_genotype


class GenotypeTests(unittest.TestCase):
    def test_format_order_and_called_allele_balance(self):
        for layout, sample in [
            ("GT:AD:DP:GQ", "0|2:15,3,5:27:85.5"),
            ("GQ:GT:DP:AD", "85.5:0|2:27:15,3,5"),
            ("AD:PL:DP:GQ:GT", "15,3,5:99,0,99:27:85.5:0|2"),
        ]:
            with self.subTest(layout=layout):
                call = parse_genotype(sample, layout)
                self.assertEqual(call.gt, "0|2")
                self.assertTrue(call.phased)
                self.assertEqual(call.alleles, ("0", "2"))
                self.assertEqual(call.alternate_indices, (2,))
                self.assertEqual(call.allele_depths, (15, 3, 5))
                self.assertEqual((call.depth, call.quality, call.allele_balance), (27, 85.5, .25))

    def test_ploidy_zygosity_and_reference_calls(self):
        for gt, zygosity, alts in [
            ("0", "Reference", ()), ("0/0", "Reference", ()), ("0|0", "Reference", ()),
            ("1", "Haploid alternate", (1,)), ("2", "Haploid alternate", (2,)),
            ("1/0", "Heterozygous", (1,)), ("12|2", "Heterozygous", (2, 12)),
            ("2|2", "Homozygous alternate", (2,)), ("1/1", "Homozygous alternate", (1,)),
        ]:
            with self.subTest(gt=gt):
                call = parse_genotype(gt)
                self.assertEqual(call.zygosity, zygosity)
                self.assertEqual(call.is_reference, not alts)
                self.assertEqual(call.is_carrier, bool(alts))
                self.assertEqual(call.alternate_indices, alts)
                self.assertFalse(call.is_missing)
                self.assertFalse(call.is_partial)

    def test_missing_and_unavailable_genotypes_are_not_reference_evidence(self):
        for sample, layout in [
            ("./.", "GT"), (".|.", "GT"), ("None/None", "GT"), (None, "GT"),
            (".", "GT"), ("", "GT"), ("0/1:25", None), ("25:12", "DP:GQ"), ("25", "DP:GT"),
        ]:
            with self.subTest(sample=sample, layout=layout):
                call = parse_genotype(sample, layout)
                self.assertTrue(call.is_missing)
                self.assertFalse(call.is_partial)
                self.assertFalse(call.is_reference)
                self.assertFalse(call.is_carrier)
                self.assertIsNone(call.zygosity)
                self.assertEqual(call.alternate_indices, ())

    def test_partial_calls_have_no_zygosity_but_can_identify_an_alt(self):
        for gt, alts in [("0/.", ()), ("./1", (1,)), ("2|.", (2,)), ("1/.", (1,))]:
            with self.subTest(gt=gt):
                call = parse_genotype(f"{gt}:8,2,4:14", "GT:AD:DP")
                self.assertTrue(call.is_partial)
                self.assertFalse(call.is_missing)
                self.assertFalse(call.is_reference)
                self.assertEqual(call.alternate_indices, alts)
                self.assertEqual(call.is_carrier, bool(alts))
                self.assertFalse(call.is_cohort_carrier)
                self.assertIsNone(call.zygosity)
                self.assertIsNone(call.allele_balance)

    def test_excel_haploid_calls_and_incomplete_gt_use_the_same_counting_rules(self):
        # An empty field in a numeric Excel column can promote integer calls to floats.
        self.assertEqual(parse_genotype(1.0).cohort_zygosity, "Haploid alternate")
        self.assertTrue(parse_genotype(0.0).is_reference)
        for value in (None, float("nan"), "1/.", "0/bad", "invalid"):
            call = parse_genotype(value)
            self.assertFalse(call.is_cohort_carrier)
            self.assertIsNone(call.workbook_zygosity)

    def test_invalid_metrics_preserve_field_positions_and_zeroes(self):
        call = parse_genotype("0/2:6,.,2:0:0", "GT:AD:DP:GQ")
        self.assertEqual(call.allele_depths, (6, None, 2))
        self.assertEqual((call.depth, call.quality, call.allele_balance), (0, 0.0, .25))
        for sample in ("0/1:0,0", "0/1:.,10:-1:1e4", "0/2:5,5:12.5:-3", "1/2:1,2,3:.:."):
            with self.subTest(sample=sample):
                call = parse_genotype(sample, "GT:AD:DP:GQ")
                self.assertEqual((call.depth, call.quality, call.allele_balance), (None, None, None))

    def test_duplicate_fields_preserve_the_existing_consumer_policies(self):
        layout = "GT:DP:GT:DP"
        sample = "1/1:15:0/2:21"
        first = parse_genotype(sample, layout)
        last = parse_genotype(sample, layout, last_field=True)
        self.assertEqual((first.gt, first.depth), ("1/1", 15))
        self.assertEqual((last.gt, last.depth), ("0/2", 21))
        self.assertEqual(parse_genotype("1/1:15", layout, last_field=True), first)

    def test_workbook_and_cohort_classify_alternate_genotypes(self):
        for gt, excel, cohort, male_x in [
            ("0/1", "Heterozygous", "Heterozygous", False),
            ("1/1", "Homozygous alternate", "Homozygous alternate", True),
            ("1|1", "Homozygous alternate", "Homozygous alternate", True),
            ("2/2", "Homozygous alternate", "Homozygous alternate", True),
            ("2", "Haploid alternate", "Haploid alternate", True),
            ("1/2", "Heterozygous", "Heterozygous", False),
            ("0/2", "Heterozygous", "Heterozygous", False),
            ("2|0", "Heterozygous", "Heterozygous", False),
            ("1/.", None, None, False),
            ("0/0", None, None, False),
            ("./.", None, None, False),
        ]:
            with self.subTest(gt=gt):
                call = parse_genotype(f"{gt}:30")
                self.assertEqual(call.workbook_zygosity, excel)
                self.assertEqual(call.cohort_zygosity, cohort)
                self.assertEqual(hemizygous_if_x_linked(cohort, male=True), male_x)
                self.assertFalse(hemizygous_if_x_linked(cohort, male=False))
