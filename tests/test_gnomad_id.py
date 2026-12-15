import unittest
from unittest.mock import patch

import pandas as pd

import process_multisample_sheet


class GnomadIdTests(unittest.TestCase):
    def make_row(self, **sample_fields):
        values = {
            "chrom": "1",
            "pos": 123,
            "ref": "A",
            "alts": "C,G",
            "FORMAT": "GT:AD",
            "HGVSc": "NM_000000.1:c.1A>C",
            "HGVSp": "NP_000000.1:p.Lys1Asn",
        }
        values.update(sample_fields)
        return pd.Series(values)

    def test_selects_alternate_allele_index_from_proband_genotype(self):
        row = self.make_row(
            **{
                "proband%raw": "0/2:12,0,8",
                "unaffected%raw": "0/1:10,7,0",
                "CSQ": "unchanged annotation",
            }
        )
        with patch.object(process_multisample_sheet, "probands_list", ["proband"], create=True):
            result = process_multisample_sheet.make_hgvs_id(row)

        self.assertEqual(result["gnomAD_ID"], "1-123-A-G")
        self.assertEqual(result["alts"], "C,G")
        self.assertEqual(result["CSQ"], "unchanged annotation")

    def test_selects_first_alternate_allele_from_heterozygous_genotype(self):
        row = self.make_row(**{"proband%raw": "0/1:12,8,0"})
        with patch.object(process_multisample_sheet, "probands_list", ["proband"], create=True):
            result = process_multisample_sheet.make_hgvs_id(row)

        self.assertEqual(result["gnomAD_ID"], "1-123-A-C")

    def test_reports_each_alt_index_called_across_proband_alleles(self):
        row = self.make_row(**{"proband%raw": "1/2:8,5,6"})
        with patch.object(process_multisample_sheet, "probands_list", ["proband"], create=True):
            result = process_multisample_sheet.make_hgvs_id(row)

        self.assertEqual(result["gnomAD_ID"], "1-123-A-C,G")

    def test_keeps_all_alts_when_no_proband_alt_call_is_available(self):
        row = self.make_row(**{"proband%raw": "0/0:12,0,0"})
        with patch.object(process_multisample_sheet, "probands_list", ["proband"], create=True):
            result = process_multisample_sheet.make_hgvs_id(row)

        self.assertEqual(result["gnomAD_ID"], "1-123-A-C,G")


if __name__ == "__main__":
    unittest.main()
