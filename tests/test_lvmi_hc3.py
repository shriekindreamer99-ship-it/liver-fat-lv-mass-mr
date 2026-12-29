"""Independent checks of the reference tables and of the GRCh37/38 input filters."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis/core/MVMR"))
from lvmi import LVMI, align_build, build_input, read_csv

RESULT = ROOT / "reference/lvmi_hc3"
BASE = ROOT / "reference/core/MVMR/results"


def sandwich(d, ep):
    """Normal equations in original units. Independent of the QR solver in lvmi_hc3.py."""
    x = d[["bx", "bm"]].to_numpy()
    w = d["s_" + ep].to_numpy() ** -2
    y = d["b_" + ep].to_numpy()
    bread = np.linalg.inv((x.T * w) @ x)
    beta = bread @ (x.T @ (y * w))
    h = w * ((x @ bread) * x).sum(axis=1)
    score = (w * (y - x @ beta) / (1. - h))[:, None] * x
    se = np.sqrt(np.diag(bread @ (score.T @ score) @ bread))
    return np.r_[beta, se, 2 * ndtr(-np.abs(beta / se))]


class LvmiHc3Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        t = read_csv(BASE / "instruments.csv")
        cls.groups = {k: g.set_index("rsid") for k, g in t.groupby("model")}
        cls.d, cls.orig, _ = build_input(t[t.model == "primary"])
        cls.raw = read_csv(LVMI / "LVMI37.tsv")
        s6 = read_csv(RESULT / "Data_S6_LVMI.csv").set_index("rsID", verify_integrity=True)
        cls.groups["primary"]["b_lvmi"] = s6.Beta_LVMI_g_m2
        cls.groups["primary"]["s_lvmi"] = s6.SE_LVMI_g_m2
        cls.s6 = s6

    def test_order_and_allele_swap(self):
        raw = self.raw.sample(frac=1, random_state=23).reset_index(drop=True)
        raw[["effect_allele", "other_allele"]] = raw[["other_allele", "effect_allele"]].to_numpy()
        raw.beta = -raw.beta
        raw.effect_allele_frequency = 1 - raw.effect_allele_frequency
        test = align_build(self.d, raw, 37)
        for field in ("b_lvmi", "s_lvmi", "eaf_lvmi"):
            np.testing.assert_allclose(test[field], self.orig[field], rtol=0, atol=1e-14)

    def test_bad_variants_fail(self):
        for field, value in [("variant_id", self.raw.variant_id.iloc[1]), ("effect_allele", "N"),
                             ("base_pair_location", 1), ("standard_error", 0),
                             ("effect_allele_frequency", 1.1), ("beta", float("nan"))]:
            altered = self.raw.copy()
            altered.loc[0, field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                align_build(self.d, altered, 37)
        with self.assertRaises(ValueError):
            align_build(self.d, self.raw.iloc[:-1], 37)
        bad = self.raw.copy()
        pal = (self.d.EA + self.d.OA).isin(["AT", "TA", "CG", "GC"])
        rs = self.d.loc[pal, "rsid"].iloc[0]
        d = self.d.copy()
        d.loc[d.rsid == rs, "eaf_pdff"] = .5
        bad.loc[bad.variant_id == rs, "effect_allele_frequency"] = .5
        with self.assertRaisesRegex(ValueError, "palindrome"):
            align_build(d, bad, 37)

    def test_data_s6_alone(self):
        s = self.s6.rename(columns={"Beta_PDFF_SD": "bx", "Beta_BMI_SD": "bm",
            "Beta_LVM_g": "b_lvm", "SE_LVM_g": "s_lvm",
            "Beta_LVMI_g_m2": "b_lvmi", "SE_LVMI_g_m2": "s_lvmi"})
        table = read_csv(RESULT / "Table_S4d.csv")
        for row in table.itertuples():
            t = s if row.omit == "none" else s.drop(row.omit)
            self.assertEqual(row.n, len(t))
            self.check_fit(row, t)
            if row.omit == "none":
                q = ((t["b_" + row.outcome] - t.bx * row.PDFF - t.bm * row.BMI)
                     / t["s_" + row.outcome])**2
                np.testing.assert_allclose(q, t[row.outcome.upper() + "_Q_contribution"],
                                           rtol=1e-9, atol=1e-12)
                self.assertAlmostEqual(q.sum(), row.Q, places=9)

    def check_fit(self, row, data):
        expected = [row.PDFF, row.BMI, row.PDFF_SE_HC3, row.BMI_SE_HC3, row.PDFF_P_HC3, row.BMI_P_HC3]
        np.testing.assert_allclose(sandwich(data, row.outcome), expected, rtol=1e-8, atol=1e-12)

    def test_loo(self):
        t = read_csv(RESULT / "leave_one_out_HC3.csv")
        self.assertEqual(len(t), 848)
        self.assertFalse(t.duplicated(["model", "outcome", "omit"]).any())
        for row in t.itertuples():
            self.check_fit(row, self.groups[row.model].drop(row.omit))

    def test_locus_proxy_and_alternatives(self):
        for table in ("Table_S4b", "Table_S5"):
            for row in read_csv(RESULT / (table + ".csv")).itertuples():
                g = self.groups[row.model]
                g = g[~g.gene.isin(row.omit.split("+"))]
                self.assertEqual(len(g), row.n)
                self.check_fit(row, g)

    def test_mass_only(self):
        t = read_csv(RESULT / "Table_S4a.csv")
        data = read_csv(RESULT / "LVM_only_variants.csv")
        data = data[data.reason == "keep"].rename(columns={"by": "b_lvm", "sy": "s_lvm"})
        self.assertEqual(len(data), 117)
        row = next(t[(t.model == "LVM_only") & (t.outcome == "lvm")].itertuples())
        self.check_fit(row, data)
        self.assertTrue(t.loc[(t.model == "LVM_only") & (t.outcome == "lvedv"), "PDFF_P_HC3"].isna().all())
        self.assertEqual(t.PDFF_P_HC3.notna().sum(), 5)


if __name__ == "__main__":
    unittest.main()
