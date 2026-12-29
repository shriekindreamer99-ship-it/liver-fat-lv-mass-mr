"""The estimates drawn in Figure 2 must equal the reference results. Needs the standard library only."""
import csv
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "reference"
SETS = {"BMI-adjusted PDFF GWAS": "adjBMI", "GIANT BMI, selection": "GIANT_select",
        "GIANT BMI, selection and estimation": "GIANT_estimate", "Frequency tolerance 0.10": "EAF10",
        "Palindromic variants excluded": "noPAL", "LD r² threshold 0.01": "LD01",
        "BMI P < 5 × 10⁻¹⁰": "BMI_5e10", "BMI P < 5 × 10⁻¹²": "BMI_5e12"}
METHODS = {"MR-Egger": "Egger", "Weighted median": "median"}


def table(name):
    with open(REF / name, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def pick(rows, **keys):
    hit = [r for r in rows if all(r[k] == v for k, v in keys.items())]
    if len(hit) != 1:
        raise AssertionError(f"{len(hit)} rows for {keys}")
    return hit[0]


class Figure2Test(unittest.TestCase):
    def test_plotted_values(self):
        text = (ROOT / "figures/make_figures_1_2.py").read_text(encoding="utf8")
        block = text.split('ESTIMATES = """')[1].split('"""')[0].strip().splitlines()
        core = table("core/MVMR/results/summary.csv")
        extended = table("extended/results/coefficients.csv")
        mass_only = table("lvmi_hc3/Table_S4a.csv")
        pleiotropy = table("pleiotropy/results/sensitivity.csv")
        self.assertEqual(len(block), 39)
        for line in block:
            panel, group, label, outcome, exposure, *drawn = line.split("|")
            ep = {"LV mass": "lvm", "LVEDV": "lvedv"}[outcome]
            if group == "Further adjustment":
                r = pick(extended, model=label.split()[1], endpoint=ep.upper(), exposure=exposure)
                source = [r["beta"], r["MRE_lo"], r["MRE_hi"]]
            elif label == "LV mass data only":
                r = pick(mass_only, model="LVM_only", outcome=ep)
                source = [r["PDFF"], r["PDFF_lo"], r["PDFF_hi"]]
            elif label in METHODS:
                r = pick(pleiotropy, endpoint=ep.upper(), model="B")
                source = [r[METHODS[label] + s] for s in ("_beta", "_lo", "_hi")]
            else:
                omit = label.replace(" and ", "+") if group.startswith("Major") else "none"
                r = pick(core, model=SETS.get(label, "primary"), outcome=ep, omit=omit)
                source = [r[exposure.lower() + s] for s in ("_beta", "_lo", "_hi")]
            for a, b in zip(map(float, drawn), map(float, source)):
                with self.subTest(label=label, outcome=outcome, exposure=exposure):
                    self.assertAlmostEqual(a, b, delta=1e-6 * max(1, abs(b)))


if __name__ == "__main__":
    unittest.main()
