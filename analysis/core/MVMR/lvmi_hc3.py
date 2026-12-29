"""Post hoc LVMI and HC3 sensitivity analyses. Uses the output of run.py and influence.py."""
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm
from scipy.special import ndtr

import run as core
from lvmi import build_input, make_s6, read_csv, require

Z = norm.ppf(.975)
LOCI = ("PNPLA3", "TM6SF2", "PNPLA3+TM6SF2")
DIAGNOSTIC_SETS = ("primary", "adjBMI", "GIANT_select", "GIANT_estimate")
NAMES = {
    "primary": "Common selection",
    "adjBMI": "BMI-adjusted PDFF",
    "GIANT_select": "GIANT selection",
    "GIANT_estimate": "GIANT estimation",
    "EAF10": "EAF threshold 0.10",
    "noPAL": "Exclude palindromes",
    "LD01": "LD r2 0.01",
    "BMI_5e10": "BMI P < 5e-10",
    "BMI_5e12": "BMI P < 5e-12",
    "adjBMI_GIANT_select": "BMI-adjusted PDFF, GIANT selection",
    "adjBMI_EAF10": "BMI-adjusted PDFF, EAF threshold 0.10",
    "adjBMI_noPAL": "BMI-adjusted PDFF, Exclude palindromes",
    "LVM_only": "LV mass selection only",
}
UNITS = {"lvm": "g", "lvedv": "transformed SD", "lvmi": "g/m2"}


def fit(d, ep, check_deletion=False):
    """Joint PDFF + BMI IVW, no intercept. Parameters in exposure SD units."""
    x = d[["bx", "bm"]].to_numpy(float)
    sx = d[["sx", "sm"]].to_numpy(float)
    y, sy = d[["b_" + ep, "s_" + ep]].to_numpy(float).T
    n, k = x.shape
    require(n > k and d.rsid.is_unique and np.isfinite(np.column_stack((x, sx, y, sy))).all()
            and (sx > 0).all() and (sy > 0).all(), f"Invalid data for {ep}")
    X, Y = x / sy[:, None], y / sy
    U, R = np.linalg.qr(X, mode="reduced")
    require(np.linalg.matrix_rank(R) == k, "Rank deficient model")
    b = np.linalg.solve(R, U.T @ Y)
    resid = Y - X @ b
    h = (U**2).sum(axis=1)
    require((1 - h > 1e-10).all(), "HC3 undefined at unit leverage")
    A = np.linalg.solve(R, U.T)
    q, df = resid @ resid, n - k
    se = np.linalg.norm(A, axis=1) * np.sqrt(max(1., q / df))
    # HC3 uses the whitened regression. No second multiplication by Q / df.
    hc3 = np.linalg.norm(A * (resid / (1 - h)), axis=1)
    require((se > 0).all() and (hc3 > 0).all(), "Degenerate standard error")
    if check_deletion:
        # Independent check using true deletion fits and SVD, with no hat matrix.
        loo = [np.linalg.lstsq(np.delete(X, i, axis=0), np.delete(Y, i), rcond=None)[0]
               for i in range(n)]
        np.testing.assert_allclose(hc3, np.linalg.norm(np.array(loo) - b, axis=0),
                                   rtol=1e-9, atol=1e-12)
    # Q_A is evaluated at IVW, assuming zero exposure error covariances.
    qa = np.sum((resid * sy)**2 / (sy**2 + np.sum((sx * b)**2, axis=1)))
    values = dict(n=n, Q=q, df=df, P_Q=chi2.sf(q, df), QA=qa, P_QA=chi2.sf(qa, df))
    for j, name in enumerate(["PDFF", "BMI"]):
        other = 1 - j
        a = x[:, other]
        delta = (a @ x[:, j]) / (a @ a)
        values["F_" + name] = np.sum((x[:, j] - delta * a)**2 /
                                      (sx[:, j]**2 + (delta * sx[:, other])**2)) / (n - 1)
        values[name] = b[j]
        for tail, err in [("", se[j]), ("_HC3", hc3[j])]:
            values[name + "_SE" + tail] = err
            values[name + "_lo" + tail] = b[j] - Z * err
            values[name + "_hi" + tail] = b[j] + Z * err
            values[name + "_P" + tail] = 2 * ndtr(-abs(b[j] / err))
    return values, resid**2


def record(model, ep, omit, data, *, verify=True):
    stats, contributions = fit(data, ep, check_deletion=verify)
    return dict(model=model, selection=NAMES[model], outcome=ep, unit=UNITS[ep],
                omit=omit, **stats), contributions


def check_against_run(current, table, extra=None):
    """Compare with the output of run.py and influence.py, by identifiers and not row order."""
    idx = ["model", "outcome", "omit"]
    table = table.set_index(idx, verify_integrity=True).sort_index()
    sub = current.set_index(idx, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(sub.index, table.index)
    pairs = dict(n="k", F_PDFF="F_PDFF", F_BMI="F_BMI", Q="Q", P_Q="Q_p",
                 QA="QA", P_QA="QA_p", PDFF="pdff_beta", PDFF_SE="pdff_se",
                 PDFF_lo="pdff_lo", PDFF_hi="pdff_hi", PDFF_P="pdff_p",
                 BMI="bmi_beta", BMI_SE="bmi_se", BMI_P="bmi_p")
    for name, column in pairs.items():
        np.testing.assert_allclose(sub[name], table[column], rtol=1e-7, atol=1e-11, err_msg=name)
    if extra is not None:
        rhs = extra.set_index(idx[:2], verify_integrity=True).sort_index()
        lhs = sub.xs("none", level="omit")
        pd.testing.assert_index_equal(lhs.index, rhs.index)
        for name, key in [("SE", "SE"), ("lo", "lower"), ("hi", "upper"), ("P", "P")]:
            np.testing.assert_allclose(lhs["PDFF_" + name + "_HC3"], rhs["HC3_" + key],
                                       rtol=1e-7, atol=1e-11)


def mass_only():
    """Select variants on LV mass data alone, without requiring LVEDV data."""
    volume = core.volume
    try:
        core.volume = core.mass
        rows, _ = core.make_set("LVM_only")
    finally:
        core.volume = volume
    require(len(rows) == 117, "Unexpected LVM-only selection")
    return pd.DataFrame(rows).drop(columns=["b_lvedv", "s_lvedv"])


def analyse(out):
    out.mkdir(parents=True, exist_ok=True)
    instruments = read_csv(core.result / "instruments.csv")
    by_model = {m: g.reset_index(drop=True) for m, g in instruments.groupby("model", sort=False)}
    require(set(by_model) == set(NAMES) - {"LVM_only"}, "Unexpected strategies")
    primary, raw, qc = build_input(by_model["primary"])
    by_model["primary"] = primary
    results, leave, q = {}, {}, {}
    for model, group in by_model.items():
        for ep in ("lvm", "lvedv") + (("lvmi",) if model == "primary" else ()):
            key = (model, ep, "none")
            results[key], q[model, ep] = record(*key, group)
            if model not in DIAGNOSTIC_SETS:
                continue
            if ep != "lvmi":
                for loci in LOCI:
                    # The GIANT estimation set can use a proxy at TM6SF2.
                    omit = group.gene.isin(loci.split("+"))
                    require(omit.sum() == len(loci.split("+")), f"Missing locus in {model}")
                    k = (model, ep, loci)
                    results[k], _ = record(*k, group.loc[~omit])
            for rs in group.rsid:
                k = (model, ep, rs)
                row, _ = record(*k, group.loc[group.rsid != rs], verify=False)
                leave[k] = dict(**row, delta_PDFF=row["PDFF"] - results[key]["PDFF"])
    full = pd.DataFrame(list(results.values()))
    loo = pd.DataFrame(list(leave.values()))
    check_against_run(full[full.outcome != "lvmi"], read_csv(core.result / "summary.csv"),
                 read_csv(core.result / "robustness.csv"))
    check_against_run(loo[loo.outcome != "lvmi"], read_csv(core.result / "leave_one_out.csv"))
    s6 = make_s6(primary, raw, q["primary", "lvm"], q["primary", "lvmi"])
    mass = mass_only()
    require(set(mass.rsid) - set(primary.rsid) == {"rs77641763"}, "Unexpected extra variant")
    only, _ = record("LVM_only", "lvm", "none", mass)
    s4a = []
    for ep in ("lvm", "lvedv"):
        s4a.append(results["primary", ep, "none"])
        # Keep the structurally inapplicable LVEDV row separate from missing HC3 values.
        s4a.append(only if ep == "lvm" else dict(model="LVM_only", outcome=ep, unit=UNITS[ep],
                    selection=NAMES["LVM_only"], omit="not_applicable"))
        s4a.append(results["primary", ep, LOCI[-1]])
    s4b = full[full["omit"] != "none"]
    s4c = []
    for ep in ("lvm", "lvedv"):
        d = loo[(loo.model == "primary") & (loo.outcome == ep)]
        hit = d.loc[d.delta_PDFF.abs().idxmax()]
        s4c.append(dict(outcome=ep, unit=UNITS[ep], deletions=len(d),
                        PDFF_min=d.PDFF.min(), PDFF_max=d.PDFF.max(),
                        max_abs_change_rsid=hit.omit, PDFF_after=hit.PDFF, F_PDFF_after=hit.F_PDFF,
                        P_lt_05=int((d.PDFF_P < .05).sum()),
                        HC3_P_lt_05=int((d.PDFF_P_HC3 < .05).sum())))
    s4d = [results["primary", "lvm", "none"]]
    for rs in ["rs11039200", "rs1229984"]:
        selected = leave["primary", "lvm", rs]
        # As in the complete fits, also verify these two highlighted HC3 intervals by deletion.
        test, _ = record("primary", "lvm", rs, primary.loc[primary.rsid != rs])
        np.testing.assert_allclose(test["PDFF_SE_HC3"], selected["PDFF_SE_HC3"])
        s4d.append(test)
    s4d.append(results["primary", "lvmi", "none"])
    s5 = full[(full["omit"] == "none") & (full.model != "primary")]
    require((len(s4b), len(s5), len(loo)) == (24, 22, 848), "Unexpected output dimensions")
    tables = {"Table_S4a": pd.DataFrame(s4a), "Table_S4b": s4b, "Table_S4c": pd.DataFrame(s4c),
              "Table_S4d": pd.DataFrame(s4d), "Table_S5": s5, "leave_one_out_HC3": loo,
              "LVMI_alignment": qc, "Data_S6_LVMI": s6}
    for name, tab in tables.items():
        tab.to_csv(out / (name + ".csv"), index=False, encoding="utf-8-sig",
                   float_format="%.13g" if name == "Data_S6_LVMI" else "%.15g", na_rep="NA")
    print("PASS: IVW cross-checks and HC3 deletion verification for all full and locus-exclusion fits.")
    print(tables["Table_S4d"][["outcome", "omit", "n", "PDFF", "PDFF_P", "PDFF_P_HC3"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    analyse(parser.parse_args().output)
