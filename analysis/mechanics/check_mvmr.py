#!/usr/bin/env python3
"""Two-exposure summary MVMR cross-check. Run python check_mvmr.py input.tsv > check.tsv
Requires Python 3, NumPy and SciPy. TSV fields bx,sx,bm,sm,by,sy are harmonized
beta and standard error pairs for PDFF, BMI and the outcome, respectively.
One independent SNP per row. Assumes disjoint exposure GWAS (gencov=0).

F_cond follows MVMR 0.4.9 strength_mvmr. Q_A is pleiotropy_mvmr at IVW.
SE_mre and P_z use MendelianRandomization mr_mvivw with model="random".
SE_lm and P_t reproduce MVMR ivw_mvmr's unrestricted weighted regression.
For L SNPs, delta=(m'x)/(m'm), F_x=sum((x-delta*m)^2/(sx^2+delta^2*sm^2))/(L-1).
Reverse the roles of x and m for F_m. IVW minimizes Q_IVW=sum((y-Xb)^2/sy^2),
X=[x,m], without intercept. Q_A instead divides each squared residual by
sy^2 + b_x^2*sx^2 + b_m^2*sm^2. Both Q p-values use chi-square(L-2).
SE_mre^2=diag((X'WX)^-1)*max(1,Q_IVW/(L-2)), W=diag(1/sy^2).
SE_lm drops the lower bound of 1. Neither method addresses weak instruments,
LD, invalid exclusion restrictions, allele mismatches, or sample overlap.
Q_A at IVW is not the weak-IV-robust minimized Q.

https://github.com/WSpiller/MVMR/tree/master/R
https://wspiller.github.io/MVMR/news/index.html
https://rdrr.io/cran/MendelianRandomization/man/mr_mvivw.html
https://doi.org/10.1002/sim.9133
"""
import argparse
import csv
import sys
import numpy as np
from scipy.stats import chi2, norm, t


def conditional_f(a, sa, b, sb):
    d = (b @ a) / (b @ b)  # unweighted, no intercept
    return np.sum((a - d * b)**2 / (sa**2 + d**2 * sb**2)) / (len(a) - 1)


def check(data):
    x, sx, m, sm, y, sy = np.asarray(data, dtype=float).T
    if len(x) < 3 or not np.isfinite(data).all() or np.any(np.array([sx, sm, sy]) <= 0):
        raise ValueError("Need >=3 variants, finite effects and positive standard errors.")
    X = np.column_stack([x, m]) / sy[:, None]
    if np.linalg.matrix_rank(X) != 2:
        raise ValueError("Exposure effects have rank <2.")
    F = [conditional_f(x, sx, m, sm), conditional_f(m, sm, x, sx)]
    U, R = np.linalg.qr(X, mode="reduced")
    beta = np.linalg.solve(R, U.T @ (y / sy))
    residual = y - x * beta[0] - m * beta[1]
    df = len(x) - 2
    q = np.sum((residual / sy)**2)
    qa = np.sum(residual**2 / (sy**2 + (sx * beta[0])**2 + (sm * beta[1])**2))
    se_fix = np.linalg.norm(np.linalg.inv(R), axis=1)
    se_mre = se_fix * np.sqrt(max(1.0, q / df))
    se_lm = se_fix * np.sqrt(q / df)
    for i, label in enumerate(["PDFF", "BMI"]):
        yield dict(exposure=label, N_SNP=len(x), F_cond=F[i], beta=beta[i],
                   SE_mre=se_mre[i], P_z=2 * norm.sf(abs(beta[i]) / se_mre[i]),
                   df=df, Q_IVW=q, P_Q_IVW=chi2.sf(q, df), Q_A=qa, P_Q_A=chi2.sf(qa, df),
                   SE_lm=se_lm[i], P_t=2 * t.sf(abs(beta[i]) / se_lm[i], df) if se_lm[i] else np.nan)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tsv")
    path = parser.parse_args().tsv
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        a = np.asarray([[float(r[k]) for k in ("bx", "sx", "bm", "sm", "by", "sy")]
                        for r in rows]).reshape((-1, 6))
    result = list(check(a))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(result[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
