#!/usr/bin/env python3
"""Check the statistical routines against established implementations.

1. AUC. All scripts call scikit-learn's roc_auc_score. The earlier rank
   formulas (mid-rank Mann-Whitney and ordinal-rank) are reproduced here and compared with roc_auc_score on the pair
   scores of all three data sets and on inputs with many ties.
2. ICC (analysis_individuality.icc). For every protein, the between-donor and
   within-donor mean squares are taken from the statsmodels ANOVA table
   (anova_lm of an OLS fit with donor as the only factor); the ICC is then
   formed with the same n0 correction for unequal group sizes. statsmodels
   does not provide this ICC directly, so the hand-written routine is kept and
   checked here.
3. Weighted Pearson correlation (analysis_individuality.weighted_corr). For
   every run pair, the correlation is recomputed with statsmodels DescrStatsW
   on the proteins measured in both runs. The hand-written routine computes
   all pairs at once with pairwise-complete proteins, which DescrStatsW does not
   do, so it is kept and checked here. The unweighted case is also compared
   with pandas DataFrame.corr.

Requires statsmodels (only for this check).

    python checks/validate_statistics.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
import statsmodels
import statsmodels.api as sm
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
from statsmodels.formula.api import ols
from statsmodels.stats.weightstats import DescrStatsW

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import analysis_individuality as AI  # noqa: E402

OUT = ROOT / "checks" / "outputs" / "validate_statistics.json"


# ------------------------------------------------------------------ AUC
def auc_midrank(y, s):            # previous routine: analysis_individuality, checks/reference_lib
    r = rankdata(s)
    n1, n0 = y.sum(), (~y).sum()
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def auc_ordinal(y, s):            # previous routine: export_pxd004242_pairs, figure_data, plot_figS1
    order = np.argsort(s)
    ranked = np.empty(len(order), dtype=float)
    ranked[order] = np.arange(1, len(order) + 1)
    return float((ranked[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum()))


def check_auc(cohorts):
    rows = []
    sets = []
    for c in cohorts:
        s = AI.PE_corr(c["z"].to_numpy(dtype=float))[c["ii"], c["jj"]]
        ok = np.isfinite(s)
        sets.append((c["name"], c["same"][ok], s[ok]))
    rng = np.random.default_rng(1)
    for k in range(20):           # many ties: scores rounded to one or two decimals
        n = int(rng.integers(50, 2000))
        y = rng.random(n) < rng.uniform(0.05, 0.5)
        if y.all() or not y.any():
            continue
        s = np.round(rng.normal(size=n) + y * rng.uniform(0, 2), int(rng.integers(1, 3)))
        sets.append((f"ties_{k}", y, s))
    for name, y, s in sets:
        ref = roc_auc_score(y.astype(int), s)
        rows.append({"set": name, "n_pos": int(y.sum()), "n_neg": int((~y).sum()),
                     "n_tied_scores": int(len(s) - len(np.unique(s))),
                     "sklearn": float(ref),
                     "diff_midrank": abs(auc_midrank(y, s) - ref),
                     "diff_ordinal": abs(auc_ordinal(y, s) - ref)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ ICC
def icc_statsmodels(z, donors):
    out = np.zeros(z.shape[1])
    for f in range(z.shape[1]):
        col = z[:, f]
        ok = np.isfinite(col)
        d = pd.DataFrame({"v": col[ok], "donor": donors[ok]})
        n_i = d.groupby("donor").size()
        keep = n_i[n_i >= 2].index
        if len(keep) < 3:
            continue
        d = d[d["donor"].isin(keep)]
        table = sm.stats.anova_lm(ols("v ~ C(donor)", data=d).fit(), typ=1)
        msb = table.loc["C(donor)", "mean_sq"]
        msw = table.loc["Residual", "mean_sq"]
        n_i = d.groupby("donor").size()
        n, k = n_i.sum(), len(n_i)
        n0 = (n - (n_i ** 2).sum() / n) / (k - 1)
        sb = max((msb - msw) / n0, 0.0)
        out[f] = sb / (sb + msw) if (sb + msw) > 0 else 0.0
    return out


def check_icc(cohorts):
    rows = []
    for c in cohorts:
        z = c["z"].to_numpy(dtype=float)
        mine = AI.icc(z, c["donor"])
        ref = icc_statsmodels(z, c["donor"])
        rows.append({"cohort": c["name"], "proteins": int(z.shape[1]),
                     "proteins_with_icc": int((ref > 0).sum()),
                     "max_abs_diff": float(np.max(np.abs(mine - ref))),
                     "median_icc": float(np.median(ref))})
    return pd.DataFrame(rows), mine, ref


# ------------------------------------------------------------------ weighted Pearson
def check_weighted_corr(cohorts):
    rows = []
    for c in cohorts:
        z = c["z"].to_numpy(dtype=float)
        w = AI.icc(z, c["donor"])
        mine_w = AI.weighted_corr(z, w)
        mine_1 = AI.weighted_corr(z, np.ones(z.shape[1]))
        pandas_1 = c["z"].T.corr(min_periods=30).to_numpy()
        n = z.shape[0]
        diffs_w, diffs_1, used = [], [], 0
        for i in range(n):
            for j in range(i + 1, n):
                m = np.isfinite(z[i]) & np.isfinite(z[j])
                if m.sum() < 30:
                    continue
                xy = np.column_stack([z[i, m], z[j, m]])
                if w[m].sum() > 0:
                    ref = DescrStatsW(xy, weights=w[m]).corrcoef[0, 1]
                    diffs_w.append(abs(mine_w[i, j] - ref))
                ref1 = DescrStatsW(xy, weights=np.ones(m.sum())).corrcoef[0, 1]
                diffs_1.append(abs(mine_1[i, j] - ref1))
                used += 1
        both = np.isfinite(mine_1) & np.isfinite(pandas_1)
        rows.append({"cohort": c["name"], "run_pairs": used,
                     "max_abs_diff_weighted_vs_DescrStatsW": float(np.max(diffs_w)),
                     "max_abs_diff_unweighted_vs_DescrStatsW": float(np.max(diffs_1)),
                     "max_abs_diff_unweighted_vs_pandas_corr": float(np.max(np.abs(mine_1[both] - pandas_1[both])))})
    return pd.DataFrame(rows)


def main() -> int:
    cohorts = [AI.cohort_pxd001064(ROOT), AI.cohort_pxd004242(ROOT), AI.cohort_pxd062541(ROOT)]
    versions = {"numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
                "scikit-learn": sklearn.__version__, "statsmodels": statsmodels.__version__}
    print("versions:", versions)

    a = check_auc(cohorts)
    print("\nAUC: roc_auc_score versus the previous routines")
    print(a.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    i, _, _ = check_icc(cohorts[:2])          # ICC is estimated only in the development data sets
    print("\nICC: hand-written routine versus statsmodels ANOVA mean squares")
    print(i.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    w = check_weighted_corr(cohorts)
    print("\nWeighted Pearson correlation versus statsmodels DescrStatsW")
    print(w.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({"versions": versions, "auc": a.to_dict(orient="records"),
                               "icc": i.to_dict(orient="records"),
                               "weighted_corr": w.to_dict(orient="records")}, indent=2) + "\n",
                   encoding="utf-8")
    print(f"\nwritten to {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
