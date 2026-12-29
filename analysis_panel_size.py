#!/usr/bin/env python3
"""Effect of protein panel size on matching (Table S8).

Draws 20 random subsets of 30, 50, 75 and 100 proteins from the default panel
(proteins measured in at least 99% of runs or missing from only one run),
repeats the default processing for each subset, and recalculates AUC and
sensitivity at 99% specificity for the main run pairs:
  PXD001064  same donor vs unrelated donors, different acquisition days
  PXD004242  same donor vs different donors, different plates, in 20 random
             selections of one technical run per sample

A pair is scored only when the two runs share at least 30 proteins.
Scoring uses the reference implementation in checks/reference_lib.py.

    python analysis_panel_size.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "checks"))
from reference_lib import (load_pxd001064, extract_pxd004242, load_pxd004242_meta,  # noqa: E402
                           longitudinal, draw_one_run_per_sample, preprocess,
                           pairwise_corr, pairs_from, auc, sens_at_spec)

# 150 is computed to keep the random draws identical to the reported run, but it is not
# reported: it exceeds the default panel in some PXD004242 run selections.
SIZES = [30, 50, 75, 100, 150]
NSUB = 20
rng = np.random.default_rng(20261228)


def default_panel(X):
    P = X.where(X > 0)
    nmiss = P.isna().sum(axis=0)
    cov = P.notna().mean(axis=0)
    return list(cov.index[(cov >= 0.99) | (nmiss <= 1)])


def evaluate(X, meta, feats, pos_mask_fn, neg_mask_fn):
    L, _ = preprocess(X, meta["batch"], features=feats)
    S = pairwise_corr(L.to_numpy(), min_periods=min(30, len(feats)))
    P = pairs_from(S, meta, cols=[c for c in ("donor", "batch", "pair_id") if c in meta])
    pos, neg = pos_mask_fn(P), neg_mask_fn(P)
    y = np.r_[np.ones(pos.sum(), bool), np.zeros(neg.sum(), bool)]
    s = np.r_[P.score[pos], P.score[neg]]
    n_scored = int(pos.sum())
    return auc(y, s), sens_at_spec(y, s), n_scored


def run(name, X, meta, pos_fn, neg_fn, out):
    feats = default_panel(X)
    a, se, npos = evaluate(X, meta, feats, pos_fn, neg_fn)
    out.append(dict(data=name, size=len(feats), sub=-1, auc=a, sens=se, npos=npos))
    for k in SIZES:
        if k >= len(feats):
            continue
        for b in range(NSUB):
            sub = list(rng.choice(feats, k, replace=False))
            a, se, npos = evaluate(X, meta, sub, pos_fn, neg_fn)
            out.append(dict(data=name, size=k, sub=b, auc=a, sens=se, npos=npos))


out = []
# PXD001064: positives same donor, different day; negatives unrelated, different day
X, meta = load_pxd001064()
run("PXD001064", X, meta,
    lambda P: P.same_donor & ~P.same_batch,
    lambda P: ~P.same_donor & ~P.same_pair_id & ~P.same_batch, out)

# PXD004242: 20 random one-run-per-sample selections
V = extract_pxd004242()
m_all = longitudinal(load_pxd004242_meta())
m_all = m_all[m_all.index.isin(V.index)]
for sel in range(20):
    m = draw_one_run_per_sample(m_all, rng)
    run(f"PXD004242_sel{sel}", V.loc[m.index], m,
        lambda P: P.same_donor & ~P.same_batch,
        lambda P: ~P.same_donor & ~P.same_batch, out)

df = pd.DataFrame(out)
df.to_csv(ROOT / "data" / "panel_size.tsv", sep="\t", index=False)
df["ds"] = df.data.str.split("_").str[0]
df["full"] = df["sub"] < 0
print(df[df.full].groupby("ds")[["size", "auc", "sens", "npos"]].median())
q = df[~df.full].groupby(["ds", "size"]).agg(
    auc_med=("auc", "median"), auc_lo=("auc", lambda x: x.quantile(.025)), auc_hi=("auc", lambda x: x.quantile(.975)),
    sens_med=("sens", "median"), sens_lo=("sens", lambda x: x.quantile(.025)), sens_hi=("sens", lambda x: x.quantile(.975)),
    npos=("npos", "median"))
print(q.round(3).to_string())
