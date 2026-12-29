#!/usr/bin/env python3
"""Selection of the possible-swap score margin (Methods; Supplementary Table S9).

Uses the same simulated label exchanges and the same accounting as
validate_tool.py (Table S3), so the row for the default margin of 0.20
reproduces Table S3 exactly.

For each margin from 0 to 0.50 in steps of 0.025 we record, averaged over
repeats:
  detection    fraction of exchanged runs flagged as possible swaps
  false flags  fraction of correctly labeled runs flagged as possible swaps
               (all runs that were not exchanged)
  Youden's J   detection - false flags

Three analyses:
  1. Full-cohort sweep with the Table S3 exchanges (seed 100), and a second,
     independent set of exchanges (seed 1000) to check that the optimum does
     not depend on one set of simulations.
  2. Donor-half selection: donors (twin pairs in PXD001064) are split into two
     halves; each half is scored as its own cohort, the margin is selected in
     one half and applied to the other. The loss in J measures how optimistic
     a margin selected and evaluated on the same donors is.
  3. Transfer between studies: the margin selected in one study is applied to
     the other.

    python analysis_margin_sweep.py
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from proteotrace.core import normalise, similarity
from validate_tool import COHORTS, account, plant_swaps, verdicts

GRID = np.round(np.arange(0.0, 0.501, 0.025), 3)
DEFAULT = 0.20


def load(name):
    spec = COHORTS[name]
    matrix = pd.read_csv(spec["matrix"], sep="\t", index_col=0)
    samples = pd.read_csv(spec["samples"], sep="\t", dtype=str)
    samples = samples[samples["run"].isin(matrix.index)].reset_index(drop=True)
    return matrix.loc[samples["run"]], samples


def score(matrix, samples):
    return similarity(normalise(matrix, samples.set_index("run")["batch"]))


def sweep(matrix, samples, n_pairs, repeats, seed, specificity=0.99):
    """Per-repeat detection, false flags and J for every margin in GRID."""
    scores = score(matrix, samples)
    rows = []
    for r in range(repeats):
        exchanged, swapped = plant_swaps(samples, n_pairs, np.random.default_rng(seed + r))
        for margin in GRID:
            a = account(verdicts(scores, exchanged, margin, specificity), samples, swapped)
            rows.append({"repeat": r, "margin": float(margin),
                         "detection": a["sensitivity"],
                         "false_flags": a["flagged_any_unplanted"],
                         "false_flags_uninvolved": a["flagged_uninvolved"],
                         "flags_other_runs_exchanged_donors": a["flagged_collateral"]})
    per_repeat = pd.DataFrame(rows)
    per_repeat["J"] = per_repeat["detection"] - per_repeat["false_flags"]
    return per_repeat


def summarise(per_repeat):
    g = per_repeat.groupby("margin")
    out = g[["detection", "false_flags", "false_flags_uninvolved",
             "flags_other_runs_exchanged_donors", "J"]].mean()
    out["J_mc_se"] = g["J"].std(ddof=1) / np.sqrt(g.size())
    # Paired difference from the best margin, per repeat (same exchanges).
    best = out["J"].idxmax()
    wide = per_repeat.pivot(index="repeat", columns="margin", values="J")
    diff = wide.sub(wide[best], axis=0)
    out["J_minus_best"] = diff.mean()
    out["J_minus_best_mc_se"] = diff.std(ddof=1) / np.sqrt(len(wide))
    return out


def best_margin(summary):
    return float(summary["J"].idxmax())


def donor_halves(name, matrix, samples, splits, repeats, n_pairs, rng):
    if name == "PXD001064":
        unit = samples["donor"].str.extract(r"(Twin pair-\d+)")[0]   # keep twins together
    else:
        unit = samples["donor"]
    units = unit.unique()
    rows = []
    for k in range(splits):
        u = units.copy()
        rng.shuffle(u)
        halves = [set(u[: len(u) // 2]), set(u[len(u) // 2:])]
        parts = [samples[unit.isin(h)].reset_index(drop=True) for h in halves]
        sums = [summarise(sweep(matrix.loc[p["run"]], p, n_pairs, repeats, 900 + 31 * k + 7 * h))
                for h, p in enumerate(parts)]
        for a, b in ((0, 1), (1, 0)):
            m_a, m_b = best_margin(sums[a]), best_margin(sums[b])
            rows.append({"split": k, "selected_in_A": m_a, "best_in_B": m_b,
                         "J_A_at_selected": sums[a]["J"][m_a],
                         "J_B_at_selected": sums[b]["J"][m_a],
                         "J_B_at_own_best": sums[b]["J"][m_b],
                         "J_B_at_default": sums[b]["J"][DEFAULT]})
    out = pd.DataFrame(rows)
    out["optimism"] = out["J_A_at_selected"] - out["J_B_at_selected"]
    out["loss_vs_B_best"] = out["J_B_at_own_best"] - out["J_B_at_selected"]
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=30)
    ap.add_argument("--pairs", type=int, default=12)
    ap.add_argument("--splits", type=int, default=8)
    ap.add_argument("--half-repeats", type=int, default=12)
    ap.add_argument("--half-pairs", type=int, default=6)
    ap.add_argument("--out", type=Path, default=Path("data/margin_sweep.json"))
    args = ap.parse_args()

    result = {"grid": [float(m) for m in GRID], "default_margin": DEFAULT,
              "repeats": args.repeats, "pairs_per_repeat": args.pairs,
              "J": "detection minus false flags among all runs that were not exchanged",
              "cohorts": {}}
    tables = []
    full = {}
    for name in COHORTS:
        matrix, samples = load(name)
        res = {}
        for label, seed in (("seed100", 100), ("seed1000", 1000)):
            s = summarise(sweep(matrix, samples, args.pairs, args.repeats, seed))
            res[label] = s
            t = s.copy()
            t.insert(0, "cohort", name)
            t.insert(1, "exchanges", label)
            tables.append(t.reset_index())
        full[name] = res["seed100"]

        halves = donor_halves(name, matrix, samples, args.splits, args.half_repeats,
                              args.half_pairs, np.random.default_rng(7))
        result["cohorts"][name] = {
            "runs": int(len(samples)), "donors": int(samples["donor"].nunique()),
            "best_margin": {k: best_margin(v) for k, v in res.items()},
            "sweep": {k: v.round(6).reset_index().to_dict(orient="records") for k, v in res.items()},
            "donor_halves": {
                "selected_margins": halves["selected_in_A"].value_counts().sort_index().to_dict(),
                "median_optimism": float(halves["optimism"].median()),
                "mean_optimism": float(halves["optimism"].mean()),
                "median_loss_vs_best": float(halves["loss_vs_B_best"].median()),
                "mean_loss_vs_best": float(halves["loss_vs_B_best"].mean()),
                "rows": halves.round(6).to_dict(orient="records")},
        }

    transfer = {}
    for a, b in (("PXD001064", "PXD004242"), ("PXD004242", "PXD001064")):
        m = best_margin(full[a])
        transfer[f"{a}->{b}"] = {"margin": m, "J_in_receiving": float(full[b]["J"][m]),
                                 "receiving_best_margin": best_margin(full[b]),
                                 "receiving_best_J": float(full[b]["J"].max()),
                                 "loss": float(full[b]["J"].max() - full[b]["J"][m])}
    result["transfer"] = transfer

    table = pd.concat(tables, ignore_index=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.round(6).to_csv(args.out.with_suffix(".tsv"), sep="\t", index=False)
    args.out.write_text(json.dumps(result, indent=2, default=float) + "\n", encoding="utf-8")

    pd.set_option("display.width", 160)
    for name in COHORTS:
        for label in ("seed100", "seed1000"):
            t = table[(table.cohort == name) & (table.exchanges == label)].set_index("margin")
            print(f"\n{name}, exchanges {label}: best margin {t['J'].idxmax():.3f}")
            print(t[["detection", "false_flags", "false_flags_uninvolved", "J", "J_mc_se",
                     "J_minus_best", "J_minus_best_mc_se"]].round(3).to_string())
        h = result["cohorts"][name]["donor_halves"]
        print(f"\n{name} donor halves: selected {h['selected_margins']}, "
              f"optimism median {h['median_optimism']:.3f} mean {h['mean_optimism']:.3f}, "
              f"loss vs best median {h['median_loss_vs_best']:.3f} mean {h['mean_loss_vs_best']:.3f}")
    for k, v in transfer.items():
        print(f"transfer {k}: margin {v['margin']}, J {v['J_in_receiving']:.3f}, "
              f"receiving best {v['receiving_best_margin']} J {v['receiving_best_J']:.3f}, loss {v['loss']:.3f}")
    print(f"\nwritten to {args.out} and {args.out.with_suffix('.tsv')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
