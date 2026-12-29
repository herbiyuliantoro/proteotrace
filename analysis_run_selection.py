#!/usr/bin/env python3
"""Label-exchange simulations over random PXD004242 run selections.

Tables S3-S5 and Figure 6B use one run per sample chosen by the
timepoint-rotation rule, which had a higher AUC than all 200 random selections
(Table S2). This script repeats the same simulations for each of those 200
random selections (seeds 20260919 + i, as in Table S2 and Figure 5A) and for
the rotation selection, so that the variation caused by run selection can be
reported.

For each selection:
  - verdicts with the deposited labels unchanged (Table S4);
  - the exchange simulation of validate_tool.py at the default margin 0.20
    (12 reciprocal same-plate exchanges, 30 repeats, seeds 100-129; Table S3);
  - the visit-count analysis of analysis_tool_visit_curve.py with fewer
    repeats per selection (Table S5 and Figure 6B).

    python analysis_run_selection.py
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analysis_pxd004242_assignment_sensitivity import select_rotation
from analysis_pxd004242_layer1 import read_sample_table, select_runs
from proteotrace.core import normalise, similarity
from validate_tool import account, plant_swaps, verdicts

MATRIX = "data/PXD004242/PXD004242_protein_matrix.tsv"
SAMPLES = "data/PXD004242/PXD004242_biological_samples.tsv"
DRAW_SEED = 20260919          # seeds of the 200 random selections in Table S2
KEYS = ("sensitivity", "flagged_uninvolved", "flagged_collateral", "flagged_any_unplanted")


def as_samples(meta: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({"run": meta.index.to_numpy(), "donor": meta["individual"].astype(str).to_numpy(),
                         "batch": meta["plate"].to_numpy()}).reset_index(drop=True)


def one_selection(matrix, samples, args) -> dict:
    annotation = samples.set_index("run")
    z = normalise(matrix.loc[samples["run"]], annotation["batch"])
    scores = similarity(z)
    clean = verdicts(scores, samples, args.margin, 0.99)["verdict"].value_counts()
    out = {"proteins": int(z.n_features),
           **{f"clean_{v}": int(clean.get(v, 0)) for v in ("ok", "review", "swap_suspected",
                                                          "no_reference", "unscorable")}}
    rows = []
    for r in range(args.repeats):
        planted, swapped = plant_swaps(samples, args.pairs, np.random.default_rng(args.seed + r))
        rows.append(account(verdicts(scores, planted, args.margin, 0.99), samples, swapped))
    sim = pd.DataFrame(rows)
    out.update({k: float(sim[k].mean()) for k in KEYS})

    for k in range(2, 8):
        vals = []
        for r in range(args.visit_repeats):
            rng = np.random.default_rng(args.visit_seed + 1000 * k + r)
            keep = []
            for _, block in samples.groupby("donor"):
                if len(block) >= k:
                    keep += list(rng.choice(block.index.to_numpy(), k, replace=False))
            sub = samples.loc[sorted(keep)].reset_index(drop=True)
            ann = sub.set_index("run")
            sc = similarity(normalise(matrix.loc[sub["run"]], ann["batch"]))
            planted, swapped = plant_swaps(sub, args.pairs, rng)
            vals.append(account(verdicts(sc, planted, args.margin, 0.99), sub, swapped))
        v = pd.DataFrame(vals)
        for key in ("sensitivity", "flagged_uninvolved", "flagged_collateral"):
            out[f"visits{k}_{key}"] = float(v[key].mean())
    return out


def summarise(table: pd.DataFrame) -> dict:
    cols = [c for c in table.columns if c not in ("selection", "seed")]
    return {c: {"median": float(table[c].median()), "q025": float(table[c].quantile(0.025)),
                "q975": float(table[c].quantile(0.975)), "min": float(table[c].min()),
                "max": float(table[c].max())} for c in cols}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--pairs", type=int, default=12)
    ap.add_argument("--repeats", type=int, default=30)
    ap.add_argument("--seed", type=int, default=100)
    ap.add_argument("--visit-repeats", type=int, default=10)
    ap.add_argument("--visit-seed", type=int, default=20261002)
    ap.add_argument("--margin", type=float, default=0.20)
    ap.add_argument("--out", type=Path, default=Path("data/PXD004242/PXD004242_run_selection_simulation"))
    args = ap.parse_args()

    matrix = pd.read_csv(MATRIX, sep="\t", index_col=0)
    rows = read_sample_table(Path(SAMPLES), "longitudinal")

    results = []
    rotation = as_samples(select_rotation(rows))
    results.append({"selection": "rotation", "seed": "", **one_selection(matrix, rotation, args)})
    for i in range(args.draws):
        samples = as_samples(select_runs(rows, "random", None, DRAW_SEED + i))
        results.append({"selection": f"random_{i}", "seed": DRAW_SEED + i,
                        **one_selection(matrix, samples, args)})
        if (i + 1) % 20 == 0:
            print(f"selections done: {i + 1}/{args.draws}", flush=True)

    table = pd.DataFrame(results)
    rand = table[table["selection"] != "rotation"]
    rot = table[table["selection"] == "rotation"].iloc[0]
    summary = {"settings": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
               "rotation": {c: (rot[c].item() if hasattr(rot[c], "item") else rot[c])
                            for c in table.columns if c not in ("selection", "seed")},
               "random": summarise(rand),
               "random_selections_at_or_above_rotation": {
                   k: int((rand[k] >= rot[k]).sum()) for k in KEYS + ("clean_swap_suspected",)},
               "interpretation": "Medians and 2.5-97.5% ranges over random run selections describe "
                                 "variation due to run selection, not confidence intervals."}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out.with_suffix(".tsv"), sep="\t", index=False, float_format="%.6g")
    args.out.with_suffix(".json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(f"\nrotation: detection {rot['sensitivity']:.3f}, uninvolved {rot['flagged_uninvolved']:.4f}, "
          f"collateral {rot['flagged_collateral']:.3f}, clean swap calls {rot['clean_swap_suspected']}, "
          f"review {rot['clean_review']}")
    for k in KEYS + ("clean_swap_suspected", "clean_review", "proteins"):
        s = summary["random"][k]
        print(f"random {k:>24s}: median {s['median']:.4g} [{s['q025']:.4g}, {s['q975']:.4g}] "
              f"range {s['min']:.4g}-{s['max']:.4g}")
    for k in range(2, 8):
        s = summary["random"][f"visits{k}_sensitivity"]
        print(f"visits {k}: detection median {s['median']:.3f} [{s['q025']:.3f}, {s['q975']:.3f}]  "
              f"rotation {rot[f'visits{k}_sensitivity']:.3f}")
    print(args.out.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
