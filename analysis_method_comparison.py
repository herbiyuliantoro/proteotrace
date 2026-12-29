#!/usr/bin/env python3
"""ProteoTrace compared with the approach of Geyer et al. and with plain
correlation of run-centered values, on the same PXD004242 samples.

Methods (all start from the same MaxQuant protein intensities, zeros missing):
  proteotrace   default tool scoring: proteins observed in >= 99% of runs,
                log2, run-median centering, plate-median subtraction,
                per-protein scaling, Pearson correlation (Table S1, last column).
  run_centered  the same proteins, log2 and run-median centering only, Pearson
                correlation (Table S1, first column).
  run_centered_70  as run_centered, but with all proteins observed in >= 70%
                of runs and pairwise-complete correlation (at least 30
                proteins), to separate the effect of a larger panel.
  geyer_70      implementation of Geyer et al. (Mol Cell Proteomics 2021):
                Pearson correlation of run-centered log2 values of
                "individual-specific" proteins, chosen from the proteins
                observed in >= 70% of runs. A protein qualifies if its level in
                a donor differs more than 1.5-fold from the population median
                for at least a quarter of donors and its coefficient of
                variation over time is below 20%. The paper does not give the
                preprocessing or how donor levels and CVs are summarised. Used here:
                the donor mean of run-centered log2 values for the level, and
                the median over donors of the within-donor CV of log2
                intensities. With the CV of linear intensities, only one
                protein qualified, so it was not used. Proteins
                are selected with the donor labels of the same runs, as in the
                paper, which favours this method.

Analysis 1, assignment (the measure reported by Geyer et al.): the -8W
(pre-weight-loss) run of each of the 42 donors with that visit is the
reference; each of the 252 later runs of these donors is assigned to the
reference with the highest score.

Analysis 2, label exchanges: the simulation of validate_tool.py (12 reciprocal
same-plate exchanges, 30 repeats, seeds 100-129), with identical exchanges for
all methods. Geyer's protein selection is redone in every repeat with the
exchanged labels. Reported per method:
  - default rule: threshold at the 99th percentile of cross-plate
    different-donor scores, and a possible swap also needs a better donor by
    more than a margin. The margin of each method is chosen to maximise
    Youden's J on simulated exchanges in a separate tuning selection of runs
    (random seed 20270000) with separate exchange seeds (5000-5029); the true
    exchange labels of the evaluated repeats are not used.
  - detection at a common flag rate: a run is flagged (review or possible swap)
    when its score to the assigned donor is below a cut-off; the cut-off is set
    in each repeat so that 1%, 2%, 5% or 10% of runs from donors without
    exchanges are flagged, and the fraction of exchanged runs flagged is
    reported. This is an evaluation device: it uses the exchange labels to set
    the cut-off and cannot be used in practice.
  - top-1 rule (Geyer's assignment rule): a run is flagged when the donor with
    the highest median score to its runs is not the assigned donor.
  - the fraction of runs each method can assess.
Uncertainty for the timepoint-rotation selection: donor-level bootstrap
(1000 resamples) of the difference in detection from ProteoTrace. Variation
over the 200 random run selections of Table S2 is also reported.

    python analysis_method_comparison.py
"""
from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from analysis_pxd004242_assignment_sensitivity import select_rotation
from analysis_pxd004242_layer1 import read_sample_table, select_runs
from proteotrace.core import normalise, pair_table, similarity, threshold_from_pairs
from proteotrace.report import run_report
from validate_tool import plant_swaps

MATRIX = "data/PXD004242/PXD004242_protein_matrix.tsv"
SAMPLES = "data/PXD004242/PXD004242_biological_samples.tsv"
DRAW_SEED = 20260919
TUNE_SEED = 20270000
TUNE_SWAP_SEED = 5000
METHODS = ("proteotrace", "run_centered", "run_centered_70", "geyer_70")
GRID = np.round(np.arange(0.0, 0.5001, 0.005), 3)
RATES = (0.01, 0.02, 0.05, 0.10)
FOLD = np.log2(1.5)


# ------------------------------------------------------------------ scoring
def log_centered(matrix: pd.DataFrame, coverage: float) -> pd.DataFrame:
    positive = matrix.replace(0, np.nan)
    keep = positive.notna().mean(axis=0) >= coverage
    if coverage < 1:
        keep |= positive.isna().sum(axis=0) <= 1          # as proteotrace.core.normalise
    x = np.log2(positive.loc[:, keep])
    return x.subtract(x.median(axis=1), axis=0)


def geyer_proteins(x: pd.DataFrame, raw_log: pd.DataFrame, donors: np.ndarray) -> list:
    """x: run-centered log2 values; raw_log: log2 intensities of the same proteins."""
    level = x.groupby(donors).mean()                     # donors x proteins
    far = (level.sub(level.median(axis=0), axis=1).abs() > FOLD).mean(axis=0) >= 0.25
    g = raw_log.groupby(donors)
    cv = (g.std(ddof=1) / g.mean()).median(axis=0)
    return list(x.columns[far & (cv < 0.20)])


class Scorer:
    """Scores for one run selection; label-free parts are computed once."""

    def __init__(self, matrix: pd.DataFrame, samples: pd.DataFrame):
        self.runs = samples["run"].tolist()
        m = matrix.loc[self.runs]
        ann = samples.set_index("run")
        self.x99 = log_centered(m, 0.99)
        self.x70 = log_centered(m, 0.70)
        self.raw70 = np.log2(m.replace(0, np.nan).loc[:, self.x70.columns])
        self.fixed = {"proteotrace": similarity(normalise(m, ann["batch"])),
                      "run_centered": self.x99.T.corr(min_periods=30),
                      "run_centered_70": self.x70.T.corr(min_periods=30)}

    @classmethod
    def sample_means(cls, matrix: pd.DataFrame, runs: pd.DataFrame) -> "Scorer":
        """One profile per sample: values of all technical runs averaged.

        Every step that ProteoTrace or run centering applies to a run is
        applied first, to all runs, and the per-run values are then averaged
        within each sample (missing values skipped)."""
        self = cls.__new__(cls)
        m = matrix.loc[runs["run"]]
        sid = runs["sample_id"].to_numpy()
        self.runs = sorted(set(sid))
        avg = lambda x: x.groupby(sid).mean().loc[self.runs]
        self.x99 = avg(log_centered(m, 0.99))
        self.x70 = avg(log_centered(m, 0.70))
        self.raw70 = avg(np.log2(m.replace(0, np.nan).loc[:, self.x70.columns]))
        z = avg(normalise(m, runs.set_index("run")["batch"]).values)
        self.fixed = {"proteotrace": z.T.corr(min_periods=30),
                      "run_centered": self.x99.T.corr(min_periods=30),
                      "run_centered_70": self.x70.T.corr(min_periods=30)}
        return self

    def scores(self, method: str, donors: np.ndarray) -> tuple[pd.DataFrame, int]:
        if method in self.fixed:
            return self.fixed[method], None
        keep = geyer_proteins(self.x70, self.raw70, donors)
        return self.x70[keep].T.corr(min_periods=30), len(keep)


# ------------------------------------------------------------------ analysis 1
def assignment(scorer: Scorer, meta: pd.DataFrame) -> dict:
    donors = meta.loc[scorer.runs, "individual"].astype(str).to_numpy()
    time = meta.loc[scorer.runs, "sampling_time"].to_numpy()
    ref = np.where(time == "-8W")[0]
    ref_donor = donors[ref]
    query = np.where(np.isin(donors, ref_donor) & (time != "-8W"))[0]
    out = {}
    for method in METHODS:
        s, n_prot = scorer.scores(method, donors)
        v = s.to_numpy(dtype=float)[np.ix_(query, ref)]
        ok = np.isfinite(v).any(axis=1)
        best = np.where(ok, np.nanargmax(np.where(np.isfinite(v), v, -np.inf), axis=1), -1)
        correct = ok & (ref_donor[best] == donors[query])
        out[method] = {"correct": int(correct.sum()), "queries": int(len(query)),
                       "unscored": int((~ok).sum())}
        if method.startswith("geyer"):
            out[method]["proteins"] = n_prot
    return out


# ------------------------------------------------------------------ analysis 2
def classify(report: pd.DataFrame, true_donor: pd.Series, swapped: list) -> pd.DataFrame:
    r = report.set_index("run").loc[true_donor.index]
    involved = set(true_donor.loc[swapped])
    group = np.where(r.index.isin(swapped), "exchanged",
                     np.where(true_donor.isin(involved), "collateral", "uninvolved"))
    return pd.DataFrame({"run": r.index, "true_donor": true_donor.to_numpy(), "group": group,
                         "assessable": r["verdict"].isin(["ok", "review", "swap_suspected"]).to_numpy(),
                         "own": r["score_to_claimed_donor"].to_numpy(dtype=float),
                         "best": r["score_to_best_other"].to_numpy(dtype=float)})


def top1_flags(scores: pd.DataFrame, labels: np.ndarray) -> np.ndarray:
    v = scores.to_numpy(dtype=float).copy()
    np.fill_diagonal(v, np.nan)
    uniq = np.unique(labels)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # all-missing donor columns
        med = np.column_stack([np.nanmedian(v[:, labels == d], axis=1) for d in uniq])
    med = np.where(np.isfinite(med), med, -np.inf)
    return uniq[np.argmax(med, axis=1)] != labels


def one_repeat(scorer: Scorer, samples: pd.DataFrame, seed: int, pairs: int) -> list[dict]:
    planted, swapped = plant_swaps(samples, pairs, np.random.default_rng(seed))
    ann = planted.set_index("run")
    labels = ann.loc[scorer.runs, "donor"].to_numpy()
    true_donor = samples.set_index("run").loc[scorer.runs, "donor"]
    rows = []
    for method in METHODS:
        s, _ = scorer.scores(method, labels)
        cross = ann["batch"].nunique() > 1          # one batch: the CLI's single-batch path
        pt = pair_table(s, ann["donor"], ann["batch"])
        match, rival = threshold_from_pairs(pt, 0.99, cross_batch_only=cross)
        rep = run_report(s, ann["donor"], ann["batch"], match, 0.0, cross_batch_only=cross,
                         rival_threshold=rival)
        c = classify(rep, true_donor, swapped)
        c["method"], c["seed"] = method, seed
        c["threshold"], c["rival"] = match, rival
        c["top1_flag"] = top1_flags(s, labels)
        rows.append(c)
    return rows


def swap_calls(c: pd.DataFrame, margin: float) -> np.ndarray:
    return (c["own"] < c["threshold"]) & (c["best"] >= c["rival"]) & (c["best"] > c["own"] + margin)


def j_by_margin(records: pd.DataFrame) -> pd.Series:
    out = {}
    for m in GRID:
        a = records[records["assessable"]]
        flag = swap_calls(a, m)
        det = flag[a["group"] == "exchanged"].groupby(a["seed"]).mean().mean()
        fp = flag[a["group"] != "exchanged"].groupby(a["seed"]).mean().mean()
        out[m] = det - fp
    return pd.Series(out)


def summarise(records: pd.DataFrame, margin: float) -> dict:
    a = records[records["assessable"]]
    g = a.groupby("seed")
    res = {"assessable": float(records["assessable"].mean()), "margin": float(margin)}
    flag = swap_calls(a, margin)
    flagged_any = a["own"] < a["threshold"]
    for name, f in (("swap", flag), ("review_or_swap", flagged_any), ("top1", a["top1_flag"])):
        for grp in ("exchanged", "uninvolved", "collateral"):
            res[f"{name}_{grp}"] = float(f[a["group"] == grp].groupby(a["seed"][a["group"] == grp]).mean().mean())
    for rate in RATES:
        dets = []
        for _, block in g:
            cut = np.quantile(block.loc[block["group"] == "uninvolved", "own"], rate)
            dets.append(float((block.loc[block["group"] == "exchanged", "own"] < cut).mean()))
        res[f"detection_at_{rate:.2f}"] = float(np.mean(dets))
    return res


def donor_bootstrap(records: pd.DataFrame, margins: dict, n_boot: int, seed: int = 0) -> dict:
    """Donor-level bootstrap of detection differences (method minus ProteoTrace)."""
    a = records[records["assessable"] & (records["group"] == "exchanged")].copy()
    a["swap"] = swap_calls(a, 0.0)
    for m, mg in margins.items():
        sel = a["method"] == m
        a.loc[sel, "swap"] = swap_calls(a[sel], mg)
    cut = {}
    for (m, s), block in records[records["assessable"] & (records["group"] == "uninvolved")].groupby(["method", "seed"]):
        cut[(m, s)] = np.quantile(block["own"], 0.05)
    a["at05"] = [o < cut[(m, s)] for o, m, s in zip(a["own"], a["method"], a["seed"])]
    wide = a.pivot_table(index=["seed", "run", "true_donor"], columns="method",
                         values=["swap", "at05", "top1_flag"], aggfunc="first").astype(float)
    wide = wide.dropna()                   # exchanged runs assessable by every method
    donors = wide.index.get_level_values("true_donor").to_numpy()
    uniq = np.unique(donors)
    idx = {d: np.where(donors == d)[0] for d in uniq}
    rng = np.random.default_rng(seed)
    out = {}
    for stat in ("swap", "at05", "top1_flag"):
        for m in METHODS[1:]:
            diff = (wide[(stat, m)] - wide[(stat, "proteotrace")]).to_numpy()
            boots = []
            for _ in range(n_boot):
                take = np.concatenate([idx[d] for d in rng.choice(uniq, len(uniq), replace=True)])
                boots.append(diff[take].mean())
            out[f"{stat}_{m}_minus_proteotrace"] = {"estimate": float(diff.mean()),
                                                     "ci95": [float(np.quantile(boots, 0.025)),
                                                              float(np.quantile(boots, 0.975))]}
    out["exchanged_runs_assessable_by_all"] = int(len(wide))
    out["exchanged_runs_total"] = int(records.loc[records["group"] == "exchanged"]
                                      .drop_duplicates(["seed", "run"]).shape[0])
    return out


def as_samples(meta: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({"run": meta.index.to_numpy(), "donor": meta["individual"].astype(str).to_numpy(),
                         "batch": meta["plate"].to_numpy()}).reset_index(drop=True)


def sample_level(matrix: pd.DataFrame, rows: list, args) -> int:
    """All technical runs of a sample averaged; a label exchange moves every run of
    the sample. With averaging over plates there is no batch, so the single-batch
    path of the tool is used and exchanges are drawn among all samples."""
    runs = pd.DataFrame(rows)[["run", "sample_id", "individual", "sampling_time", "plate"]]
    runs = runs[runs["run"].isin(matrix.index)].rename(columns={"plate": "batch"})
    sc = Scorer.sample_means(matrix, runs)
    meta = runs.drop_duplicates("sample_id").set_index("sample_id").loc[sc.runs]
    samples = pd.DataFrame({"run": sc.runs, "donor": meta["individual"].astype(str).to_numpy(),
                            "batch": "single_batch"})
    asg = assignment(sc, meta)
    tune_rec = pd.concat(ignore_index=True, objs=[c for r in range(args.repeats)
                         for c in one_repeat(sc, samples, TUNE_SWAP_SEED + r, args.pairs)])
    margins = {m: float(j_by_margin(tune_rec[tune_rec["method"] == m]).idxmax()) for m in METHODS}
    rec = pd.concat(ignore_index=True, objs=[c for r in range(args.repeats)
                    for c in one_repeat(sc, samples, args.seed + r, args.pairs)])
    result = {"settings": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
              "samples": len(sc.runs), "margins_from_separate_exchange_draws": margins,
              "assignment": asg,
              "simulation": {m: summarise(rec[rec["method"] == m], margins[m]) for m in METHODS},
              "bootstrap": donor_bootstrap(rec, margins, args.n_boot)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--pairs", type=int, default=12)
    ap.add_argument("--repeats", type=int, default=30)
    ap.add_argument("--seed", type=int, default=100)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--matrix", type=Path, default=Path(MATRIX),
                    help="run x protein matrix: the deposited MaxQuant intensities (default) or "
                         "the LFQ matrix of the Geyer et al. reanalysis (extract_pxd021677_matrix.py)")
    ap.add_argument("--level", choices=["run", "sample"], default="run",
                    help="run: one technical run per sample; sample: all technical runs averaged")
    ap.add_argument("--out", type=Path, default=Path("data/PXD004242/PXD004242_method_comparison"))
    args = ap.parse_args()

    matrix = pd.read_csv(args.matrix, sep="\t", index_col=0)
    rows = read_sample_table(Path(SAMPLES), "longitudinal")
    if args.level == "sample":
        return sample_level(matrix, rows, args)

    # margins chosen on a separate run selection with separate exchange draws
    tune_meta = select_runs(rows, "random", None, TUNE_SEED)
    tune = as_samples(tune_meta)
    ts = Scorer(matrix, tune)
    tune_rec = pd.concat(ignore_index=True, objs=[c for r in range(args.repeats)
                          for c in one_repeat(ts, tune, TUNE_SWAP_SEED + r, args.pairs)])
    margins, tuning = {}, {}
    for m in METHODS:
        j = j_by_margin(tune_rec[tune_rec["method"] == m])
        margins[m] = float(j.idxmax())
        tuning[m] = {"selected_margin": margins[m], "J_at_selected": float(j.max()),
                     "J_at_0.20": float(j.loc[0.2])}
    print("margins chosen on the tuning selection:", margins, flush=True)

    result = {"settings": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
              "margin_grid": [float(g) for g in GRID], "tuning": tuning, "selections": {}}
    per_sel = []
    selections = [("rotation", select_rotation(rows))] + \
                 [(f"random_{i}", select_runs(rows, "random", None, DRAW_SEED + i)) for i in range(args.draws)]
    for name, meta in selections:
        samples = as_samples(meta)
        sc = Scorer(matrix, samples)
        asg = assignment(sc, meta)
        rec = pd.concat(ignore_index=True, objs=[c for r in range(args.repeats)
                         for c in one_repeat(sc, samples, args.seed + r, args.pairs)])
        row = {"selection": name}
        for m in METHODS:
            s = summarise(rec[rec["method"] == m], margins[m])
            row.update({f"{m}__{k}": v for k, v in s.items()})
            row[f"{m}__assigned_correct"] = asg[m]["correct"]
            if "proteins" in asg[m]:
                row[f"{m}__proteins"] = asg[m]["proteins"]
        row["queries"] = asg["proteotrace"]["queries"]
        per_sel.append(row)
        if name == "rotation":
            result["rotation"] = {"assignment": asg,
                                  "simulation": {m: summarise(rec[rec["method"] == m], margins[m])
                                                 for m in METHODS},
                                  "bootstrap": donor_bootstrap(rec, margins, args.n_boot)}
            print(json.dumps(result["rotation"], indent=1), flush=True)
        elif int(name.split("_")[1]) % 20 == 19:
            print(f"{name} done", flush=True)

    table = pd.DataFrame(per_sel)
    rand = table[table["selection"] != "rotation"]
    result["random"] = {c: {"median": float(rand[c].median()), "q025": float(rand[c].quantile(0.025)),
                            "q975": float(rand[c].quantile(0.975))}
                        for c in table.columns if c != "selection"}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out.with_suffix(".tsv"), sep="\t", index=False, float_format="%.6g")
    args.out.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for m in METHODS:
        r = result["random"]
        print(f"{m:>13s} assigned {r[f'{m}__assigned_correct']['median']:.0f}/252 "
              f"swap-det {r[f'{m}__swap_exchanged']['median']:.3f} "
              f"swap-uninv {r[f'{m}__swap_uninvolved']['median']:.4f} "
              f"det@5% {r[f'{m}__detection_at_0.05']['median']:.3f} "
              f"top1 det {r[f'{m}__top1_exchanged']['median']:.3f} uninv {r[f'{m}__top1_uninvolved']['median']:.4f}")
    print(args.out.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
