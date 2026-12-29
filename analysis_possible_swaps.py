#!/usr/bin/env python3
"""The possible-swap calls with the deposited labels unchanged (Table S4).

For each data set the tool is run with its default settings, as in Table S4,
and every run with a possible-swap verdict is listed with its scores and the
available sample information: visit and twin pair (PXD001064), sampling time
and technical replicate (PXD004242), and visit (PXD062541).

    python analysis_possible_swaps.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import analysis_pxd062541 as P62
from analysis_pxd004242_assignment_sensitivity import select_rotation
from analysis_pxd004242_layer1 import read_sample_table
from proteotrace.core import normalise, similarity
from proteotrace.io import read_matrix
from validate_tool import verdicts

COLUMNS = ["data_set", "run", "claimed_donor", "batch", "n_reference_runs", "score_to_claimed_donor",
           "best_other_donor", "score_to_best_other", "margin", "note"]


def pxd001064() -> pd.DataFrame:
    matrix = pd.read_csv("data/PXD001064_protein_matrix.tsv", sep="\t", index_col=0)
    samples = pd.read_csv("examples/PXD001064_samples.tsv", sep="\t", dtype=str)
    samples = samples[samples["run"].isin(matrix.index)].reset_index(drop=True)
    scores = similarity(normalise(matrix.loc[samples["run"]], samples.set_index("run")["batch"]))
    rep = verdicts(scores, samples, 0.20, 0.99).reset_index()
    info = pd.read_csv("data/PXD001064_sample_info.txt", sep="\t", dtype=str)
    info.columns = ["run", "twin", "visit", "zygosity"]
    info["run"] = info["run"].str.strip()
    visit = dict(zip(info["run"], info["visit"]))
    zyg = dict(zip(info["twin"], info["zygosity"]))
    pair = lambda d: str(d).rsplit("-", 1)[0]
    notes = []
    for _, r in rep.iterrows():
        rel = "co-twin" if pair(r["best_other_donor"]) == pair(r["claimed_donor"]) else "unrelated"
        notes.append(f"visit {visit.get(r['run'], '?')}; claimed donor {zyg.get(r['claimed_donor'], '?')} twin; "
                     f"best other donor is {rel}")
    rep["note"] = notes
    return rep


def pxd004242() -> pd.DataFrame:
    matrix = pd.read_csv("data/PXD004242/PXD004242_protein_matrix.tsv", sep="\t", index_col=0)
    samples = pd.read_csv("examples/PXD004242_samples.tsv", sep="\t", dtype=str)
    scores = similarity(normalise(matrix.loc[samples["run"]], samples.set_index("run")["batch"]))
    rep = verdicts(scores, samples, 0.20, 0.99).reset_index()
    meta = select_rotation(read_sample_table(Path("data/PXD004242/PXD004242_biological_samples.tsv"),
                                             "longitudinal"))
    rep["note"] = [f"sample {meta.at[r, 'sample_id']}; time {meta.at[r, 'sampling_time']}; "
                   f"technical replicate {meta.at[r, 'technical_replicate']}" for r in rep["run"]]
    return rep


def pxd062541() -> pd.DataFrame:
    matrix, _ = read_matrix(Path("data/PXD062541_report.tsv"))
    samples = P62.samples_table(matrix.index, Path("data/PXD062541.sdrf.tsv"))
    matrix = matrix.loc[samples["run"]]
    scores = similarity(normalise(matrix, samples.set_index("run")["batch"]))
    rep = P62.verdicts(scores, samples).reset_index()
    visit = dict(zip(samples["run"], samples["visit"]))
    rep["note"] = [f"visit {visit[r]}" for r in rep["run"]]
    return rep


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("data/possible_swap_calls.tsv"))
    args = ap.parse_args()
    tables = []
    for name, fn in (("PXD001064", pxd001064), ("PXD004242", pxd004242), ("PXD062541", pxd062541)):
        rep = fn()
        counts = rep["verdict"].value_counts().to_dict()
        print(name, counts)
        calls = rep[rep["verdict"] == "swap_suspected"].copy()
        calls["data_set"] = name
        tables.append(calls[COLUMNS])
    out = pd.concat(tables, ignore_index=True)
    out.to_csv(args.out, sep="\t", index=False, float_format="%.3f")
    with pd.option_context("display.width", 250, "display.max_colwidth", 90):
        print(out.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
