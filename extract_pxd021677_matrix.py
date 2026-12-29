#!/usr/bin/env python3
"""Run x protein LFQ matrix from the reanalysis of Geyer et al. (PRIDE PXD021677).

Geyer et al. (MCP 2021) reprocessed the PXD004242 raw files with MaxQuant
1.6.1.9 and deposited the protein groups as proteinGroups_NormalFASTA_LFQ.txt.
Reverse, contaminant and only-by-site groups are removed, as for PXD004242.
Columns are renamed to the PXD004242 MaxQuant run labels (for example
3A_10_1) through the raw file names, so the same sample table can be used.

    curl -O ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2020/12/PXD021677/proteinGroups_NormalFASTA_LFQ.txt
    python extract_pxd021677_matrix.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from analysis_pxd004242_layer1 import read_sample_table


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--protein-groups", type=Path,
                    default=Path("data/PXD021677/proteinGroups_NormalFASTA_LFQ.txt"))
    ap.add_argument("--samples", type=Path, default=Path("data/PXD004242/PXD004242_biological_samples.tsv"))
    ap.add_argument("--out", type=Path, default=Path("data/PXD021677/PXD021677_lfq_matrix.tsv"))
    args = ap.parse_args()

    header = pd.read_csv(args.protein_groups, sep="\t", nrows=0).columns
    lfq = [c for c in header if c.startswith("LFQ intensity ")]
    keep_cols = ["Majority protein IDs", "Only identified by site", "Reverse", "Potential contaminant"] + lfq
    pg = pd.read_csv(args.protein_groups, sep="\t", usecols=keep_cols, low_memory=False)
    bad = pg[["Only identified by site", "Reverse", "Potential contaminant"]].eq("+").any(axis=1)
    pg = pg.loc[~bad].set_index("Majority protein IDs")
    if pg.index.duplicated().any():
        raise SystemExit("duplicate protein groups")

    label_of_raw = {}
    for cohort in ("longitudinal",):
        for row in read_sample_table(args.samples, cohort):
            label_of_raw[row["raw_file"].removesuffix(".raw")] = row["run"]
    rename = {}
    for c in lfq:
        experiment = c[len("LFQ intensity "):]
        raw = "20150" + experiment if not experiment.startswith("2015") else experiment
        if raw in label_of_raw:
            rename[c] = label_of_raw[raw]
    matrix = pg[list(rename)].rename(columns=rename).T
    matrix.index.name = "run"
    missing = set(label_of_raw.values()) - set(matrix.index)
    print(f"protein groups kept {len(pg)} of {len(pg) + int(bad.sum())}; LFQ columns {len(lfq)}; "
          f"mapped to longitudinal runs {len(rename)}; longitudinal runs not found {len(missing)}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(args.out, sep="\t")
    print(args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
