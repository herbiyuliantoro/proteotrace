# ProteoTrace

ProteoTrace checks whether repeat samples in a longitudinal plasma proteomics
study agree with the donors they are assigned to. It compares protein abundance
profiles between runs and flags runs that do not match their assigned donor.
A flag is a reason to investigate; it does not identify the source of a sample.

[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Figure build](https://github.com/herbiyuliantoro/proteotrace/actions/workflows/figures.yml/badge.svg)](https://github.com/herbiyuliantoro/proteotrace/actions/workflows/figures.yml)

## Method

The input is a protein abundance table (runs in rows, proteins in columns) and a
sample table with the run, donor and, when available, batch of each run.

1. Retain proteins measured in at least 99% of runs, and proteins missing from
   only one run.
2. Log2-transform the abundances and subtract each run's median.
3. Subtract each protein's median within its batch.
4. Scale each protein to zero mean and unit variance across the runs of the
   data set.
5. Compare two runs by Pearson correlation over the proteins measured in both
   (at least 30 shared proteins).

Donor labels are not used in these steps. They are used afterwards to set a
score threshold within the data set (the 99th percentile of different-donor
scores) and to compare each run with its assigned donor.

## Results

Separation of same-donor and unrelated-donor pairs (AUC / sensitivity at 99%
pairwise specificity) for each processing step. PXD004242 values are medians
across 200 random selections of one technical run per sample.

| Data set | Run-centred only | Protein scaling only | Batch subtraction only | Both steps |
|:--|--:|--:|--:|--:|
| PXD001064 | 0.784 / 0.12 | 0.933 / 0.41 | 0.883 / 0.23 | **0.971 / 0.69** |
| PXD004242 | 0.844 / 0.28 | 0.958 / 0.59 | 0.944 / 0.52 | **0.967 / 0.66** |

Main results with the default settings. Brackets show 95% donor-cluster
bootstrap confidence intervals.

| Data set | Study | Platform / processing | Runs | AUC | Sensitivity at 99% specificity |
|:--|:--|:--|--:|--:|--:|
| PXD001064 | Twin plasma | TripleTOF 5600, DIA / OpenSWATH | 231 | 0.971 [0.942, 0.989] | 0.69 [0.51, 0.84] |
| PXD004242 | Weight-loss plasma | Q Exactive HF, DDA / MaxQuant | 300 | 0.967 [0.939, 0.984] | 0.66 [0.54, 0.77] |
| PXD062541 | Epicatechin supplementation | Orbitrap Exploris 480, DIA / DIA-NN | 56 | 0.892 [0.792, 0.956] | 0.25 [0.07, 0.63] |

PXD062541 was analysed with the default settings, which were fixed before this
data set was examined. It has no batch labels, a median of 44% missing values
per run, and 133 proteins passing the default coverage filter.

In simulated reciprocal label exchanges, the default settings flagged 69.8% of
exchanged runs in PXD001064 and 97.6% in PXD004242, and 3.8% and 1.8% of
assessable runs from donors without exchanges. These PXD004242 values use the
timepoint-rotation run selection; across 200 random run selections, the medians
were 96.3% detection and 3.6% false flags.

## Limitations

- Monozygotic twins overlap with repeat samples of the same donor. At the 99%
  threshold, 46.3% of MZ pairs and 24.6% of DZ pairs reached the cutoff,
  compared with 1.0% of unrelated pairs (PXD001064).
- With several batches, runs are compared with runs from other batches. A donor
  whose runs are all in one batch has no reference run and receives no verdict.
- Batch medians are estimated from the data being checked and may be unstable
  in batches with fewer than five runs.
- Detection was evaluated with simulated label exchanges. The data sets contain
  no documented sample swaps, and samples from people outside a study were not
  tested.
- All three data sets are plasma studies. Performance in other sample types has
  not been tested.

## Installation and use

ProteoTrace requires Python 3.10 or newer.

```sh
git clone https://github.com/herbiyuliantoro/proteotrace.git
cd proteotrace
python -m pip install -e .
```

Run the included PXD001064 example:

```sh
proteotrace check \
  --matrix data/PXD001064_protein_matrix.tsv \
  --samples examples/PXD001064_samples.tsv \
  --out qc/
```

The command writes `run_report.tsv`, `pair_scores.tsv` and `summary.json` to
`qc/`. The [tutorial](docs/TUTORIAL.md) describes the input formats, verdicts,
settings and output files.

## Reproducing the figures and tables

Install the analysis dependencies, then run the plotting scripts:

```sh
python -m pip install -r requirements.txt
for file in plot_fig*.py; do python "$file"; done
```

The plotting scripts read only files tracked in this repository. Rerunning the
analyses for PXD004242 and PXD062541 requires the source exports described in
[`data/README.md`](data/README.md).

| Figure or table | Analysis script | Plotting script |
|:--|:--|:--|
| Figure 1 | `figure_data.py` | `plot_fig1_design.py` |
| Figures 2 and 4 | `analysis_primary_estimand.py`, `export_pxd004242_pairs.py` | `plot_fig2_batch_correction.py`, `plot_fig4_ceiling.py` |
| Figure 3 | `analysis_mz_dz_ladder.py` | `plot_fig3_relatedness.py` |
| Figure 5, Tables 1, S1 and S2 | `analysis_primary_estimand.py`, `analysis_pxd004242_assignment_sensitivity.py` | `plot_fig5_transfer.py` |
| Figure 6A | `analysis_primary_estimand.py` | `plot_fig6_qc_use.py` |
| Figure 6B, Table S5 | `analysis_tool_visit_curve.py` | `plot_fig6_qc_use.py` |
| Tables S3 and S4 | `validate_tool.py` | |
| Table S8 | `analysis_panel_size.py` | |
| Table S9, margin checks | `analysis_margin_sweep.py` | |
| Table S10 | `analysis_run_selection.py` | |
| Table S11 | `analysis_possible_swaps.py` | |
| Table S12 | `extract_pxd021677_matrix.py`, `analysis_method_comparison.py` | |
| Figure S1, Table S6 | `analysis_pxd062541.py` | `plot_figS1_pxd062541.py` |
| Figure S2, Table S7 | `analysis_individuality.py` | `plot_figS2_individuality.py` |
| Figure S3, Table S7 | `extract_peptide_ratios.py`, `analysis_genotype_peptides.py` | `plot_figS3_peptides.py` |
| Checks of the processing fit and threshold transfer (Supplementary Methods) | `checks/` | |
| Validation of AUC, ICC and weighted correlation against scikit-learn and statsmodels | `checks/validate_statistics.py` | |

The protein-weighting and peptide analyses followed the plan in
[`docs/EXTENSION_PLAN.md`](docs/EXTENSION_PLAN.md), which was committed before
their results were computed.

## Repository layout

| Path | Contents |
|:--|:--|
| `proteotrace/` | Python package and command-line interface |
| `examples/` | Sample tables for the three data sets |
| `data/` | Protein matrices, sample metadata and analysis results |
| `analysis_*.py`, `extract_*.py`, `export_*.py`, `validate_tool.py` | Analyses reported in the paper |
| `plot_*.py`, `figure_data.py`, `proteotrace_style.py` | Figure code |
| `checks/` | Checks of the processing fit, threshold transfer and statistical routines |
| `figures/` | Main and supplementary figures (PDF and PNG) |
| `docs/` | Tutorial and the extension analysis plan |

The code version that accompanied the submitted manuscript is tagged
`submitted-2026-10`.

## Data and citation

The data are public in PRIDE under accessions
[PXD001064](https://www.ebi.ac.uk/pride/archive/projects/PXD001064),
[PXD004242](https://www.ebi.ac.uk/pride/archive/projects/PXD004242) and
[PXD062541](https://www.ebi.ac.uk/pride/archive/projects/PXD062541).
No new data were collected. Derived tables keep the terms of their source
depositions; the software is released under the MIT license. To cite the
software, use [`CITATION.cff`](CITATION.cff).
