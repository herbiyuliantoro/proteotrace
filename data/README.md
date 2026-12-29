# Data

This folder contains sample metadata, derived protein matrices and the results
written by the analysis scripts. Large source exports are not tracked and must
be downloaded from PRIDE to rerun some analyses.

## Source files to download

| File | Size | Source |
|---|---|---|
| `PXD004242/MaxQuant_Output.zip` | 109 MB | `https://ftp.pride.ebi.ac.uk/pride/data/archive/2016/12/PXD004242/MaxQuant_Output.zip` |
| `PXD062541_report.tsv` | 106 MB | `https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/01/PXD062541/report.tsv` |
| `PXD001064/OpenSWATHResult_feature_alignment_requant.tsv` | | OpenSWATH feature table from the PXD001064 PRIDE record (peptide analyses only) |
| `PXD021677/proteinGroups_NormalFASTA_LFQ.txt` | 211 MB | `https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/12/PXD021677/proteinGroups_NormalFASTA_LFQ.txt` (method comparison only) |

```sh
curl -L -o data/PXD004242/MaxQuant_Output.zip \
  https://ftp.pride.ebi.ac.uk/pride/data/archive/2016/12/PXD004242/MaxQuant_Output.zip
python extract_pxd004242_matrix.py \
  --zip data/PXD004242/MaxQuant_Output.zip \
  --out data/PXD004242/PXD004242_protein_matrix.tsv
curl -L -o data/PXD062541_report.tsv \
  https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/01/PXD062541/report.tsv
```

The PXD062541 report is a DIA-NN export written with decimal commas
(`7,04E+12`), which the ProteoTrace reader converts. The copy used for the
paper has SHA-256 `88cd291cb2472635c97644191608fc73f1b6f3562fb5924d92e7e2b883832f25`.

## Tracked files

| File | Contents | Written by |
|---|---|---|
| `PXD001064_protein_matrix.tsv`, `PXD004242/PXD004242_protein_matrix.tsv` | Protein matrices used by the figures | `extract_pxd004242_matrix.py` (PXD004242) |
| `PXD001064_sample_info.txt`, `PXD004242/PXD004242_biological_samples.tsv`, `*sdrf.tsv`, `PXD004242/PXD004242_file_manifest.tsv`, `PXD062541_sample_metadata.txt` | Sample and run annotation | |
| `PXD001064_primary.json`, `PXD004242/PXD004242_primary_random200.{json,tsv}` | Main pair comparison, processing-step comparison, 200 PXD004242 run selections and bootstrap CIs | `analysis_primary_estimand.py` |
| `PXD004242/PXD004242_primary_pairs_median.tsv` | Pair scores for the representative PXD004242 run selection | `export_pxd004242_pairs.py` |
| `PXD004242/PXD004242_rotation_restricted.{json,tsv}` | Timepoint-rotation run selection (Table S2) | `analysis_pxd004242_assignment_sensitivity.py --mode rotation` |
| `PXD062541_primary.json`, `PXD062541_pairs.tsv` | Third data set and protein-coverage analysis | `analysis_pxd062541.py` |
| `tool_validation.json` | Simulated label exchanges and verdicts with unchanged labels | `validate_tool.py` |
| `PXD004242/PXD004242_tool_visit_curve.json` | Detection by visits per donor | `analysis_tool_visit_curve.py` |
| `extension_individuality.json` | Protein weighting | `analysis_individuality.py` |
| `extension_peptides.json`, `peptides/` | Peptide ratios and peptide scores | `extract_peptide_ratios.py`, `analysis_genotype_peptides.py` |
| `PXD004242/PXD004242_run_selection_simulation.{json,tsv}` | Label-exchange simulations over 200 random run selections | `analysis_run_selection.py` |
| `possible_swap_calls.tsv` | Possible-swap calls with the deposited labels unchanged | `analysis_possible_swaps.py` |
| `PXD021677/PXD021677_lfq_matrix.tsv`, `PXD021677/parameters.txt`, `PXD021677/*sdrf*` | LFQ matrix of the Geyer et al. reanalysis, mapped to PXD004242 run labels | `extract_pxd021677_matrix.py` |
| `PXD004242/PXD004242_method_comparison_{run,sample}.*`, `PXD021677/PXD021677_method_comparison_{run,sample}.*` | ProteoTrace, plain correlation and the Geyer et al. approach | `analysis_method_comparison.py` |

## Sources

PXD001064 (Liu et al., twin plasma, DIA/OpenSWATH), PXD004242 (Geyer et al.,
weight-loss plasma, DDA/MaxQuant), PXD021677 (Geyer et al., reanalysis of
PXD004242, MaxQuant LFQ) and PXD062541 (Sousa-Filho et al.,
epicatechin supplementation, DIA/DIA-NN) are public PRIDE data sets. No new
data were generated. Derived tables keep the terms of their source
depositions.
