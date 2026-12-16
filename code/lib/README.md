# lib: shared code

Constants and helpers used across steps.

- **Paths and thresholds** (`common.R`, `common.sh`): data locations, genome-wide *P*,
  fine-mapping window and PP4 cut-off, with the same values for R and bash. Change the paths
  to local copies before running.
- **Region definitions** (`mhc*`, `cis_windows.R`): the MHC (chr6:25–35 Mb, GRCh37) and the
  *cis* window of each assay (gene ± 500 kb).
- **Data access** (`gwas_functions.R`, `ids.R`, `dosages.R`, `bf_pheno.R`):
  summary-statistics harmonization, sample identifiers, variant dosages and phenotype
  columns.
- **Plotting** (`locus_plot*`, `coloc_panel_titles.R`): locus plots.
