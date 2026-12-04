# lib: shared code

Constants and helpers used across steps. Shared data locations and thresholds are set
in `common.R` and `common.sh`; change the paths to local copies before running.

| File | Role |
|---|---|
| [`common.R`](common.R), [`common.sh`](common.sh) | Paths and thresholds (genome-wide *P*, fine-mapping window, PP4 cut-off), the same values for R and bash |
| [`mhc.R`](mhc.R), [`mhc_hg19.range`](mhc_hg19.range) | MHC definition (chr6:25–35 Mb, GRCh37), read by R and by the bash clumping step |
| [`cis_windows.R`](cis_windows.R) | *cis* windows per assay (gene ± 500 kb, one per subunit gene) |
| [`gwas_functions.R`](gwas_functions.R) | Summary-statistics harmonization to reference alleles |
| [`ids.R`](ids.R) | Sample-identifier matching and the value transform used by the GWAS |
| [`dosages.R`](dosages.R) | Lead-variant dosages from the imputed genotypes, for the individual-level scripts |
| [`locus_plot.R`](locus_plot.R), [`locus_plot_spec.json`](locus_plot_spec.json) | Locus plots (regional, PIP, colocalization) |
| [`coloc_panel_titles.R`](coloc_panel_titles.R) | Panel titles of colocalization locus plots |
