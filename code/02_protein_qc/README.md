# 02 Protein QC and assay annotation

Needs individual-level proteomics and phenotype data.

- **Protein QC and GWAS input** (`01_*`, `02_*`, `06_*`): QC per platform and panel,
  phenotype files, and covariates (age, sex, genetic principal components, mean protein
  level) for BioFINDER-2 and BioFINDER-1.
- **Assay annotation** (`03_*`, `04_*`): assays mapped to Ensembl genes, with their *cis*
  windows, and to UniProt.
- **Protein features and drug targets** (`05_*`, `07_*`): UniProt features and Open Targets
  drug records.

Shared Python functions are in `utils/`.
