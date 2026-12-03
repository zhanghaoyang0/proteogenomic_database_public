# 02 Protein QC and assay annotation

This step runs QC on the CSF and plasma protein measurements per platform and panel,
and writes the GWAS phenotype and covariate files. It also maps every assay to
Ensembl genes (*cis* windows) and UniProt, and derives the protein features and
drug-target annotation used downstream. Needs individual-level proteomics.

| Script | Role |
|---|---|
| [`01_process_protein.py`](01_process_protein.py) | Protein QC per platform and panel; GWAS phenotype files |
| [`02_process_covar.py`](02_process_covar.py) | Age, sex, genetic principal components, mean protein level per panel |
| [`03_annot_ensg.R`](03_annot_ensg.R) | Assay to Ensembl gene; *cis* windows |
| [`04_annot_uniprot.py`](04_annot_uniprot.py) | Assay to UniProt |
| [`05_uniprot_features.py`](05_uniprot_features.py) | Protein features from UniProt (signal peptide, glycosylation, secreted, …) |
| [`06_prepare_bf1_pqtl.py`](06_prepare_bf1_pqtl.py) | BioFINDER-1 panels for the replication GWAS |
| [`07_drug_targets.py`](07_drug_targets.py) | Drug-target annotation from Open Targets |
| [`utils/process_data.py`](utils/process_data.py) | Shared protein-processing functions (detection filter, mean protein level) |
| [`utils/qc_report.py`](utils/qc_report.py) | QC summary per cohort, platform and panel |

Related scripts in other folders:
[`00_dedup_assays.R`](../09_statistical_analysis/00_dedup_assays.R) keeps one assay per
protein and fluid,
[`local/00c_sample_counts.R`](../09_statistical_analysis/local/00c_sample_counts.R)
counts participants per cohort and fluid, and
[`cis_windows.R`](../lib/cis_windows.R) reads the *cis* windows.
