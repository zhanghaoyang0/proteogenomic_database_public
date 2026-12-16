# BioFINDER Proteogenomic Database

Analysis code for the BioFINDER proteogenomic study of cerebrospinal fluid (CSF)
and plasma proteins. pQTLs were mapped in BioFINDER-2, replicated in BioFINDER-1,
fine-mapped, compared between the two fluids in the same participants, and linked
to gene expression, disease and clinical outcomes. Cohorts, external resources and
methods are described in the paper.

**Database:** https://biofindertools.med.lu.se/proteogenomic

![Study overview](figures/overview.png)

## Repository structure

| Folder | Step |
|---|---|
| [`code/01_genotype_qc`](code/01_genotype_qc/) | Genotype QC, imputation, ancestry |
| [`code/02_protein_qc`](code/02_protein_qc/) | Protein QC, covariates, assay annotation |
| [`code/03_pqtl_mapping`](code/03_pqtl_mapping/) | Protein GWAS, clumping, *cis*/*trans* class, variant annotation |
| [`code/04_finemapping`](code/04_finemapping/) | SuSiE fine-mapping, credible-set deduplication |
| [`code/05_replication`](code/05_replication/) | Replication in BioFINDER-1 |
| [`code/06_external_data`](code/06_external_data/) | Download and cleaning of external QTL and disease GWAS data |
| [`code/07_colocalization`](code/07_colocalization/) | Colocalization with eQTLs, brain pQTLs and disease GWAS |
| [`code/08_mendelian_randomization`](code/08_mendelian_randomization/) | *cis*-instrument two-sample MR |
| [`code/09_statistical_analysis`](code/09_statistical_analysis/) | Downstream analyses, figures and tables |
| [`code/lib`](code/lib/) | Shared paths, thresholds and helpers |

Each folder has a short README, and most scripts start with a header giving their purpose,
inputs and outputs.
[`docs/figures_and_tables.md`](docs/figures_and_tables.md) lists the script behind every
figure and table of the paper.

Scripts run from the repository root, in folder and file order unless a folder README says
otherwise. Data paths are set in [`code/lib`](code/lib/) and at the top of the scripts.

## Data availability

Full QTL summary statistics have been deposited in the SciLifeLab Data Repository; during
peer review they are available through the private link given in the manuscript.
Pseudonymized data from the BioFINDER study are available to qualified academic researchers
upon request, specifically for the purpose of replicating the analyses reported in this
study. Requests should be directed to bf_executive@med.lu.se.

## Software

| Use | Software |
|---|---|
| Genotype QC, association testing | PLINK 2.0 (v2.00a5.12) |
| Clumping, LD matrices | PLINK 1.9 (v1.9b_6.21) |
| Variant annotation | Ensembl VEP 107 (GRCh37 cache) |
| Summary-level analyses | R 4.4.3 with susieR 0.14.2, coloc 5.2.3, TwoSampleMR 0.7.4 |
| Individual-level analyses | R 4.5.3 with data.table 1.17.8, lme4 1.1.38, lmerTest 3.2.1, survival 3.8.6, sandwich 3.1.3, ggseg 1.6.8 |
| Drug-target records | Python 3.14.3 with pandas 3.0.3 |

[`environment.yml`](environment.yml) is the conda environment of the summary-level
analyses (`conda env create -f environment.yml`, Linux). PLINK, VEP, susieR, coloc,
TwoSampleMR and pandas are not in it and are installed separately.

## License

MIT; see [LICENSE](LICENSE).
