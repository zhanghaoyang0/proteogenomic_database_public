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

## Data availability

- **Summary statistics.** Full pQTL summary statistics have been deposited in the
  SciLifeLab Data Repository. The record is private during peer review, when reviewers
  can reach it through the link in the manuscript, and will be made public on
  acceptance. Its DOI will be added here.
- **Results.** Protein, variant, gene and disease results can be browsed in the
  [database](https://biofindertools.med.lu.se/proteogenomic).
- **Individual-level data.** Pseudonymized BioFINDER data are available to qualified
  academic researchers on request, for the purpose of replicating the analyses reported
  in the study. Requests should be directed to bf_executive@med.lu.se. This repository
  contains no individual-level data.

## Running the code

The scripts reproduce the analyses of the study; they are not a general-purpose pipeline.

- **Order.** Run the folders from `01` to `09`, and the scripts within a folder in file
  order, with these exceptions: the annotation step of `03_pqtl_mapping` (`07_*`) runs after
  `04_finemapping`; `06_external_data` runs before the `prep_*` scripts of
  `04_finemapping`; and two scripts of `09_statistical_analysis` run early
  ([its README](code/09_statistical_analysis/)).
- **Working directory.** Run every script from the repository root.
- **Paths.** Set the data locations in [`code/lib/common.R`](code/lib/common.R),
  [`code/lib/common.sh`](code/lib/common.sh) and
  [`code/09_statistical_analysis/lib/common.R`](code/09_statistical_analysis/lib/common.R),
  which also hold the shared thresholds. Many scripts set further input paths at the top
  of the file; change these to local copies too.
- **Inputs.** `01`–`03` and `09_statistical_analysis/local/` need individual-level data
  (on request, see above). The other steps run on summary-level data. The eQTL resources
  are downloaded by the scripts in `06_external_data`; the brain pQTL and disease GWAS
  files must be obtained from their providers (Supplementary Table 20).
- **Conventions.** Positions are GRCh37. The LD reference is the 1000 Genomes Phase 3
  European panel. The MHC is chr6:25–35 Mb and the *APOE* region
  chr19:44,409,011–46,412,650.
- **Computing.** Genome-wide steps were run as Slurm array jobs; the job wrappers are not
  included.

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
