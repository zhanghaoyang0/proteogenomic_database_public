# 01 Genotype QC and imputation

Each cohort runs through the same pipeline separately. It starts from the raw array
calls and runs pre-imputation QC, imputation on the TOPMed Imputation Server (TOPMed
r3), liftover to GRCh37, harmonization with the 1000 Genomes European panel,
post-imputation sample QC and an ancestry check. Needs individual-level genotypes.

| Script | Role |
|---|---|
| [`00_ref_1kg_eur_hg38.sh`](00_ref_1kg_eur_hg38.sh) | 1000 Genomes Phase 3 European reference (hg38) |
| [`00_ref_highld_hg38.sh`](00_ref_highld_hg38.sh) | High-LD exclusion regions lifted to hg38 |
| [`01_preimpute_qc_bf1.sh`](01_preimpute_qc_bf1.sh), [`01_preimpute_qc_bf2.sh`](01_preimpute_qc_bf2.sh) | Pre-imputation QC and VCFs for the TOPMed Imputation Server |
| [`02_extract_sample_ids.py`](02_extract_sample_ids.py) | Participant identifiers from the phenotype export |
| [`03_make_genetic_key.R`](03_make_genetic_key.R) | Participant ID to genotype sample ID |
| [`04_vcf_import.sh`](04_vcf_import.sh) | Import of the imputed VCFs, INFO and MAF filter |
| [`05_array_sex_check.sh`](05_array_sex_check.sh) | Genetic versus recorded sex |
| [`06_qc_harmonize_1kg.sh`](06_qc_harmonize_1kg.sh) | Post-imputation QC, liftover, harmonization with 1000 Genomes |
| [`07_ancestry_pca.sh`](07_ancestry_pca.sh) | Principal components and ancestry projection |
| [`lib/qc_common.sh`](lib/qc_common.sh) | Shared QC functions |
| [`lib/qc_hg19.sh`](lib/qc_hg19.sh), [`lib/qc_hg38.sh`](lib/qc_hg38.sh) | Pre-imputation QC for arrays called on hg19 (BioFINDER-1) and hg38 (BioFINDER-2) |
