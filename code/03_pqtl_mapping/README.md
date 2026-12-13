# 03 pQTL mapping

This step runs a GWAS of each protein in each fluid with PLINK 2, harmonizes the
summary statistics and LD-clumps the genome-wide significant variants. Each lead is
then classed as *cis* or *trans* and annotated with Ensembl VEP. The GWAS needs
individual-level data; everything after it runs on summary statistics.

| Script | Role |
|---|---|
| [`01_gwas_protein.sh`](01_gwas_protein.sh) | Protein GWAS with PLINK 2 |
| [`02_clean_sumstats.R`](02_clean_sumstats.R) | Harmonized summary statistics |
| [`03_bf1_sumstats_qc.R`](03_bf1_sumstats_qc.R) | Completeness of the BioFINDER-1 summary statistics |
| [`04_clump_input.sh`](04_clump_input.sh) | Genome-wide significant variants for clumping |
| [`05_clump.sh`](05_clump.sh) | LD clumping; one lead kept in the MHC |
| [`06_collect_pqtl.R`](06_collect_pqtl.R) | Lead pQTLs, *cis*/*trans* class |
| [`07_annotation.R`](07_annotation.R), [`07_annotation_vep.sh`](07_annotation_vep.sh) | Ensembl VEP annotation of clump leads and credible-set variants (the `.sh` runs VEP between the two passes of the `.R`) |

Related scripts in other folders:
[`00b_gwas_qc.R`](../09_statistical_analysis/00b_gwas_qc.R) reports GWAS sample size
and genomic inflation per assay,
[`lib/cs_signals.R`](../09_statistical_analysis/lib/cs_signals.R) applies the
study-wide *trans* threshold, and [`mhc.R`](../lib/mhc.R) and
[`gwas_functions.R`](../lib/gwas_functions.R) hold the MHC rule and the
summary-statistics harmonization.
