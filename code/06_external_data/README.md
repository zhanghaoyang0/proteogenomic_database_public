# 06 External data

These scripts download and clean the external QTL and disease GWAS resources that
enter colocalization and Mendelian randomization. Run them before the `prep_*`
scripts in [`04_finemapping`](../04_finemapping/).

| Script | Role |
|---|---|
| [`gtex_download.sh`](gtex_download.sh), [`gtex_clean.R`](gtex_clean.R), [`gtex_collect_info.R`](gtex_collect_info.R) | GTEx v8 *cis*-eQTLs (eQTL Catalogue), 49 tissues |
| [`metabrain_download.sh`](metabrain_download.sh), [`metabrain_clean.R`](metabrain_clean.R) | MetaBrain *cis*-eQTLs, 5 brain regions |
| [`singlebrain_download.sh`](singlebrain_download.sh), [`singlebrain_clean.R`](singlebrain_clean.R), [`singlebrain_collect_info.R`](singlebrain_collect_info.R), [`singlebrain_sample_size.R`](singlebrain_sample_size.R) | SingleBrain single-nucleus *cis*-eQTLs, gene lists, sample sizes |
| [`fungen_xqtl_clean.R`](fungen_xqtl_clean.R), [`fungen_xqtl_collect_info.R`](fungen_xqtl_collect_info.R) | ADSP FunGen xQTL brain pQTLs |
| [`finngen_clean.R`](finngen_clean.R), [`finngen_reclass.R`](finngen_reclass.R) | FinnGen R12 meta-analyses; disease categories |
| [`other_clean.R`](other_clean.R) | Other disease GWAS, including Uffelmann et al. 2026 (Alzheimer's disease) |
| [`collect_trait_info.R`](collect_trait_info.R) | Sample size and category of every trait |
