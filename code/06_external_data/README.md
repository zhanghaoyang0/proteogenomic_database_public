# 06 External data

Cleaning of the external resources that enter colocalization and Mendelian randomization.
Run it before the `prep_*` scripts in [`04_finemapping`](../04_finemapping/).

- **eQTL** (`gtex_*`, `metabrain_*`, `singlebrain_*`): GTEx v8, MetaBrain and SingleBrain
  *cis*-eQTLs; each has a download script.
- **Brain pQTL** (`fungen_xqtl_*`): ADSP FunGen xQTL Atlas, from NIAGADS (NG00184.v1).
- **Disease GWAS** (`finngen_*`, `other_clean.R`): FinnGen R12 meta-analyses with UK Biobank
  and MVP, and other disease GWAS, including Alzheimer's disease.
- **Trait table** (`collect_trait_info.R`): sample size and category of every trait.
