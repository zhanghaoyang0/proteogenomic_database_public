# 03 pQTL mapping

The GWAS needs individual-level data; everything after it runs on summary statistics.

- **Protein GWAS** (`01_*`): association tests per protein and fluid with PLINK 2.
- **Summary statistics** (`02_*`, `03_*`): harmonization, and a completeness check for
  BioFINDER-1.
- **Clumping** (`04_*` to `06_*`): LD clumping of genome-wide significant variants, with one
  lead kept in the MHC, and *cis*/*trans* classification of the leads.
- **Annotation** (`07_*`): Ensembl VEP for clump leads and credible-set variants. Run it
  after [`04_finemapping`](../04_finemapping/). `07_annotation_vep.sh` runs VEP between the
  two passes of `07_annotation.R`.
