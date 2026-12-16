# 07 Colocalization

Colocalization of protein *cis*-pQTL credible sets with `coloc.susie`. Each analysis runs in
three steps: pair the loci (`*_01_pair.R`), run coloc (`*_02_coloc.R`), collect the results
(`*_03_collect.R`).

- **Protein × eQTL and brain pQTL** (`protein_x_eqtl_*`): QTLs of the gene encoding the
  protein.
- **Protein × disease** (`protein_x_disease_01_pair.R`, then `x_disease_02_coloc.R` and
  `x_disease_03_collect.R` with the argument `protein_x_disease`).
- **Shared code** (`functions_*`, `coloc_*`, `collect_chunked.R`): locus pairing, the
  colocalization rule, runners and collectors.

Not used in the paper: `mb_x_disease_01_pair.R` (MetaBrain eQTL × disease, for the database)
and `qc_shared_variants.R` (a diagnostic).
