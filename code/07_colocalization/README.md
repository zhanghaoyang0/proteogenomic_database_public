# 07 Colocalization

This step colocalizes protein *cis*-pQTL credible sets with eQTLs and brain pQTLs of
the gene encoding the protein, and with disease GWAS, using `coloc.susie`. Each
analysis has three scripts: pair the loci, run coloc, collect the results.

| Script | Role |
|---|---|
| [`protein_x_eqtl_01_pair.R`](protein_x_eqtl_01_pair.R), [`protein_x_eqtl_02_coloc.R`](protein_x_eqtl_02_coloc.R), [`protein_x_eqtl_03_collect.R`](protein_x_eqtl_03_collect.R) | Protein × eQTL and brain pQTL: pairs, `coloc.susie`, collection |
| [`protein_x_disease_01_pair.R`](protein_x_disease_01_pair.R), [`x_disease_02_coloc.R`](x_disease_02_coloc.R), [`x_disease_03_collect.R`](x_disease_03_collect.R) | Protein × disease: pairs, `coloc.susie`, collection (run the last two with the argument `protein_x_disease`) |
| [`functions_coloc.R`](functions_coloc.R) | Shared coloc helpers: locus pairing, colocalization rule, the definition of each analysis (`X_CHAINS`) |
| [`coloc_protein_x_qtl.R`](coloc_protein_x_qtl.R), [`coloc_x_disease.R`](coloc_x_disease.R) | Shared runners of the eQTL (GTEx, MetaBrain, SingleBrain) and disease colocalizations |
| [`collect_chunked.R`](collect_chunked.R), [`functions_db.R`](functions_db.R) | Shared collector of chunked results; SQLite ledger of runs |

Not used in the paper:
[`mb_x_disease_01_pair.R`](mb_x_disease_01_pair.R), with the two scripts above run with
the argument `mb_x_disease`, colocalizes MetaBrain eQTLs with disease GWAS for the web
database, and
[`qc_shared_variants.R`](qc_shared_variants.R) is a diagnostic of the variants shared
between fits.
