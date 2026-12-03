# 08 Mendelian randomization

This step runs two-sample MR of each protein (exposure, from the GWAS of its fluid) on
each disease. The instruments are *cis* clump leads.

| Script | Role |
|---|---|
| [`01_pair_protein2disease.R`](01_pair_protein2disease.R) | Protein–disease pairs |
| [`02_extract_iv.R`](02_extract_iv.R) | *cis* instruments |
| [`03_run.R`](03_run.R) | Two-sample MR (Wald ratio, IVW, MR-Egger, weighted median and mode), one chunk of pairs |
| [`04_collect.R`](04_collect.R) | MR results |
| [`functions_mr.R`](functions_mr.R) | Harmonization, estimators, Steiger direction test |
| [`functions_pair.R`](functions_pair.R) | Exposure and outcome sets for the pair table |
| [`functions_db.R`](functions_db.R) | SQLite ledger of completed runs |

`03_run.R` and `04_collect.R` are shared with other MR analyses in the source
repository; run them with `MR_ARM=protein2disease`. `03_run.R` takes the rows of the
pair table to run from `MR_PAIR_ROW_START` and `MR_PAIR_ROW_END`.
