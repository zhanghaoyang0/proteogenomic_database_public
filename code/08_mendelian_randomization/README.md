# 08 Mendelian randomization

This step runs two-sample MR of each protein (exposure, from the GWAS of its fluid) on
each disease. The instruments are *cis* clump leads.

| Script | Role |
|---|---|
| [`01_pair_protein2disease.R`](01_pair_protein2disease.R) | Protein–disease pairs |
| [`02_extract_iv.R`](02_extract_iv.R) | *cis* instruments |
| [`03_run_protein2disease.R`](03_run_protein2disease.R) | Two-sample MR (Wald ratio, IVW, MR-Egger, weighted median and mode) |
| [`04_collect_protein2disease.R`](04_collect_protein2disease.R) | MR results |
| [`functions_mr.R`](functions_mr.R) | Harmonization, estimators, Steiger direction test |
| [`functions_db.R`](functions_db.R) | SQLite ledger of completed runs |
