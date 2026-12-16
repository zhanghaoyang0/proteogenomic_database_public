# 08 Mendelian randomization

Two-sample MR of each protein (exposure, from the GWAS of its fluid) on each disease, with
*cis* clump leads as instruments. The scripts build the protein–disease pairs (`01_*`),
extract the instruments (`02_*`), run the estimators (`03_*`: Wald ratio, IVW, MR-Egger,
weighted median and mode) and collect the results (`04_*`). Harmonization, the estimators
and the Steiger test are in `functions_mr.R`.

Run `01_*` to `04_*` with `MR_ARM=protein2disease`. `03_run.R` takes the rows of the pair
table to run from `MR_PAIR_ROW_START` and `MR_PAIR_ROW_END`.
