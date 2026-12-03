#!/usr/bin/env Rscript
# Do the paired-class calls of 10a survive the two caveats of the comparison (review
# 1121-N8)? Reads the default 10a output (BF2, INT) and the sensitivity runs the Mac
# wrote (10a SCALE=npx / COHORT=bf1, handoff r037-r038):
#   bf2_npx  same signals and participants, NPX instead of INT: extra noise in one fluid
#            widens its SE but does not shrink its beta
#   bf1_int  the same BF2 signals in BioFINDER-1, an independent cohort with Explore HT in
#   bf1_npx  both fluids (one assay version), on INT and on NPX
# Single-fluid signals only (shared signals have no divergent/concordant call), APOE
# region excluded as everywhere. Classes as in the qmd: attenuated + detection-limited =
# concordant, effect-specific = divergent, unresolved = undetermined.
#
# Output: output/10f_paired_sensitivity.csv, one row per run x metric:
#   n                     single-fluid signals with a class in both runs
#   pct_div_bf2           divergent share in the default run, on these signals
#   pct_div_run           divergent share in the sensitivity run
#   pct_class_agree       same three-way class in both runs
#   pct_div_kept          BF2-divergent signals still divergent in the run
#   pct_div_diff_rep      BF2-divergent signals whose between-fluid difference has the
#                         same sign and P < 0.05 in the run
#   pct_conc_to_div       BF2-concordant signals called divergent in the run (baseline)
#
# Usage (repo root): Rscript code/09_statistical_analysis/10f_paired_sensitivity.R

suppressPackageStartupMessages(library(data.table))
OUT_DIR <- "output"
RUNS <- c("bf2_npx", "bf1_int", "bf1_npx")
files <- c(default = file.path(OUT_DIR, "10a_fluid_heterogeneity.csv"),
           setNames(file.path(OUT_DIR, sprintf("10a_fluid_heterogeneity_%s.csv", RUNS)), RUNS))
for (f in files) if (!file.exists(f)) stop("missing input: ", f, " (Mac run of 10a, docs/pipeline.md)")

cl <- function(x) fcase(x %in% c("attenuated", "detection-limited"), "concordant",
                        x == "effect-specific", "divergent", x == "unresolved", "undetermined",
                        default = x)
rd <- function(f) fread(f)[apoe_region == FALSE, .(cs_key, disc_fluid, class = cl(class), delta, p_het)]
base <- rd(files[["default"]])
base <- base[class %in% c("concordant", "divergent", "undetermined")]

pct <- function(x) round(100 * mean(x), 1)
out <- rbindlist(lapply(RUNS, function(run) {
  r <- rd(files[[run]])
  m <- merge(base, r[, .(cs_key, class_r = class, delta_r = delta, p_r = p_het)], by = "cs_key")
  m <- m[class_r %in% c("concordant", "divergent", "undetermined")]
  stopifnot(nrow(m) > 500, !anyDuplicated(m$cs_key))
  div <- m[class == "divergent"]; conc <- m[class == "concordant"]
  data.table(run = run, metric = c("n", "pct_div_bf2", "pct_div_run", "pct_class_agree",
                                   "pct_div_kept", "pct_div_diff_rep", "pct_conc_to_div"),
             value = c(nrow(m), pct(m$class == "divergent"), pct(m$class_r == "divergent"),
                       pct(m$class == m$class_r), pct(div$class_r == "divergent"),
                       pct(sign(div$delta_r) == sign(div$delta) & div$p_r < 0.05),
                       pct(conc$class_r == "divergent")))
}))
print(dcast(out, metric ~ run, value.var = "value"))
f_out <- file.path(OUT_DIR, "10f_paired_sensitivity.csv")
fwrite(out, f_out)
if (!file.exists(f_out)) stop("not written: ", f_out)
message("10f done -> ", f_out)
