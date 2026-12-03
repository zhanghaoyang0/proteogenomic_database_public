#!/usr/bin/env Rscript
# Does amyloid pathology explain the clinical differences between the fluids? (review 1120-C1)
# Compares the single-fluid association counts of the main clinical models (local/12) with the
# same models refitted with baseline amyloid PET centiloid (local/12 ADJ_CENTILOID=1, Mac),
# counted as 12b does: BH over proteins within model x analysis x outcome, FDR < 0.05.
#
# Outputs:
#   output/12g_amyloid_sensitivity.csv  one row per summary x fluid: n_main, n_adjusted
#     summaries as in the Results: baseline structure (all baseline outcomes), structural
#     change (longitudinal outcomes except mPACC), medial temporal thinning, mPACC decline,
#     progression
#   output/12g_amyloid_retention.csv    per analysis, the share of each joint model's participants
#     kept when centiloid is required (min, median, max over proteins and outcomes)
#
# Usage (repo root): Rscript code/09_statistical_analysis/12g_amyloid_sensitivity.R

suppressPackageStartupMessages(library(data.table))
OUT_DIR <- "output"
F_MAIN <- file.path(OUT_DIR, "12_fluid_clinical.csv")
F_ADJ  <- file.path(OUT_DIR, "12_fluid_clinical_adj_centiloid.csv")
for (f in c(F_MAIN, F_ADJ)) if (!file.exists(f)) stop("missing input: ", f)
MT <- "ct_medialtemporal_surfwt_lr"

counts <- function(f) {
  sf <- fread(f)[model %in% c("CSF only", "plasma only")]
  sf[, fdr := p.adjust(p, "BH"), by = .(model, analysis, outcome)]
  r <- sf[, .(n_fdr = sum(fdr < 0.05)), by = .(model, analysis, outcome)]
  n12 <- function(fl, an, oc = NULL) r[model == fl & analysis == an & (is.null(oc) | outcome %in% oc), sum(n_fdr)]
  structural <- setdiff(unique(r$outcome), "mPACC")
  rbindlist(lapply(c(CSF = "CSF only", plasma = "plasma only"), function(m) data.table(
    summary = c("baseline structure", "structural change", "medial temporal thinning", "mPACC decline", "progression"),
    n = c(n12(m, "baseline"), n12(m, "longitudinal", structural), n12(m, "longitudinal", MT),
          n12(m, "longitudinal", "mPACC"), n12(m, "progression")))), idcol = "fluid")
}
a <- counts(F_MAIN); b <- counts(F_ADJ)
out <- merge(a, b, by = c("summary", "fluid"), suffixes = c("_main", "_adjusted"), sort = FALSE)
stopifnot(nrow(out) == 10)
print(out)
fwrite(out, file.path(OUT_DIR, "12g_amyloid_sensitivity.csv"))

k <- c("gene", "analysis", "outcome")
jm <- fread(F_MAIN)[model == "joint" & term == "difference", c(k, "n"), with = FALSE]
ja <- fread(F_ADJ)[model == "joint" & term == "difference", c(k, "n"), with = FALSE]
m <- merge(jm, ja, by = k, suffixes = c("_main", "_adjusted"))
stopifnot(nrow(m) == nrow(jm), !anyDuplicated(m[, ..k]))
ret <- m[, .(models = .N, pct_min = 100 * min(n_adjusted / n_main), pct_median = 100 * median(n_adjusted / n_main),
             pct_max = 100 * max(n_adjusted / n_main)), by = analysis]
print(ret)
fwrite(ret, file.path(OUT_DIR, "12g_amyloid_retention.csv"))
message("12g done")
