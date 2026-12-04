#!/usr/bin/env Rscript
# Are the proteins whose genetic effects diverge between the fluids the ones whose CSF
# level depends less on plasma and on barrier permeability? (review 1121-N3)
# Reads the per-protein albumin-quotient models (local/10g) and the paired classes
# (local/10a, default run). No new model: per-protein statistics are compared between groups.
#
# Protein groups, among proteins with a single-fluid 10a signal outside the APOE region:
#   divergent   at least one divergent (effect-specific) signal
#   concordant  concordant (attenuated or detection-limited) signals only
# (proteins with only undetermined single-fluid signals are left out).
#
# Tests (Wilcoxon; 2026-11-29: interaction and Fisher test dropped, no panel mean -- see 10g):
#   b_qalb  CSF ~ QAlb at a given plasma level (10g main model, age and sex)
#   r_all   partial CSF-plasma correlation
# The 10g panel-mean fit (_pm columns) only informed that choice and is not carried forward.
#
# Output: output/10h_albumin_summary.csv, one row per statistic (medians by group, n, P), and
#         output/10h_albumin_protein.csv, the 10g statistics of every protein with its group
#         (NA when it has no divergent or concordant single-fluid signal), for the supplement.
#
# Usage (repo root): Rscript code/09_statistical_analysis/10h_albumin_summary.R

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/common.R")   # paired_code, protein_code, PAIRED_WORD
OUT_DIR <- "output"
F10G <- file.path(OUT_DIR, "10g_albumin_quotient.csv")
F10A <- file.path(OUT_DIR, "10a_fluid_heterogeneity.csv")
for (f in c(F10G, F10A)) if (!file.exists(f)) stop("missing input: ", f)

g <- fread(F10G)
stopifnot(!anyDuplicated(g$ensembl_gene_id))
a <- fread(F10A)[apoe_region == FALSE][, code := paired_code(class)][code %in% c("effect-specific", "present")]
grp <- a[, .(group = PAIRED_WORD[[protein_code(code)]]), by = ensembl_gene_id]

n0 <- nrow(grp)
g <- g[, !grepl("_pm$", names(g)), with = FALSE]
d <- merge(grp, g[!is.na(p_qalb), .(ensembl_gene_id, b_qalb, r_all)], by = "ensembl_gene_id")
message(sprintf("proteins with a divergent or concordant single-fluid signal: %d; with a 10g model: %d (%d divergent, %d concordant)",
                n0, nrow(d), d[group == "divergent", .N], d[group == "concordant", .N]))
stopifnot(nrow(d) > 100, d[, uniqueN(group)] == 2)

out <- rbindlist(lapply(c("b_qalb", "r_all"), function(v) data.table(
  statistic = v,
  n_divergent = d[group == "divergent", sum(!is.na(get(v)))],
  n_concordant = d[group == "concordant", sum(!is.na(get(v)))],
  median_divergent = d[group == "divergent", median(get(v), na.rm = TRUE)],
  median_concordant = d[group == "concordant", median(get(v), na.rm = TRUE)],
  p = wilcox.test(d[group == "divergent", get(v)], d[group == "concordant", get(v)])$p.value)))

print(out[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
f_out <- file.path(OUT_DIR, "10h_albumin_summary.csv")
fwrite(out, f_out)
if (!file.exists(f_out)) stop("not written: ", f_out)
pp <- merge(g, grp, by = "ensembl_gene_id", all.x = TRUE)
stopifnot(nrow(pp) == nrow(g))
setnames(pp, "group", "signal_group")
f_pp <- file.path(OUT_DIR, "10h_albumin_protein.csv")
fwrite(pp, f_pp)
if (!file.exists(f_pp)) stop("not written: ", f_pp)
message("10h done -> ", f_out, ", ", f_pp)
