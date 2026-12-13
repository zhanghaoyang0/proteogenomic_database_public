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
# Second comparison (added 2026-12-12, review 1208-C26/C30): do CSF proteins whose genetic
# regulation colocalizes only in peripheral tissues behave as if they came from blood? CSF
# proteins with a GTEx colocalization are Brain-only / Peripheral-only / Shared by the tissue
# classes they colocalize in -- the rule of 04_protein_tissue.R, checked against its counts --
# and Peripheral-only is compared with the other two together on the same two statistics.
#
# Output: output/10h_albumin_summary.csv, one row per statistic (medians by group, n, P),
#         output/10h_albumin_tissue.csv, the same for the tissue groups (plus the medians of
#         Shared and Brain-only), and
#         output/10h_albumin_protein.csv, the 10g statistics of every protein with its group
#         (NA when it has no divergent or concordant single-fluid signal) and its CSF tissue
#         class (NA without a GTEx colocalization), for the supplement.
#
# Usage (repo root): Rscript code/09_statistical_analysis/10h_albumin_summary.R

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/common.R")   # paired_code, protein_code, PAIRED_WORD
OUT_DIR <- "output"
F10G <- file.path(OUT_DIR, "10g_albumin_quotient.csv")
F10A <- file.path(OUT_DIR, "10a_fluid_heterogeneity.csv")
F04  <- file.path(OUT_DIR, "04_protein_tissue_pair_evidence.csv.gz")
F04S <- file.path(OUT_DIR, "04_protein_eqtl_specificity.csv")
for (f in c(F10G, F10A, F04, F04S)) if (!file.exists(f)) stop("missing input: ", f)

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
# ---- CSF tissue class: Peripheral-only versus brain-supported (Brain-only + Shared) ----
pe <- fread(F04)[coloc_retained == TRUE & PP4 > 0.8 & resource == "GTEx"]
gx <- pe[, .(classes = paste(sort(unique(tissue_class)), collapse = "+"),
             ensembl_gene_id = unique(ensg_key)), by = .(fluid, gene)]
stopifnot(!anyDuplicated(gx[, .(fluid, gene)]))
gx[, spec := fcase(classes == "Brain", "Brain-only", classes == "Peripheral", "Peripheral-only",
                   default = "Shared")]
chk <- merge(gx[, .(n = .N), by = .(fluid, spec)], fread(F04S), by = c("fluid", "spec"), all = TRUE)
if (chk[, any(is.na(n) | is.na(n_proteins) | n != n_proteins)])
  stop("tissue classes differ from ", F04S, ": the rule of 04_protein_tissue.R changed")
tis <- gx[fluid == "CSF", .(ensembl_gene_id, csf_gtex_spec = spec)]
stopifnot(!anyDuplicated(tis$ensembl_gene_id))

dt <- merge(tis, g[!is.na(p_qalb), .(ensembl_gene_id, b_qalb, r_all)], by = "ensembl_gene_id")
dt[, grp := fifelse(csf_gtex_spec == "Peripheral-only", "peripheral", "brain")]
message(sprintf("CSF proteins with a GTEx colocalization: %d; with a 10g model: %d (%d Peripheral-only, %d brain-supported)",
                nrow(tis), nrow(dt), dt[grp == "peripheral", .N], dt[grp == "brain", .N]))
stopifnot(nrow(dt) > 100, dt[, uniqueN(grp)] == 2)
tout <- rbindlist(lapply(c("b_qalb", "r_all"), function(v) data.table(
  statistic = v,
  n_peripheral_only = dt[grp == "peripheral", sum(!is.na(get(v)))],
  n_brain_supported = dt[grp == "brain", sum(!is.na(get(v)))],
  median_peripheral_only = dt[grp == "peripheral", median(get(v), na.rm = TRUE)],
  median_brain_supported = dt[grp == "brain", median(get(v), na.rm = TRUE)],
  median_shared = dt[csf_gtex_spec == "Shared", median(get(v), na.rm = TRUE)],
  median_brain_only = dt[csf_gtex_spec == "Brain-only", median(get(v), na.rm = TRUE)],
  p = wilcox.test(dt[grp == "peripheral", get(v)], dt[grp == "brain", get(v)])$p.value)))
print(tout[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
f_tis <- file.path(OUT_DIR, "10h_albumin_tissue.csv")
fwrite(tout, f_tis)
if (!file.exists(f_tis)) stop("not written: ", f_tis)

pp <- merge(g, grp, by = "ensembl_gene_id", all.x = TRUE)
pp <- merge(pp, tis, by = "ensembl_gene_id", all.x = TRUE)
stopifnot(nrow(pp) == nrow(g))
setnames(pp, "group", "signal_group")
f_pp <- file.path(OUT_DIR, "10h_albumin_protein.csv")
fwrite(pp, f_pp)
if (!file.exists(f_pp)) stop("not written: ", f_pp)
message("10h done -> ", f_out, ", ", f_tis, ", ", f_pp)
