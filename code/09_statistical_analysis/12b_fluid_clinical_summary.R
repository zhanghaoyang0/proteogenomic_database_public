#!/usr/bin/env Rscript
# Section 12 tests (docs/pipeline.md), from the per-protein table that
# code/09_statistical_analysis/local/12_fluid_clinical.R writes. Summary-level only; runs anywhere.
#   G  genetic effect difference: |z| of the CSF-minus-plasma difference of the protein's lead
#      10a signal (smallest discovery P)
#   z  clinical association difference, per outcome: (beta_CSF - beta_plasma) / se from the
#      joint model (for longitudinal outcomes the interactions with time; for progression
#      log hazard ratios)
# Primary (1208-N1, 2026-12-09): for each of the 8 outcomes separately, Spearman(G, |z|), with a
# Bonferroni threshold over the outcomes. No average over outcomes: the outcomes differ in
# power and are correlated, and an average was dominated by one of them.
#   s  which fluid carries the association, per outcome (Fig. 6b, 2026-12-12): |z_CSF| - |z_plasma|
#      of the joint model, > 0 when CSF is the more strongly associated fluid; unitless, so the
#      outcomes share one axis
# Writes output/12b_protein_summary.csv (one row per protein: G, class, discovery fluid of the
# lead signal, z per outcome), output/12b_protein_direction.csv (s per outcome),
# output/12b_tests.csv (one row per outcome) and output/12b_single_fluid_counts.csv. Example proteins are chosen in 12f (A/T-stage proteins).
# Usage (repo root): Rscript code/09_statistical_analysis/12b_fluid_clinical_summary.R [in_csv]

suppressPackageStartupMessages(library(data.table))
OUT_DIR <- "output"
args <- commandArgs(trailingOnly = TRUE)
IN <- if (length(args)) args[1] else file.path(OUT_DIR, "12_fluid_clinical.csv")
N_OUTCOMES <- 8L   # HV, LV and AD-signature thickness at baseline and over time, mPACC, AD-CI

r <- fread(IN)
fh <- fread(file.path(OUT_DIR, "10a_fluid_heterogeneity.csv"))[apoe_region == FALSE & !is.na(p_het)]
p_lead <- fread(file.path(OUT_DIR, "S1_pqtl_finemapping.csv.gz"))[is_cs_lead == TRUE, .(cs_key, p_disc = p)]
n0 <- nrow(fh)
fh <- merge(fh, unique(p_lead, by = "cs_key"), by = "cs_key")
if (nrow(fh) != n0) stop("10a signals without a discovery P in S1")

# ---- G: lead signal per protein ------------------------------------------------------------
lead <- fh[order(ensembl_gene_id, p_disc)][, .SD[1], by = ensembl_gene_id]
lead[, G := abs(delta / se_delta)]
lead <- lead[, .(ensembl_gene_id, G, class, disc_fluid, resid_r)]

# ---- z: clinical association difference per outcome ------------------------------------------
dif <- r[model == "joint" & term == "difference"][, z := est / se]
dif[, key := paste(analysis, outcome, sep = ": ")]
if (dif[, uniqueN(key)] != N_OUTCOMES) stop("expected ", N_OUTCOMES, " outcomes, got ", dif[, uniqueN(key)])
if (anyDuplicated(dif[, .(ensembl_gene_id, key)])) stop("more than one joint difference per protein x outcome")
zw <- dcast(dif, ensembl_gene_id + gene ~ key, value.var = "z")
pr <- merge(zw, lead, by = "ensembl_gene_id")
if (nrow(pr) != nrow(zw)) stop("proteins without a lead signal in 10a")
message(sprintf("proteins: %d, outcomes: %d", nrow(pr), N_OUTCOMES))

# ---- s: which fluid carries the association, per outcome --------------------------------------
jt <- r[model == "joint" & term != "difference"]
jt[, `:=`(fl = fifelse(grepl("csf", term), "csf", "plasma"), key = paste(analysis, outcome, sep = ": "))]
if (anyDuplicated(jt[, .(ensembl_gene_id, key, fl)])) stop("more than one joint term per protein x outcome x fluid")
sl <- dcast(jt[, .(ensembl_gene_id, key, fl, absz = abs(est / se))], ensembl_gene_id + key ~ fl, value.var = "absz")
sl[, s := csf - plasma]
sw <- merge(pr[, .(ensembl_gene_id, gene)], dcast(sl, ensembl_gene_id ~ key, value.var = "s"), by = "ensembl_gene_id")
if (nrow(sw) != nrow(pr) || !setequal(setdiff(names(sw), c("ensembl_gene_id", "gene")), unique(dif$key)))
  stop("direction table does not match the protein summary")

# ---- tests: one Spearman per outcome ---------------------------------------------------------
# 95% CI by Fisher's z with the Bonett-Wright standard error for Spearman's rho.
d <- merge(dif[, .(ensembl_gene_id, analysis, outcome, z)], lead[, .(ensembl_gene_id, G)], by = "ensembl_gene_id")
tests <- d[!is.na(z), {
  ct <- cor.test(G, abs(z), method = "spearman", exact = FALSE)
  rho <- unname(ct$estimate); n <- .N
  se <- sqrt((1 + rho^2 / 2) / (n - 3))
  .(rho = rho, lo = tanh(atanh(rho) - 1.96 * se), hi = tanh(atanh(rho) + 1.96 * se), p = ct$p.value, n = n)
}, by = .(analysis, outcome)]
tests[, `:=`(p_bonferroni = pmin(1, p * N_OUTCOMES), alpha_bonferroni = 0.05 / N_OUTCOMES)]
print(tests[, .(analysis, outcome, rho = round(rho, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), n)])

# ---- single-fluid associations at BH FDR < 0.05 per model x analysis x outcome ----------
# The counts Results 12 and its Supplementary Table give; one BH here (code review
# 2026-10-30, R18).
sf <- r[model %in% c("CSF only", "plasma only")]
sf[, fdr := p.adjust(p, "BH"), by = .(model, analysis, outcome)]
sf_n <- sf[, .(n_tested = .N, n_fdr = sum(fdr < 0.05)), by = .(model, analysis, outcome)]

f1 <- file.path(OUT_DIR, "12b_protein_summary.csv"); f2 <- file.path(OUT_DIR, "12b_tests.csv")
f3 <- file.path(OUT_DIR, "12b_single_fluid_counts.csv"); f4 <- file.path(OUT_DIR, "12b_protein_direction.csv")
if (length(args)) { f1 <- file.path("tmp/proteogenomic_database", basename(f1)); f2 <- file.path("tmp/proteogenomic_database", basename(f2))
                    f3 <- file.path("tmp/proteogenomic_database", basename(f3))
                    f4 <- file.path("tmp/proteogenomic_database", basename(f4)) }   # a pilot input writes to tmp/
fwrite(pr[order(gene)], f1); fwrite(tests, f2); fwrite(sf_n, f3); fwrite(sw[order(gene)], f4)
for (f in c(f1, f2, f3, f4)) if (!file.exists(f)) stop("not written: ", f)
message("12b done -> ", f1)
