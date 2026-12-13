#!/usr/bin/env Rscript
# Tests behind statements in the manuscript text that no other script computes, from the
# summary tables of earlier steps (summary-level only; runs anywhere). The manuscript reads
# the values and checks its wording against them.
#   strict_*      stricter single-fluid call, a sensitivity analysis of 10a: a single-fluid
#                 signal (no overlapping credible set) whose lead variant also has P >= 5e-8
#                 in the other fluid in the paired sample; APOE +- 1 Mb left out
#   brain_*       brain pQTL support at the cis sentinels (04d): Fisher test of brain
#                 support (brain P < 0.05), CSF against plasma single-fluid signals; binomial
#                 test of direction agreement with the discovery fluid among supported
#                 divergent signals, per fluid; Fisher test of colocalization with the same
#                 brain pQTLs, CSF-only against plasma-only signals
#   disease_*     protein-disease associations testable in both fluids (MR and coloc in
#                 each) and supported in one (05a joint pairs): how many had weaker support in
#                 the other fluid, a same-direction MR P < 0.05 or a coloc PP4 > 0.5
# Inputs (output/): 10a_fluid_heterogeneity.csv, S1_pqtl_finemapping.csv.gz,
#   04d_brain_pqtl_summary.csv, 04d_brain_pqtl_coloc.csv, 05a_disease_pair_evidence_tested.csv.gz,
#   05a_disease_joint_pairs.csv
# Writes output/16_text_tests.csv (name, value).
# Usage (repo root): Rscript code/09_statistical_analysis/16_text_tests.R

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/common.R")
OUT_DIR <- "output"
rd <- function(f, ...) fread(file.path(OUT_DIR, f), ...)
one_val <- function(x) { stopifnot(length(x) == 1, !is.na(x)); x }
fisher2 <- function(a, an, b, bn) fisher.test(matrix(c(a, an - a, b, bn - b), 2))$p.value

fh <- rd("10a_fluid_heterogeneity.csv")[apoe_region == FALSE]
p_lead <- rd("S1_pqtl_finemapping.csv.gz")[is_cs_lead == TRUE, .(cs_key, p_gwas = p)]
n0 <- nrow(fh)
fh <- merge(fh, p_lead, by = "cs_key")
stopifnot(nrow(fh) == n0)
fh[, class := paired_code(class)]
one <- fh[class != "shared"]
strict <- c(strict_paired_signals = nrow(fh), strict_single_fluid = nrow(one),
            strict_single_fluid_p5e8 = nrow(one) - one[p_other < 5e-8, .N])

bq <- rd("04d_brain_pqtl_summary.csv")
bqg <- function(g, col) one_val(bq[group == g][[col]])
bqc <- rd("04d_brain_pqtl_coloc.csv")
bqcg <- function(g, col) one_val(bqc[set == g][[col]])
brain <- c(
  brain_support_fisher_p = fisher2(bqg("CSF single-fluid", "n_support"), bqg("CSF single-fluid", "n"),
                                   bqg("Plasma single-fluid", "n_support"), bqg("Plasma single-fluid", "n")),
  brain_direction_csf_binom_p = binom.test(bqg("CSF divergent", "n_same_dir"),
                                           bqg("CSF divergent", "n_support"))$p.value,
  brain_direction_plasma_binom_p = binom.test(bqg("Plasma divergent", "n_same_dir"),
                                              bqg("Plasma divergent", "n_support"))$p.value,
  brain_coloc_fisher_p = fisher2(bqcg("CSF-only", "n_coloc"), bqcg("CSF-only", "n"),
                                 bqcg("plasma-only", "n_coloc"), bqcg("plasma-only", "n")))

pe <- rd("05a_disease_pair_evidence_tested.csv.gz",
         select = c("gene", "outcome_id", "fluid", "mr_ok", "coloc_tested", "ivw_b", "ivw_p", "PP4"))
pe <- pe[mr_ok %in% TRUE & coloc_tested %in% TRUE]
both <- pe[, .(nf = uniqueN(fluid)), by = .(gene, outcome_id)][nf == 2L]
jw <- rd("05a_disease_joint_pairs.csv")[
  , .(n_fl = uniqueN(fluid), sup = fluid[1], beta = mr_beta[1]), by = .(gene, outcome_id)]
jw <- jw[both, on = c("gene", "outcome_id"), nomatch = NULL]
one_fl <- jw[n_fl == 1L][, other := fifelse(sup == "CSF", "Plasma", "CSF")]
po <- pe[one_fl, on = c(gene = "gene", outcome_id = "outcome_id", fluid = "other"), nomatch = NULL]
part <- po[, .(mr = any(ivw_p < 0.05 & sign(ivw_b) == sign(beta), na.rm = TRUE),
               cl = any(PP4 > 0.5, na.rm = TRUE)), by = .(gene, outcome_id)]
stopifnot(nrow(part) == nrow(one_fl))
disease <- c(disease_testable_both = nrow(jw), disease_one_fluid = nrow(one_fl),
             disease_one_fluid_weaker_other = part[, sum(mr | cl)])

res <- data.table(name = names(c(strict, brain, disease)), value = unname(c(strict, brain, disease)))
stopifnot(!anyNA(res$value), !anyDuplicated(res$name))
out <- file.path(OUT_DIR, "16_text_tests.csv")
fwrite(res, out)
print(res)
message("Saved: ", out)
