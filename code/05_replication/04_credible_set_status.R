#!/usr/bin/env Rscript
# One verdict per credible set, computed once.
#
# 03 writes the raw replication table: one row per submitted sentinel, with the
# ingredients of a verdict spread over four columns (assay_match_type,
# replication_testable, exploratory_testable, the two betas and bf1_p). Every
# consumer then had to combine them itself, and three did -- the manuscript's
# 01a, 01b and 06 each rebuilt the same fcase. Add the web database as a fourth and
# the repo carries four definitions of "replicated". This script is the single
# owner: it applies the rule, writes the verdict as a column, and asserts that
# the funnel it produces is still the published one.
#
# The rule is the manuscript's, not the prespecified Bonferroni family that 03
# reports. Exact-assay and cross-assay matches both count as testable, and
# replication is a concordant direction plus BF1 P < 0.05 with no multiplicity
# correction: the sentinels are pre-specified from BF2 rather than rediscovered,
# so each is a single planned test. 03's corrected_replication is carried
# through unchanged so the strict analysis stays inspectable.
#
# Usage: Rscript 04_credible_set_status.R [replication_dir] [info_dir]

library(data.table)

source(path.expand("code/lib/common.R"))
repo_root = REPO_ROOT

args = commandArgs(trailingOnly = TRUE)
info_dir = if (length(args) >= 2L) path.expand(args[2]) else file.path(repo_root, "info/bf_protein")
replication_dir = if (length(args) >= 1L) path.expand(args[1]) else file.path(info_dir, "replication")

repl_file = file.path(replication_dir, "bf1_targeted_replication.tsv.gz")
dedup_file = file.path(info_dir, "cs_dedup_map.tsv.gz")
out_file = file.path(replication_dir, "cs_replication.tsv.gz")
for (f in c(repl_file, dedup_file)) {
  if (!file.exists(f)) stop("missing input: ", f)
}

repl = fread(repl_file, select = c(
  "cohort", "bf2_assay", "SNP", "cs_id", "assay_match_type", "replication_testable",
  "exploratory_testable", "bf1_assay", "bf1_beta", "bf1_se", "bf1_p", "bf1_n",
  "bf2_beta", "corrected_replication", "proxy_used", "snp_role",
  "measurement_non_testable_reason", "nominal_replication", "exploratory_nominal_support"
))
repl[, trait := paste(cohort, bf2_assay, sep = "__")]

repl[, testable := (assay_match_type == "exact_assay" & replication_testable == TRUE) |
                   (assay_match_type == "same_gene_fluid" & exploratory_testable == TRUE)]
repl[, direction_concordant := fifelse(testable, sign(bf1_beta) == sign(bf2_beta), NA)]
repl[, replicated := fifelse(assay_match_type == "exact_assay", nominal_replication,
                             exploratory_nominal_support) %in% TRUE]
repl[, bf1_status := fcase(
  testable & replicated, "replicated",
  testable, "tested, not replicated",
  assay_match_type == "not_measured_same_fluid", "not testable: protein not measured in BF1",
  measurement_non_testable_reason == "bf1_sentinel_absent_from_clean", "not testable: sentinel absent from BF1 sumstats",
  measurement_non_testable_reason == "bf2_sentinel_absent_from_clean", "not testable: sentinel absent from BF2 sumstats",
  measurement_non_testable_reason == "allele_mismatch", "not testable: alleles do not match in BF1",
  measurement_non_testable_reason %chin% c("invalid_bf1_statistics", "invalid_bf2_statistics"),
    "not testable: invalid summary statistics",
  default = NA_character_
)]
if (anyNA(repl$bf1_status))
  stop(repl[is.na(bf1_status), .N], " sentinels have no bf1_status; a new 03 reason needs a label here")

map = fread(dedup_file, select = c("trait", "cs_id", "lead_snp", "is_representative"))
map = map[startsWith(trait, "bf2__")]

verdict = repl[, .(trait, cs_id, bf1_status, bf1_assay,
                   bf1_assay_match = assay_match_type, bf1_beta, bf1_se, bf1_p,
                   bf1_n, direction_concordant, corrected_replication,
                   proxy_used, tested_variant = SNP)]
n_verdict = nrow(verdict)
verdict = merge(verdict, map[, .(trait, cs_id, cs_lead_snp = lead_snp)],
                by = c("trait", "cs_id"))
if (nrow(verdict) != n_verdict)
  stop(n_verdict - nrow(verdict), " sentinels have no credible set under their cs_id; rerun replication 01-03")
n_moved = verdict[proxy_used == FALSE & tested_variant != cs_lead_snp, .N]
if (n_moved) stop(n_moved, " sentinels' cs_id now names another lead; rerun replication 01-03")
verdict[, cs_id := NULL]
if (verdict[, uniqueN(bf1_status), by = .(trait, cs_lead_snp)][, any(V1 > 1L)])
  stop("one credible-set lead has conflicting BF1 verdicts")
verdict = unique(verdict, by = c("trait", "cs_lead_snp"))

cs = merge(map, verdict, by.x = c("trait", "lead_snp"), by.y = c("trait", "cs_lead_snp"))
setnames(cs, "lead_snp", "cs_lead_snp")
setcolorder(cs, c("trait", "cs_id", "cs_lead_snp", "is_representative", "bf1_status"))
setorder(cs, trait, cs_id)

sent = unique(cs[is_representative == TRUE],
              by = c("trait", "cs_lead_snp"))
funnel = c(
  submitted = nrow(sent),
  measured_in_bf1 = sent[, sum(bf1_assay_match != "not_measured_same_fluid")],
  testable = sent[, sum(startsWith(bf1_status, "replicated") |
                        startsWith(bf1_status, "tested"))],
  replicated = sent[, sum(bf1_status == "replicated")]
)
expected = c(submitted = 4020L, measured_in_bf1 = 3578L, testable = 3523L, replicated = 3106L)
if (!identical(as.integer(funnel), as.integer(expected))) {
  stop("replication funnel moved -- these numbers are published in Table 1\n",
       "  got:      ", paste(names(funnel), funnel, sep = "=", collapse = " "), "\n",
       "  expected: ", paste(names(expected), expected, sep = "=", collapse = " "), "\n",
       "  If the change is intended, update `expected` here and the manuscript together.")
}

fwrite(cs, out_file, sep = "\t")
print(cs[, .N, by = bf1_status][order(-N)])
message("Wrote ", out_file, ": ", nrow(cs), " credible sets with a BF1 verdict (",
        sum(cs$is_representative), " representative), from ", nrow(repl), " submitted sentinels")
message("Funnel (Table 1): ", paste(names(funnel), funnel, sep = " = ", collapse = ", "))
