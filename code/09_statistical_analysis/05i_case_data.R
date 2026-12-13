#!/usr/bin/env Rscript
# Six CSF-supported protein-disease pairs picked as examples of CSF-only links, and the
# record of why these pairs and not others. They were picked without a reproducible
# literature search, so the manuscript does not call them unreported; the text names three
# of them as examples. It computes the evidence; 05a_disease_data.R decides what is supported.
#
# Usage:
#   Rscript code/09_statistical_analysis/05i_case_data.R [out_csv]

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/common.R")
source("code/09_statistical_analysis/lib/eqtl_coloc_scope.R")

args <- commandArgs(trailingOnly = TRUE)

out_novel_csv <- if (length(args) >= 1) args[1] else
  "output/05i_novel_pairs.csv"

pair_file <- "output/05a_disease_pair_evidence.csv.gz"
coloc_file <- path.expand(
  file.path(COLOC_ROOT, "protein_x_disease/result/coloc_protein_x_disease.tsv")
)
csf_only_file <- "output/05a_disease_csf_only_pairs.csv"

cases <- data.table(
  case_order = 1:6,
  gene = c("SPON2", "CGREF1", "TMPRSS5", "ICAM5", "NRP1", "ITIH4"),
  outcome_id = c(
    "H7_GLAUCOMA_POAG_meta_fin_ukbb_mvp",
    "T2D_meta_fin_ukbb_mvp",
    "G6_POLYOTHUNS_meta_fin_ukbb_mvp",
    "I9_HYPTENSESS_meta_fin_ukbb_mvp",
    "G6_SLEEPAPNO_meta_fin_ukbb_mvp",
    "finngen_R12_M13_ARTHROSIS_meta_fin_ukbb"
  ),
  disease_short = c(
    "Glaucoma",
    "Type 2 diabetes",
    "Polyneuropathy",
    "Hypertension",
    "Sleep apnoea",
    "Arthrosis"
  )
)

annot <- load_assay_annot()

mr <- fread(pair_file, select = c("exposure_id", "outcome_id", "status", "n_ivs",
                                 "ivw_b", "ivw_se", "ivw_p", "mr_ok", "mr_fdr", "mr_sig"))
mr <- merge(mr, annot, by = "exposure_id", all = FALSE)

coloc <- fread(coloc_file, select = c("exposure_id", "outcome_id", "status", "PP4",
                                      "lead_snp", "primary"))
coloc <- merge(coloc, annot[, .(exposure_id)], by = "exposure_id", all = FALSE)
coloc[, primary_ok := coloc_reported(status, primary, PP4)]
coloc_status <- coloc[, .(coloc_status = if (any(primary_ok)) "ok"
                                         else if ("ok" %in% status) "not_primary"
                                         else status[1]),
                      by = .(exposure_id, outcome_id)]
coloc <- coloc[primary_ok == TRUE]
setorder(coloc, exposure_id, outcome_id, -PP4)
coloc <- coloc[, .SD[1], by = .(exposure_id, outcome_id)]

d <- merge(mr[mr_ok == TRUE], cases, by = c("gene", "outcome_id"), all = FALSE)
n_d <- nrow(d)
d <- merge(d, coloc[, .(exposure_id, outcome_id, pp4 = PP4, lead_snp)],
           by = c("exposure_id", "outcome_id"), all.x = TRUE)
d <- merge(d, coloc_status, by = c("exposure_id", "outcome_id"), all.x = TRUE)
stopifnot(nrow(d) == n_d)
if (anyDuplicated(d[, .(case_order, fluid)])) {
  stop("More than one assay per case x fluid after dedup")
}
if (!setequal(d[fluid == "CSF", case_order], cases$case_order)) {
  stop("Cases without a CSF MR row: ",
       paste(cases[!case_order %in% d[fluid == "CSF", case_order], gene], collapse = ", "))
}

csf_only <- fread(csf_only_file, select = c("gene", "outcome_id", "why_plasma"))
d <- merge(d, unique(csf_only), by = c("gene", "outcome_id"), all.x = TRUE)
if (anyNA(d[fluid == "CSF", why_plasma])) {
  stop("A case is not in the CSF-only table: ",
       paste(d[fluid == "CSF" & is.na(why_plasma), gene], collapse = ", "))
}

out <- d[, .(
  case_order, gene, disease_short, outcome_id, fluid, platform, protein_assay,
  why_plasma, n_ivs,
  mr_beta = ivw_b, mr_se = ivw_se, mr_p = ivw_p, mr_fdr,
  mr_sig,
  pp4, coloc_status, lead_snp
)]
setorder(out, case_order, -fluid)

fwrite(out, out_novel_csv)
message("Saved: ", out_novel_csv, " (", nrow(out), " rows)")
print(out[, .(case_order, gene, fluid, n_ivs, mr_beta = round(mr_beta, 3),
              mr_fdr = signif(mr_fdr, 3), pp4 = round(pp4, 3), mr_sig)])
