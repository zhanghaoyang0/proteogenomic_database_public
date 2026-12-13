#!/usr/bin/env Rscript
# Supplementary data tables: the underlying per-row results behind every figure,
# in three files that share one protein key (gene / ensembl_gene_id / fluid).
#
#   S1  pQTL fine-mapping    one row per credible-set SNP
#   S2  protein x disease    one row per protein x disease x fluid
#   S3  protein x tissue     one row per protein x tissue x fluid x pQTL credible set
#
# These are assembled, not recomputed. S2 comes from the pair table 05a writes
# (output/05a_disease_pair_evidence.csv.gz) and S3 from the in-scope coloc table 04 writes
# (04_protein_tissue_pair_evidence.csv.gz), so the MR FDR threshold, the PP4
# threshold, the joint call and the cis+cognate scope have exactly one definition
# each and cannot drift between the figures and the supplement. S1 is read directly
# from the per-assay fine-mapping files, which already hold only credible-set
# members, and annotated with the cross-fluid sharing 03 computes.
#
# Every table is restricted to the deduped analyzed set (00_kept_assays.csv):
# SomaLogic excluded, GWAS N > 1000, one highest-N assay per protein per fluid. That
# is the set the manuscript counts, so a protein appears at most once per fluid.
#
# Usage: Rscript code/09_statistical_analysis/06_supplementary_tables.R

suppressPackageStartupMessages({
  library(data.table)
})

OUT_DIR  <- "output"
KEPT     <- file.path(OUT_DIR, "00_kept_assays.csv")
SPEC     <- file.path(OUT_DIR, "03_fluid_specificity_protein.csv")
CS_SHARE <- file.path(OUT_DIR, "03_fluid_specificity_credible_sets.csv")
PAIR     <- "output/05a_disease_pair_evidence.csv.gz"
TISSUE   <- file.path(OUT_DIR, "04_protein_tissue_pair_evidence.csv.gz")
CS_LEAD  <- "info/bf_protein/finemap_lead_snps.csv"
REPL_TSV <- "info/bf_protein/replication/cs_replication.tsv.gz"
source("code/09_statistical_analysis/lib/common.R")
FM_DIR   <- file.path(GWAS_BASE, "bf2/finemapping/protein")

out_s1 <- file.path(OUT_DIR, "S1_pqtl_finemapping.csv.gz")
out_s2 <- file.path(OUT_DIR, "S2_protein_disease.csv.gz")
WRITE_FULL_S2 <- "--full-s2" %chin% commandArgs(trailingOnly = TRUE)
out_s2_full <- file.path(OUT_DIR, "S2_protein_disease_all_tested.csv.gz")
out_s3 <- file.path(OUT_DIR, "S3_protein_tissue.csv.gz")

for (f in c(KEPT, SPEC, CS_SHARE, PAIR, TISSUE, CS_LEAD, REPL_TSV)) {
  if (!file.exists(f)) {
    stop("missing input: ", f,
         "\n  run 00, 03, 04 and 05a first (see code/README.md)")
  }
}
if (!dir.exists(FM_DIR)) stop("missing fine-mapping directory: ", FM_DIR)

source("code/09_statistical_analysis/lib/cs_signals.R")

kept <- fread(KEPT)
gwas_qc <- fread(file.path(OUT_DIR, "00b_gwas_qc.csv"), select = c("protein_assay", "gwas_n"))
kept <- merge(kept, gwas_qc, by = "protein_assay")
if (anyNA(kept$gwas_n) || nrow(kept) != nrow(fread(KEPT))) stop("00b_gwas_qc.csv does not cover 00_kept_assays.csv; run 00b")
kept_key <- unique(kept[, .(cohort, protein_assay, fluid, platform,
                            ensembl_gene_id, gene, gwas_n)])

spec <- fread(SPEC)[, .(ensembl_gene_id, protein_fluid_class = class)]
cis_both_genes <- fread(SPEC)[cis_both == TRUE, ensembl_gene_id]

add_class <- function(d) {
  d <- merge(d, spec, by = "ensembl_gene_id", all.x = TRUE)
  d[is.na(protein_fluid_class), protein_fluid_class := "assayed in one fluid only"]
  d
}

if (!file.exists(PAIR)) {
  stop("missing input: ", PAIR, "\n  run 05a_disease_data.R first")
}
pair_dt <- fread(PAIR)
avail <- pair_dt[, .(
  mr_instrumented        = any(mr_ok),
  n_diseases_mr_tested   = sum(mr_ok),
  n_diseases_coloc_tested = sum(coloc_tested),
  n_diseases_joint       = sum(joint_sig)
), by = protein_assay]

s1 <- rbindlist(Map(read_finemap_cs, kept_key$cohort, kept_key$protein_assay,
                    MoreArgs = list(fm_dir = FM_DIR)),
                use.names = TRUE, fill = TRUE)
if (nrow(s1) == 0) stop("no credible sets read from ", FM_DIR)
check_finemap_cs(s1, kept_key, FM_DIR)
if (!"converged" %in% names(s1) || anyNA(s1$converged))
  stop("fine-mapping files without a converged flag for every row")
s1 <- merge(s1, kept_key, by = c("cohort", "protein_assay"))

s1[, cs_key := paste(fluid, ensembl_gene_id, cs_id, sep = "|")]
cs_share <- fread(CS_SHARE)[, .(cs_key, cs_shared_with_other_fluid = shared)]
s1 <- merge(s1, cs_share, by = "cs_key", all.x = TRUE)

cs_lead <- fread(CS_LEAD)[cohort == "bf2", .(
  cohort, protein_assay, cs_id,
  cs_lead_snp = snp, cs_size, cs_max_pip = max_pip, cs_hc_p5e8 = hc_p5e8
)]
cs_lead <- unique(cs_lead, by = c("cohort", "protein_assay", "cs_id"))
s1 <- merge(s1, cs_lead, by = c("cohort", "protein_assay", "cs_id"), all.x = TRUE)
s1 <- add_cs_signal(s1)
s1[, signal_reported := is_representative & is_reported]
s1[, is_cs_lead := snp == cs_lead_snp]

repl <- unique(fread(REPL_TSV, select = c(
  "trait", "cs_lead_snp", "bf1_status", "bf1_assay", "bf1_assay_match",
  "bf1_beta", "bf1_se", "bf1_p"
)), by = c("trait", "cs_lead_snp"))
s1[, trait := paste(cohort, protein_assay, sep = "__")]
s1 <- merge(s1, repl, by = c("trait", "cs_lead_snp"), all.x = TRUE)
s1[, trait := NULL]
s1[bf1_p > 0 & bf1_p < .Machine$double.xmin, bf1_p := .Machine$double.xmin]
if (s1[is.na(bf1_status) & cs_hc_p5e8 %in% TRUE, .N])
  stop("credible sets with a genome-wide significant lead have no BF1 status")
s1[is.na(bf1_status), bf1_status := "not submitted: lead variant not genome-wide significant"]
s1[bf1_assay == "", bf1_assay := NA_character_]
s1 <- merge(s1, avail, by = "protein_assay", all.x = TRUE)
s1[is.na(mr_instrumented), `:=`(mr_instrumented = FALSE, n_diseases_mr_tested = 0L,
                                n_diseases_coloc_tested = 0L, n_diseases_joint = 0L)]
s1 <- add_class(s1)

s1_out <- s1[, .(
  cohort, fluid, platform, protein_assay, gene, ensembl_gene_id, gwas_n,
  cs_id, cs_key, is_cis,
  cs_size, cs_purity, cs_max_pip, cs_hc_p5e8, signal_reported,
  clump_lead_snp, cs_lead_snp, is_cs_lead,
  snp, chr, pos, ea, nea, beta, se, p, pip, susie_converged = converged,
  cs_shared_with_other_fluid, protein_fluid_class,
  bf1_status, bf1_assay, bf1_assay_match, bf1_beta, bf1_se, bf1_p,
  mr_instrumented, n_diseases_mr_tested, n_diseases_coloc_tested, n_diseases_joint
)]
setorder(s1_out, fluid, gene, chr, pos)
s1_out[p > 0 & p < 1e-307, p := 1e-307]
s1_nov <- add_novelty(s1_out, file.path(OUT_DIR, "07_novelty_credible_sets.csv.gz"))
if (is.null(s1_nov)) {
  warning("S1 written without the novelty columns (credible sets changed since 07b ran); ",
          "run 07b_novelty_scan.R next", call. = FALSE)
} else s1_out <- s1_nov
s1_w <- add_western(s1_out, file.path(OUT_DIR, "07c_western_replication.csv"))
if (is.null(s1_w)) {
  warning("S1 written without the Western replication columns (credible sets changed since 07c ran); ",
          "run 07c_western_replication.R next", call. = FALSE)
} else s1_out <- s1_w
fwrite(s1_out, out_s1)
message("Saved: ", out_s1, " (", nrow(s1_out), " credible-set SNPs, ",
        uniqueN(s1_out$cs_key), " credible sets, ",
        uniqueN(s1_out[, paste(fluid, ensembl_gene_id)]), " protein x fluid)")
message("  credible sets by fluid and cis/trans (is_cis, the manuscript definition):")
print(unique(s1_out[, .(cs_key, fluid, is_cis)])[, .N, by = .(fluid, is_cis)][
  order(fluid, -is_cis)])
message("  BioFINDER-1 replication status, per credible set:")
print(unique(s1_out[, .(cs_key, fluid, bf1_status)])[, .N, by = .(fluid, bf1_status)][
  order(fluid, -N)])

s2 <- copy(pair_dt)
s2 <- merge(s2, kept_key[, .(protein_assay, ensembl_gene_id, gwas_n)],
            by = "protein_assay", all.x = TRUE)

s2[!(mr_sig %in% TRUE), c("steiger_p", "steiger_correct") := NA]
s2[, steiger_pass := steiger_correct & steiger_p < 0.05]
if (s2[mr_sig %in% TRUE & is.na(steiger_pass), .N] > 0L)
  stop("MR-significant pairs without Steiger; the MR table predates 03's Steiger columns (2026-10-25)")

jl <- s2[joint_sig == TRUE, .(nf = uniqueN(fluid), fl = paste(sort(unique(fluid)),
                                                              collapse = "+")),
         by = .(gene, outcome_id)]
jl[, link_class := fcase(nf == 2L, "both fluids",
                         fl == "CSF", "CSF-only",
                         default = "plasma-only")]
s2 <- merge(s2, jl[, .(gene, outcome_id, link_class)],
            by = c("gene", "outcome_id"), all.x = TRUE)

shared_keys <- s2[both_tested == TRUE, .(nf = uniqueN(fluid)),
                  by = .(disease_category, gene)][nf == 2L,
                                                  .(disease_category, gene,
                                                    in_head_to_head = TRUE)]
s2 <- merge(s2, shared_keys, by = c("disease_category", "gene"), all.x = TRUE)
s2[is.na(in_head_to_head), in_head_to_head := FALSE]
s2 <- add_class(s2)

s2_out <- s2[, .(
  fluid, platform, protein_assay, gene, ensembl_gene_id, gwas_n, exposure_id,
  outcome_id, disease, disease_category,
  mr_status = status, mr_testable = mr_ok, n_ivs,
  mr_beta = ivw_b, mr_se = ivw_se, mr_p = ivw_p, mr_fdr, mr_sig,
  steiger_p, steiger_correct, steiger_pass,
  coloc_tested, coloc_pp4 = PP4, coloc_method, coloc_sig,
  protein_lead_snp = lead_snp, disease_lead_snp = o_lead, chr, pos,
  tested_by_both_methods = both_tested, joint_evidence = joint_sig,
  link_class, in_head_to_head, protein_fluid_class
)]
setorder(s2_out, -joint_evidence, disease_category, gene, fluid, outcome_id)
s2_sup <- s2_out[mr_sig == TRUE | coloc_sig == TRUE]
fwrite(s2_sup, out_s2)
message("Saved: ", out_s2, " (", nrow(s2_sup),
        " rows clearing MR FDR < 0.05 or PP4 > ", COLOC_PP4, ": ",
        s2_sup[mr_sig & coloc_sig, .N], " both, ",
        s2_sup[mr_sig & !coloc_sig, .N], " MR only, ",
        s2_sup[!mr_sig & coloc_sig, .N], " coloc only)")
if (WRITE_FULL_S2) {
  fwrite(s2_out, out_s2_full)
  message("Saved: ", out_s2_full, " (", nrow(s2_out), " tested rows)")
}

s3 <- fread(TISSUE)
s3 <- merge(s3, kept_key[, .(protein_assay, ensembl_gene_id, gwas_n)],
            by = "protein_assay", all.x = TRUE)
s3[, coloc_tested := status %chin% c("ok", "no_sig_coloc")]
s3[, coloc_sig := coloc_retained == TRUE & PP4 > COLOC_PP4]
s3 <- add_class(s3)
s3[, in_head_to_head := ensembl_gene_id %in% cis_both_genes]

s3_out <- s3[, .(
  fluid, platform, protein_assay, gene, ensembl_gene_id, gwas_n, exposure_id,
  resource, tissue, tissue_class, eqtl_ensg = ENSG, eqtl_gene = GENE,
  pqtl_cs_id = cs_id, is_cis, pqtl_lead_snp = lead_snp, eqtl_lead_snp = o_lead,
  chr, pos, coloc_status = status, coloc_primary = primary, coloc_tested, coloc_pp4 = PP4,
  coloc_method, coloc_sig, in_head_to_head, protein_fluid_class
)]
setorder(s3_out, -coloc_sig, resource, tissue_class, tissue, gene, fluid)
fwrite(s3_out, out_s3)
message("Saved: ", out_s3, " (", nrow(s3_out), " protein x tissue x fluid rows, ",
        s3_out[coloc_sig == TRUE, .N], " colocalizing at PP4 > ", COLOC_PP4, ")")
message("06 done")
