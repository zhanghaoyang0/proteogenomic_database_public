#!/usr/bin/env Rscript
# Data for 01_pqtl_architecture.png and 09_supp_replication.png a. Analysis only: this script reads the
# raw pQTL and replication inputs and writes tidy per-panel tables; 01d_plot.R
# draws from those tables and never touches the raw inputs. The hotspot tables are
# prepared by 01b_hotspot_data.R.
# Outputs:
#   01_pqtl_pos_summary.csv        - lead / credible-set counts per assay (per platform)
#                                    (`set` column: "all assays" per assay, and
#                                    "deduped assays" on the deduped protein set)
#   01a_fig1_map.csv               - one row per plotted credible set (the map)
#   01a_fig1_chr_prop.csv          - CSF/plasma proportion per variant chromosome (the strip)
#   01a_fig1_replication.csv       - BF2 vs BF1 sentinel effect sizes (09_supp_replication.png a, lib/repl_panel.R)
# Usage:
#   Rscript code/09_statistical_analysis/01a_pqtl_data.R [out_dir]

suppressPackageStartupMessages(library(data.table))

DEFAULT_OUT <- "output"

args <- commandArgs(trailingOnly = TRUE)
OUT_DIR <- if (length(args) >= 1) args[1] else DEFAULT_OUT
summary_csv <- file.path(OUT_DIR, "01_pqtl_pos_summary.csv")

COHORT <- "bf2"
INFO_DIR <- "info/bf_protein"
ENSG_CSV <- file.path(INFO_DIR, "ensg", "assay_ensg.csv")
CLUMP_CSV <- file.path(INFO_DIR, "clump_lead_pqtl.csv.gz")
FINEMAP_CSV <- file.path(INFO_DIR, "finemap_lead_snps.csv")
REPL_TSV <- file.path(INFO_DIR, "replication", "bf1_targeted_replication.tsv.gz")
CS_REPL_TSV <- file.path(INFO_DIR, "replication", "cs_replication.tsv.gz")

source("code/09_statistical_analysis/lib/cs_signals.R")
source("code/09_statistical_analysis/lib/common.R")

classify_panel <- function(tag) list(platform = assay_platform(tag), fluid = assay_fluid(tag))

annot <- fread(
  ENSG_CSV,
  select = c("cohort", "tag", "protein_assay", "gene_chr", "gene_start")
)
annot <- unique(annot[cohort == COHORT], by = c("cohort", "protein_assay"))
annot[, c("platform", "fluid") := classify_panel(tag)]
annot <- annot[!is.na(fluid)]

prepare_signals <- function(d, variant_chr, variant_pos) {
  d <- merge(d, annot, by = c("cohort", "protein_assay"), all.x = TRUE)
  setnames(d, c(variant_chr, variant_pos), c("variant_chr", "variant_pos"))
  d[, `:=`(
    platform = factor(platform, levels = c("Olink", "NuLISA", "SomaLogic")),
    fluid = factor(fluid, levels = c("CSF", "Plasma")),
    cis_trans = factor(ifelse(is_cis, "cis", "trans"), levels = c("cis", "trans"))
  )]
  d
}

lead <- fread(
  CLUMP_CSV,
  select = c("cohort", "protein_assay", "SNP", "CHR", "BP", "is_cis")
)
lead <- prepare_signals(lead[cohort == COHORT], "CHR", "BP")

finemap <- fread(
  FINEMAP_CSV,
  select = c(
    "cohort", "protein_assay", "chr", "pos", "snp", "cs_id",
    "cs_size", "cs_purity", "max_pip", "is_cis"
  )
)
finemap <- distinct_signals(finemap[cohort == COHORT])
finemap <- prepare_signals(finemap, "chr", "pos")

autosomes <- as.character(1:22)

add_plot_coordinates <- function(d) {
  d[, plot_ok := as.character(variant_chr) %in% autosomes &
    as.character(gene_chr) %in% autosomes &
    !is.na(variant_pos) & !is.na(gene_start)]
  d[, `:=`(
    variant_linear = to_linear(variant_chr, variant_pos),
    gene_linear = to_linear(gene_chr, gene_start)
  )]
  d
}

lead <- add_plot_coordinates(lead)
finemap <- add_plot_coordinates(finemap)


kept_assays <- fread(file.path(OUT_DIR, "00_kept_assays.csv"))
finemap_fig <- finemap[paste(cohort, protein_assay) %in%
                       kept_assays[, paste(cohort, protein_assay)]]

map_d <- finemap_fig[plot_ok == TRUE & as.character(platform) != "SomaLogic",
                     .(protein_assay, fluid, cis_trans, variant_chr, variant_pos,
                       gene_chr, gene_start, variant_linear, gene_linear)]
fwrite(map_d, file.path(OUT_DIR, "01a_fig1_map.csv"))
message("Saved: 01a_fig1_map.csv (", nrow(map_d), " credible sets)")

prop_d <- map_d[as.character(variant_chr) %in% autosomes,
                .(n = .N), by = .(variant_chr, fluid)]
prop_d[, prop := n / sum(n), by = variant_chr]
fwrite(prop_d, file.path(OUT_DIR, "01a_fig1_chr_prop.csv"))

r_all <- fread(REPL_TSV)
cs_rep <- fread(CS_REPL_TSV, select = c("trait", "cs_id", "cs_lead_snp",
                                        "is_representative"))
r_all[, trait_key := paste(cohort, bf2_assay, sep = "__")]
n_submitted_raw <- nrow(r_all)
r_all <- merge(r_all, unique(cs_rep[, .(trait_key = trait, cs_id, cs_lead_snp)]),
               by = c("trait_key", "cs_id"))
rep_leads <- unique(cs_rep[is_representative == TRUE,
                           .(trait_key = trait, cs_lead_snp)])
rep_leads <- merge(rep_leads, reported_leads()[, .(trait_key = trait, cs_lead_snp)],
                   by = c("trait_key", "cs_lead_snp"))
r_all <- merge(r_all, rep_leads, by = c("trait_key", "cs_lead_snp"))
n_dedup <- nrow(r_all)
r_all <- r_all[paste(cohort, bf2_assay) %in% kept_assays[, paste(cohort, protein_assay)]]
message("submitted sentinels: ", n_submitted_raw, " -> ", n_dedup,
        " after credible-set dedup -> ", nrow(r_all), " on analyzed assays")

r_all[, fluid_lab := fifelse(fluid == "csf", "CSF", "Plasma")]
r_all[, cis_lab := fifelse(is_cis == TRUE, "cis", "trans")]
status <- unique(fread(CS_REPL_TSV, select = c("trait", "cs_lead_snp", "bf1_status",
                                               "direction_concordant")),
                 by = c("trait", "cs_lead_snp"))
setnames(status, "direction_concordant", "cs_concordant")
r_all <- merge(r_all, status, by.x = c("trait_key", "cs_lead_snp"),
               by.y = c("trait", "cs_lead_snp"), all.x = TRUE)
if (anyNA(r_all$bf1_status)) {
  stop(sum(is.na(r_all$bf1_status)), " submitted sentinels have no verdict in ",
       basename(CS_REPL_TSV), " -- rerun code/05_replication/04_credible_set_status.R")
}
r_all[, measured := assay_match_type != "not_measured_same_fluid"]
r_all[, testable := bf1_status %in% c("replicated", "tested, not replicated")]
r_all[, concordant := cs_concordant]
r_all[, passed := bf1_status == "replicated"]

funnel_cols <- function(d) d[, .(
  submitted = .N,
  measured_in_bf1 = sum(measured),
  testable = sum(testable),
  concordant = sum(concordant & testable, na.rm = TRUE),
  replicated = sum(passed & testable, na.rm = TRUE)
)]
funnel <- rbind(
  r_all[, funnel_cols(.SD), by = .(fluid_lab, cis_lab)],
  cbind(fluid_lab = "All", cis_lab = "", r_all[, funnel_cols(.SD)])
)
fwrite(funnel, file.path(OUT_DIR, "01a_replication_funnel.csv"))
message("Replication funnel (Table 1):")
print(funnel)

r_all[, maf := pmin(bf2_eaf, 1 - bf2_eaf)]
r_all[, neglog10p := -log10(pmax(bf2_p, 1e-300))]
r_all[, drop_reason := fcase(
  testable == TRUE, "testable",
  assay_match_type == "not_measured_same_fluid", "protein not measured in BF1",
  default = "sentinel absent from BF1 sumstats"
)]
attrition <- r_all[is.finite(maf), .(
  n = .N, median_maf = round(median(maf), 3),
  median_neglog10p = round(median(neglog10p), 1)
), by = .(fluid_lab, drop_reason)][order(fluid_lab, drop_reason)]
attrition_test <- rbindlist(lapply(c("CSF", "Plasma"), function(f) {
  d <- r_all[fluid_lab == f & is.finite(maf)]
  data.table(
    fluid_lab = f,
    maf_wilcox_p = signif(wilcox.test(maf ~ testable, data = d)$p.value, 3),
    neglog10p_wilcox_p = signif(wilcox.test(neglog10p ~ testable, data = d)$p.value, 3)
  )
}))
fwrite(merge(attrition, attrition_test, by = "fluid_lab", all.x = TRUE),
       file.path(OUT_DIR, "01a_replication_attrition.csv"))
message("Replication attrition (untested sentinels vs testable):")
print(attrition); print(attrition_test)

r <- r_all[testable == TRUE]
fwrite(r[, .(replication_id, fluid_lab, cis_lab, assay_match_type,
             bf2_beta, bf1_beta, bf1_p, concordant, passed)],
       file.path(OUT_DIR, "01a_fig1_replication.csv"))
message("Saved: 01a_fig1_replication.csv (", nrow(r), " testable sentinels, ",
        sum(r$passed), " replicated at P < 0.05)")

dedup_summary <- function(d, signal_label) {
  x <- merge(
    d[paste(cohort, protein_assay) %in% kept_assays[, paste(cohort, protein_assay)]],
    kept_assays[, .(cohort, protein_assay, ensembl_gene_id)],
    by = c("cohort", "protein_assay")
  )
  by_platform <- x[, .(n_signals = .N, n_cis = sum(is_cis), n_trans = sum(!is_cis),
                       n_proteins = uniqueN(ensembl_gene_id)), by = .(fluid, platform)]
  by_fluid <- x[, .(platform = "All", n_signals = .N, n_cis = sum(is_cis),
                    n_trans = sum(!is_cis), n_proteins = uniqueN(ensembl_gene_id)),
                by = .(fluid)]
  out <- rbind(by_platform, by_fluid, use.names = TRUE)
  out[, signal_type := signal_label]
  out[order(fluid, platform)]
}

dedup <- rbind(dedup_summary(lead, "clumped lead"),
               dedup_summary(finemap, "95% credible set"))
assayed <- rbind(
  kept_assays[, .(n_proteins = uniqueN(ensembl_gene_id)), by = .(fluid, platform)],
  kept_assays[, .(platform = "All", n_proteins = uniqueN(ensembl_gene_id)), by = .(fluid)],
  use.names = TRUE
)
assayed[, `:=`(signal_type = "assayed", n_signals = NA_integer_,
               n_cis = NA_integer_, n_trans = NA_integer_)]

dedup_out <- rbind(assayed, dedup, use.names = TRUE, fill = TRUE)[
  order(signal_type, fluid, platform)]
dedup_out[, set := "deduped assays"]
fwrite(dedup_out, summary_csv)
message("Saved summary: ", summary_csv, " (proteins assayed in both fluids: ",
        length(intersect(kept_assays[fluid == "CSF", ensembl_gene_id],
                         kept_assays[fluid == "Plasma", ensembl_gene_id])), ")")
