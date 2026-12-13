#!/usr/bin/env Rscript
# 05_protein_disease.png and 05_supp_disease.png.
# Plotting only; every table read here is written by 05a_disease_data.R,
# 05i_case_data.R, 05b_drug_support.py, 05d_link_matrix.R and 05f_locus_data.R.
#
# Main figure (assembled at the end of this file):
#   panel a    neurological link matrix (05d_link_matrix.R, sourced)
#   panels b-c EGFR (CSF only) and GRN (both fluids) - Alzheimer disease locus panels
#              (05g_locus_plot.R, sourced)
#   panel d    drug evidence across CSF-only, plasma-only and shared genetic support
# Also built here: the category dumbbell (05_supp_disease.png) and the approved-drug
# table (named in the text).
#
# A module x disease-category enrichment of the joint proteins was tested as a network
# panel and dropped: nothing survives multiple testing (best CSF cell 4/75 Digestive
# in M4, p = 0.028, BH q = 1.0; best plasma module M1 OR 1.49, p = 0.053 on 368/780
# genes). With 57 CSF and 113 plasma joint genes spread over 9 and 6 modules x 15
# categories, most cells are empty. The network figures stay separate.
#
# Only the joint MR + coloc evidence class is shown. MR alone dominates the counts
# (it tests every pair, while coloc is only attempted where there is a signal to
# colocalize), so a figure showing all three classes side by side is read as "MR
# finds more", which is a property of the two methods rather than of the biology.
# The joint class is also the one the text argues from.
#
# Output:
#   05_protein_disease.png, 05_supp_disease.png
# Usage:
#   Rscript code/09_statistical_analysis/05c_plot.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("code/09_statistical_analysis/lib/fig_theme.R")
source("code/09_statistical_analysis/lib/common.R")
OUT_DIR <- "output"

COLS <- FLUID_COL
FLUIDS <- c("CSF", "Plasma")


s <- fread(file.path(OUT_DIR, "05a_disease_category_summary.csv"))
stopifnot(all(NON_CHAPTER_CLASSES %in% s$disease_category))
d <- s[evidence == "MR + coloc" & !disease_category %in% NON_CHAPTER_CLASSES,
       .(fluid, disease_category, analysis,
         n = n_unique_proteins, n_tested = n_tested_genes)]
ANALYSIS_LAB <- c(`Head-to-head` = "Head-to-head", `All testable` = "All tested")
stopifnot(all(d$analysis %in% names(ANALYSIS_LAB)))
d[, analysis := factor(ANALYSIS_LAB[analysis], levels = ANALYSIS_LAB)]
d <- merge(CJ(fluid = FLUIDS, disease_category = unique(d$disease_category),
              analysis = levels(d$analysis)),
           d, by = c("fluid", "disease_category", "analysis"), all.x = TRUE)
d[, analysis := factor(analysis, levels = ANALYSIS_LAB)]
d[is.na(n), n := 0L]
d[is.na(n_tested), n_tested := 0L]
d[, rate := fifelse(n_tested > 0, 100 * n / n_tested, NA_real_)]

ord <- d[analysis == "All tested",
         .(m = mean(rate, na.rm = TRUE)), by = disease_category][order(m)]$disease_category
MIN_TESTED <- 10
small_cat <- d[analysis == "All tested", .(n = min(n_tested)), by = disease_category][n < MIN_TESTED, disease_category]
message("Fig. 5a: categories not drawn (< ", MIN_TESTED, " tested proteins in a fluid): ",
        paste(small_cat, collapse = ", "))
d <- d[!disease_category %in% small_cat]
d[, disease_category := factor(disease_category, levels = setdiff(ord, small_cat))]

d[, fluid := factor(fluid, levels = FLUIDS)]

base_theme <- theme_bw(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    axis.title.x = element_text(size = 7),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.margin = margin(t = -2),
    strip.background = element_blank(),
    plot.title = element_text(face = "plain", hjust = 0.5)
  )

seg <- dcast(d, disease_category + analysis ~ fluid, value.var = c("n", "rate"))
seg_plot <- seg[is.finite(rate_CSF) & is.finite(rate_Plasma)]
seg_plot[, disease_category := factor(disease_category, levels = levels(d$disease_category))]

d[, XMAX := max(rate, na.rm = TRUE), by = analysis]
d[, `:=`(PAD = 0.05 * XMAX, LAB_W = 0.22 * XMAX)]
d[, `:=`(lab_x = fifelse(fluid == "CSF", -PAD, XMAX + PAD),
         lab_hjust = fifelse(fluid == "CSF", 1, 0),
         lab = fifelse(n_tested > 0, sprintf("%d/%d", n, n_tested), "\u2014"))]

p_cat <- ggplot(d, aes(rate, disease_category)) +
  geom_segment(data = seg_plot, inherit.aes = FALSE,
               aes(x = rate_CSF, xend = rate_Plasma,
                   y = disease_category, yend = disease_category),
               colour = "grey70", linewidth = 0.5) +
  geom_point(data = d[is.finite(rate)], aes(colour = fluid), size = 1.5) +
  geom_text(aes(x = lab_x, label = lab, colour = fluid, hjust = lab_hjust),
            size = pt_size(5.5), show.legend = FALSE, family = FIG_FAMILY) +
  scale_colour_manual(values = COLS, name = NULL) +
  scale_x_continuous(breaks = scales::pretty_breaks(4),
                     expand = expansion(mult = 0.26)) +
  facet_wrap(~ analysis, nrow = 1, scales = "free_x") +
  labs(x = "Proteins supported by MR and colocalization (% of tested proteins)",
       y = NULL) +
  base_theme +
  theme(legend.position = "bottom",
        legend.justification = "center",
        legend.direction = "horizontal",
        axis.ticks.length = unit(2, "pt"),
        axis.text.x = element_text(margin = margin(t = 1)))

db <- fread(file.path(OUT_DIR, "05b_drug_by_fluid_support.csv"))
support_levels <- c("CSF-supported only", "Plasma-supported only", "Supported in both")
db[, `:=`(support_class = factor(support_class, levels = rev(support_levels)),
          drug_evidence = factor(drug_evidence,
                                 levels = c("Clinical-stage drug", "Approved drug")))]
if (!setequal(levels(db$support_class), rev(support_levels)) ||
    !setequal(levels(db$drug_evidence), c("Clinical-stage drug", "Approved drug")))
  stop("unexpected drug-support classes")
pe <- merge(fread(file.path(OUT_DIR, "05a_disease_pair_evidence_tested.csv.gz"),
                  select = c("protein_assay", "outcome_id", "fluid", "joint_sig"))[joint_sig %in% TRUE],
            fread(file.path(OUT_DIR, "00_kept_assays.csv"), select = c("protein_assay", "ensembl_gene_id")),
            by = "protein_assay")
pe <- pe[, .(ensembl_gene_id = unlist(strsplit(ensembl_gene_id, ",", fixed = TRUE))),
         by = .(protein_assay, outcome_id, fluid)]
pe <- pe[, .(support_class = if (uniqueN(fluid) == 2L) "Supported in both"
                             else if (fluid[1] == "CSF") "CSF-supported only" else "Plasma-supported only"),
         by = .(ensembl_gene_id, outcome_id)][, .N, by = support_class]
chk <- merge(pe, db[drug_evidence == "Clinical-stage drug",
                    .(support_class = as.character(support_class), n_pairs = n_pairs + n_not_evaluable)],
             by = "support_class", all = TRUE)
if (chk[, anyNA(N) || anyNA(n_pairs) || any(N != n_pairs)]) {
  print(chk)
  stop("05b drug classes do not match the current 05a supported pairs; rerun 05b_drug_support.py")
}
dw <- dcast(db, support_class ~ drug_evidence, value.var = c("n_with_drug", "n_pairs"))
setnames(dw, c("support_class", "n_clin", "n_appr", "n", "n_dup"))
stopifnot(dw[, all(n == n_dup & n_appr <= n_clin)])
CLS_LAB <- c(`CSF-supported only` = "CSF only", `Plasma-supported only` = "Plasma only",
             `Supported in both` = "Both")
ds <- fread(file.path(OUT_DIR, "05b_drug_supported.csv"))[supported == TRUE]
ds[, support_class := fifelse(supported_csf & !supported_plasma, "CSF-supported only",
                      fifelse(!supported_csf & supported_plasma, "Plasma-supported only",
                              "Supported in both"))]
ds[, part := fcase(drug_stage >= 3L, "Same disease",
                   approved_drugs_any_indication != "", "Other disease", default = NA_character_)]
dc <- ds[!is.na(part), .N, by = .(support_class, part)]
dc <- dcast(dc, support_class ~ part, value.var = "N", fill = 0L)
dw <- merge(dw, dc, by = "support_class", all.x = TRUE)
for (k in c("Same disease", "Other disease")) set(dw, which(is.na(dw[[k]])), k, 0L)
stopifnot(dw[, all(`Same disease` == n_clin)], dw[, all(`Same disease` + `Other disease` <= n)])
dw[, support_label := factor(CLS_LAB[as.character(support_class)], levels = rev(CLS_LAB))]
ROW_COL <- c(`CSF only` = FLUID_COL[["CSF"]], `Plasma only` = FLUID_COL[["Plasma"]], Both = "grey35")
D_MAX <- 20
dw[, row_lab := sprintf("%s<br><span style='font-size:5pt'>(n = %d)</span>", support_label, n)]
dl <- melt(dw, id.vars = c("support_label", "row_lab", "n"),
           measure.vars = c("Same disease", "Other disease"), variable.name = "part", value.name = "k")
dl[, `:=`(pct = 100 * k / n,
          part = factor(part, levels = c("Same disease", "Other disease"),
                        labels = c("Drug for the same disease\n(Phase I+)",
                                   "Drug approved for\nanother disease")),
          row_lab = factor(row_lab, levels = dw[order(support_label), row_lab]))]
stopifnot(nrow(dl) == 6, dl[, all(pct < D_MAX - 5)])
ROW_COL2 <- setNames(ROW_COL[as.character(dw$support_label)], dw$row_lab)
p_drug <- ggplot(dl, aes(pct, row_lab, fill = row_lab)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%s%% (%d)", formatC(pct, format = "f", digits = 1), k)),
            hjust = -0.12, size = pt_size(5.5), family = FIG_FAMILY) +
  facet_wrap(~ part, nrow = 1) +
  scale_fill_manual(values = ROW_COL2, guide = "none") +
  scale_x_continuous(limits = c(0, D_MAX), breaks = seq(0, D_MAX, 5),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Protein\u2013disease associations (%)", y = NULL) +
  base_theme +
  theme(panel.grid.major = element_blank(), axis.ticks.length = unit(2, "pt"),
        axis.text.y = ggtext::element_markdown(size = 6, lineheight = .9, hjust = 1), strip.background = element_blank(),
        strip.text = element_text(size = 6.2, lineheight = 0.9), panel.spacing.x = unit(10, "pt"))




load_panels <- function(file) {
  e <- new.env()
  e$PANEL_EXPORT_ONLY <- TRUE
  sys.source(file.path("code/09_statistical_analysis", file), envir = e)
  e
}
p_matrix <- load_panels("05d_link_matrix.R")$p_matrix
loc <- load_panels("05g_locus_plot.R")
p_b <- loc$case_column("EGFR")
p_c <- loc$case_column("GRN")
p_b[[1]] <- p_b[[1]] + labs(tag = "b")
p_c[[1]] <- p_c[[1]] + labs(tag = "c")
p_loci_new <- wrap_plots(p_b, p_c, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = 6),
        legend.title = element_text(size = 6), legend.key.size = unit(6, "pt"))
p_right <- wrap_plots(p_loci_new, wrap_elements(full = p_drug + theme_pgd() + theme(plot.margin = margin(10, 2, 1, 6))) +
                        labs(tag = "d"), ncol = 1,
                      heights = c(1, 0.26))
p_dis <- wrap_plots(p_matrix + labs(tag = "a"), p_right, ncol = 2, widths = c(0.4, 0.6)) &
  theme(text = element_text(family = FIG_FAMILY),
        plot.tag = element_text(size = 8, face = "bold"))

if (!exists("PANEL_EXPORT_ONLY")) {
  save_fig(p_dis, file.path(OUT_DIR, "figures"), "05_protein_disease", 168)
  save_fig(p_cat + theme_pgd(), file.path(OUT_DIR, "figures"), "05_supp_disease", 95)
  message("Categories: ", uniqueN(d$disease_category),
          "; joint proteins CSF ", d[fluid == "CSF", sum(n)],
          ", plasma ", d[fluid == "Plasma", sum(n)])
}
