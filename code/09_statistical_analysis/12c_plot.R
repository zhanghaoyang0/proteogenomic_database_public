#!/usr/bin/env Rscript
# Supplementary figure for section 12 (output/12_fluid_clinical.png), from the tables that
# code/09_statistical_analysis/local/12_fluid_clinical.R and 12b_fluid_clinical_summary.R write. Plotting only.
#   a  cross-fluid genetic effect difference (G) against cross-fluid clinical effect
#      heterogeneity (P), one point per protein
#   b  FDR-significant protein-outcome associations of CSF and of plasma levels, per outcome
#      (back-to-back bars on a square-root scale, 2026-11-26)
# Usage (repo root): Rscript code/09_statistical_analysis/12c_plot.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
source("code/09_statistical_analysis/lib/fig_theme.R")   # theme_pgd, save_fig, pt_size, p_expr
OUT_DIR <- "output"
pr <- fread(file.path(OUT_DIR, "12b_protein_summary.csv"))
tests <- fread(file.path(OUT_DIR, "12b_tests.csv"))
r <- fread(file.path(OUT_DIR, "12_fluid_clinical.csv"))

# Open axes, no panel boxes, as in the other figures (2026-11-12).
theme_fig <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        panel.border = element_blank(), axis.line = element_line(linewidth = .3, colour = "grey30"))

prim <- tests[test == "Spearman(G, P)" & P_def == "P"]
stopifnot(nrow(prim) == 1)
plain_num <- function(b) format(b, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)  # 0.001, not 1e-03
# One grey: the result is the overall (absent) correlation, not a contrast between the
# paired-fluid classes (2026-11-13; the classes were coloured before).
pa <- ggplot(pr, aes(G, P)) +
  geom_point(size = 0.9, alpha = 0.6, colour = "grey40") +
  scale_x_log10(labels = plain_num) + scale_y_log10(labels = plain_num) +
  # Top left is empty (few proteins have a small G and a large P); top right held points.
  # One line on a white fill without a frame, like the keys (lib/fig_theme.R legend_box).
  # A true minus sign: sprintf's "-" prints as a hyphen.
  annotate("label", x = 2 * min(pr$G), y = Inf, hjust = 0, vjust = 1.2, size = pt_size(6), parse = TRUE,
           family = FIG_FAMILY, fill = "white", border.colour = NA, linewidth = 0,
           label.padding = unit(1.5, "pt"),
           label = sprintf('"Spearman"~rho=="%s"*";"~~%s',
                           sub("^-", "\u2212", sprintf("%.2f", prim$estimate)), p_expr(prim$p))) +
  # Plain axis titles; the definitions (|z| of the CSF-plasma lead-pQTL difference, mean
  # z² of the association differences over 20 outcomes) are in the caption.
  # Plain-language titles (2026-11-13); the statistics (|z|, mean z²) are in the caption.
  labs(x = "Genetic effect difference between fluids",
       y = "Clinical association difference between fluids") +
  theme_fig

OUT_LAB <- c(HV = "Hippocampal volume", ILV = "Inferior lateral ventricle", mPACC = "mPACC",
             `AD-CI` = "Progression to Aβ+ MCI or dementia", ct_adsign_surfwt_lr = "AD-signature thickness",
             ct_frontal_surfwt_lr = "Frontal thickness", ct_lateralparietal_surfwt_lr = "Lateral parietal thickness",
             ct_lateraltemporal_surfwt_lr = "Lateral temporal thickness", ct_medialparietal_surfwt_lr = "Medial parietal thickness",
             ct_medialtemporal_surfwt_lr = "Medial temporal thickness", ct_occipital_surfwt_lr = "Occipital thickness")
cnt <- fread(file.path(OUT_DIR, "12b_single_fluid_counts.csv"))[, .(model, analysis, outcome, n = n_fdr)]   # 12b
cnt[, fluid := fifelse(model == "CSF only", "CSF", "Plasma")]
if (length(setdiff(cnt$outcome, names(OUT_LAB)))) stop("outcome without a label: ", setdiff(cnt$outcome, names(OUT_LAB))[1])
cnt[, outcome := factor(OUT_LAB[outcome], levels = rev(OUT_LAB))]
cnt[, analysis := factor(analysis, levels = c("baseline", "longitudinal", "progression"),
                         labels = c("Baseline", "Change", "Progression"))]
# Back-to-back bars (2026-11-26; a shaded count grid before): CSF to the left, plasma to the
# right, on a square-root scale so the 399 of inferior lateral ventricle does not flatten the
# single-digit counts; a zero draws no bar and no number. No title: FDR < 0.05 and the number
# of proteins tested are in the caption.
cnt[, x := fifelse(fluid == "CSF", -1, 1) * sqrt(n)]
XB <- c(0, 10, 100, 400)
xl <- sqrt(max(XB)) * 1.24   # room for the 399 label left of the longest bar
# All rows from cnt (zeros included, so an outcome with no association keeps its row); bars
# and numbers only where n > 0.
pb <- ggplot(cnt, aes(x, outcome, fill = fluid)) +
  geom_blank() +   # keeps the all-zero outcome rows in the free-y facets
  geom_vline(xintercept = c(-sqrt(XB[-1]), sqrt(XB[-1])), colour = "grey90", linewidth = .25, linetype = "dashed") +
  geom_col(data = cnt[n > 0], width = .68) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .3) +
  geom_text(data = cnt[n > 0], aes(x = x + fifelse(fluid == "CSF", -.4, .4), label = n, hjust = fifelse(fluid == "CSF", 1, 0)),
            size = pt_size(5.8), family = FIG_FAMILY, colour = "grey15") +
  scale_fill_manual(values = FLUID_COL, guide = "none") +
  scale_x_continuous(breaks = c(-rev(sqrt(XB[-1])), sqrt(XB)), labels = c(rev(XB[-1]), XB),
                     limits = c(-xl, xl), expand = c(0, 0)) +
  scale_y_discrete(drop = TRUE) +
  # Block names above their rows.
  ggforce::facet_col(~ analysis, scales = "free_y", space = "free", strip.position = "top") +
  labs(x = "Associated proteins (square-root scale)", y = NULL) +
  theme_fig + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                    panel.grid = element_blank(), strip.text = element_text(hjust = 0, face = "bold"))
# Fluid headers over the two sides, in their colours (a row of its own, aligned with pb).
hd <- ggplot() +
  annotate("text", x = c(-xl, xl) / 2, y = 0, label = c("CSF", "Plasma"), colour = FLUID_COL[c("CSF", "Plasma")],
           size = pt_size(7), family = FIG_FAMILY, fontface = "bold") +
  scale_x_continuous(limits = c(-xl, xl), expand = c(0, 0)) + theme_void()
pb <- (hd + labs(tag = "b")) / pb + plot_layout(heights = c(.035, 1))

save_fig((pa + labs(tag = "a")) + pb + plot_layout(widths = c(1.5, 1)) &
           theme_pgd(), file.path(OUT_DIR, "figures"), "12_fluid_clinical", 88)
