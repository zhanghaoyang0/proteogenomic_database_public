#!/usr/bin/env Rscript
# Supplementary figure for section 12 (output/12_fluid_clinical.png), from the tables that
# code/09_statistical_analysis/local/12_fluid_clinical.R and 12b_fluid_clinical_summary.R write. Plotting only.
#   (the G-vs-P scatter moved to main Fig. 6a, 12e, on 2026-11-26)
#   FDR-significant protein-outcome associations of CSF and of plasma levels, per outcome
#      (back-to-back bars on a square-root scale, 2026-11-26)
# Usage (repo root): Rscript code/09_statistical_analysis/12c_plot.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
source("code/09_statistical_analysis/lib/fig_theme.R")   # theme_pgd, save_fig, pt_size, p_expr
OUT_DIR <- "output"
r <- fread(file.path(OUT_DIR, "12_fluid_clinical.csv"))

# Open axes, no panel boxes, as in the other figures (2026-11-12).
theme_fig <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        panel.border = element_blank(), axis.line = element_line(linewidth = .3, colour = "grey30"))

OUT_LAB <- c(HV = "Hippocampal volume", ILV = "Inferior lateral ventricle", mPACC = "mPACC",
             `AD-CI` = "Incident Aβ+ MCI or dementia", ct_adsign_surfwt_lr = "AD-signature thickness",
             ct_frontal_surfwt_lr = "Frontal thickness", ct_lateralparietal_surfwt_lr = "Lateral parietal thickness",
             ct_lateraltemporal_surfwt_lr = "Lateral temporal thickness", ct_medialparietal_surfwt_lr = "Medial parietal thickness",
             ct_medialtemporal_surfwt_lr = "Medial temporal thickness", ct_occipital_surfwt_lr = "Occipital thickness")
cnt <- fread(file.path(OUT_DIR, "12b_single_fluid_counts.csv"))[, .(model, analysis, outcome, n = n_fdr)]   # 12b
cnt[, fluid := fifelse(model == "CSF only", "CSF", "Plasma")]
if (length(setdiff(cnt$outcome, names(OUT_LAB)))) stop("outcome without a label: ", setdiff(cnt$outcome, names(OUT_LAB))[1])
cnt[, outcome := factor(OUT_LAB[outcome], levels = rev(OUT_LAB))]
cnt[, analysis := factor(analysis, levels = c("baseline", "longitudinal", "progression"),
                         labels = c("Baseline", "Longitudinal change", "Disease progression"))]
# Back-to-back bars (2026-11-26; a shaded count grid before): CSF to the left, plasma to the
# right, on a square-root scale so the 399 of inferior lateral ventricle does not flatten the
# single-digit counts. A centered zero marks outcomes with no associations in either fluid.
cnt[, x := fifelse(fluid == "CSF", -1, 1) * sqrt(n)]
zero_rows <- cnt[, .(both_zero = all(n == 0) && uniqueN(fluid) == 2L),
                 by = .(analysis, outcome)][both_zero == TRUE]
XB <- c(0, 10, 25, 100, 400)
xl <- sqrt(max(XB)) * 1.24   # room for the 399 label left of the longest bar
# All rows from cnt (zeros included, so an outcome with no association keeps its row); bars
# and numbers only where n > 0.
pb <- ggplot(cnt, aes(x, outcome, fill = fluid)) +
  geom_blank() +   # keeps the all-zero outcome rows in the free-y facets
  geom_vline(xintercept = c(-sqrt(XB[-1]), sqrt(XB[-1])), colour = "grey94", linewidth = .25) +
  geom_col(data = cnt[n > 0], width = .68) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .3) +
  geom_text(data = cnt[n > 0], aes(x = x + fifelse(fluid == "CSF", -.4, .4), label = n, hjust = fifelse(fluid == "CSF", 1, 0)),
            size = pt_size(5.8), family = FIG_FAMILY, colour = "grey15") +
  geom_label(data = zero_rows, aes(x = 0, y = outcome, label = "0"), inherit.aes = FALSE,
             fill = "white", colour = "grey55", linewidth = 0, label.padding = unit(.1, "lines"),
             size = pt_size(5.8), family = FIG_FAMILY) +
  scale_fill_manual(values = FLUID_COL, guide = "none") +
  scale_x_continuous(breaks = c(-rev(sqrt(XB[-1])), sqrt(XB)), labels = c(rev(XB[-1]), XB),
                     limits = c(-xl, xl), expand = c(0, 0)) +
  scale_y_discrete(drop = TRUE) +
  # Block names above their rows.
  ggforce::facet_col(~ analysis, scales = "free_y", space = "free", strip.position = "top") +
  labs(x = "Number of associated proteins (square-root scale)", y = NULL) +
  theme_fig + theme_pgd() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(), panel.spacing.y = unit(3, "pt"),
        strip.text = element_text(size = 6, hjust = 0, margin = margin(2, 0, 2, 0)))
# Fluid headers over the two sides, in black (a row of its own, aligned with pb).
hd <- ggplot() +
  annotate("text", x = c(-xl, xl) / 2, y = 0, label = c("CSF", "Plasma"), colour = "black",
           size = pt_size(7), family = FIG_FAMILY) +
  scale_x_continuous(limits = c(-xl, xl), expand = c(0, 0)) + theme_void()
pb <- hd / pb + plot_layout(heights = c(.035, 1))

save_fig(pb, file.path(OUT_DIR, "figures"), "12_fluid_clinical", 88, width_mm = 110)
