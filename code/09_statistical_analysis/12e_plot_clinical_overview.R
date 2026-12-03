#!/usr/bin/env Rscript
# Integrated clinical main figure from existing summary outputs only.
#   a     cross-fluid genetic effect difference against clinical association difference, one
#         point per protein (12b; moved here from Supplementary 12c on 2026-11-26)
#   b     proteins by the A/T stage at which their CSF level changes (Pichet Binette et al.
#         2024; 12f_pathology_proteins.R): clinical association difference, overall and by outcome type
#   c     NPTX2 and NCAM1 in CSF and plasma, shared columns: baseline subcortical volume
#         (coronal view, 8 of 32 regions; FDR < 0.05 outlined), mPACC trajectories, progression
#   Supplementary 12_brain_regions.png: shared protein x fluid columns; top, all 32
#         subcortical regions as heatmaps; bottom, longitudinal cortical thickness maps
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(ggrepel); library(sf); library(ggseg)
})
source("code/09_statistical_analysis/lib/brain_maps.R")
source("code/09_statistical_analysis/lib/fig_theme.R")   # theme_pgd, save_fig, p_expr
out_dir <- "output"
rd <- function(f) fread(file.path(out_dir, f))
ba <- rd("11a_protein_brain_assoc.csv")
ct <- rd("11c_protein_clinical_assoc.csv")
tj <- rd("11c_protein_clinical_traj.csv")
sv <- rd("11c_protein_clinical_surv.csv")[outcome == "AD-CI"]
rk <- rd("11c_protein_clinical_risk.csv")[outcome == "AD-CI"]
pp <- rd("12f_pathology_proteins.csv"); pt <- rd("12f_tests.csv")
g12 <- rd("12b_protein_summary.csv"); t12 <- rd("12b_tests.csv")
genes <- c("NPTX2", "NCAM1")
for (d in list(ba, ct, tj, sv, rk)) {
  d[, gene := sub("__.*", "", snp)]
  d[, fluid := factor(fifelse(grepl("csf", snp, ignore.case = TRUE), "CSF", "Plasma"),
                      levels = c("CSF", "Plasma"))]
}
# Tertiles on one sequential hue: blue and orange mean CSF and plasma in every other
# figure, and the brain maps use a blue-red diverging scale.
cols <- LEVEL_COL
ter <- c(`0` = "Low", `1` = "Middle", `2` = "High")
for (d in list(tj, sv)) d[, level := factor(ter[as.character(genotype)], levels = names(cols))]
# Drawn at the final size (183 mm wide): text 5-7 pt, panel letters 8 pt bold.
TXT <- 6 / .pt   # geom_text size for 6-pt text
TXT7 <- 6.3 / .pt  # the A/T schematic in b (smaller since a shares the row)
TXT_P <- 4.5 / .pt  # the P row of b, four long values side by side
TXT_STAT <- 5.9 / .pt  # the two-line statistics of d
D_GAP <- 12  # pt between the CSF and plasma panels of one protein in d
# font_layers() is in lib/fig_theme.R.
base <- theme_bw(base_size = 7) + theme(panel.grid.minor = element_blank(),
  strip.background = element_blank(), strip.text = element_text(size = 7),
  axis.text = element_text(size = 6), legend.text = element_text(size = 6),
  legend.title = element_text(size = 7), legend.key.height = unit(6, "pt"),
  plot.title = element_text(size = 7, face = "plain", hjust = .5), legend.position = "bottom",
  plot.tag = element_text(size = 8, face = "bold"))

# d and e are rows (one outcome each) of two protein blocks, CSF | plasma inside each block;
# the second block shares the first one's y range and drops its y axis text.
mpacc_lim <- tj[gene %in% genes & years <= 5, range(c(fit - 1.96 * se, fit + 1.96 * se))]
curve <- function(g, progression = FALSE, show_y = TRUE) {
  if (progression) {
    d <- sv[gene == g]
    lab <- ct[gene == g & model == "Cox AD-CI, CU" & term == "g",
      .(fluid, l1 = sprintf('HR=="%.2f"*","~%s', est, p_expr(p)), l2 = sprintf('"%d events"', events))]
    p <- ggplot(d, aes(years, surv, colour = level, fill = level)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .13, colour = NA) +
      geom_step(linewidth = .45) + coord_cartesian(xlim = c(0,6), ylim = c(.6,1)) +
      labs(y = "Free of Aβ+\nMCI or dementia")
  } else {
    d <- tj[gene == g]
    lab <- ct[gene == g & model == "mPACC, CU" & term == "years:g",
      # beta of the protein level x time term: mPACC change per year per SD of protein level
      .(fluid, l1 = sprintf('"\u03b2"[interaction]=="%s"', sub("-", "\u2212", sprintf("%.3f", est))),
               l2 = p_expr(p))]
    p <- ggplot(d, aes(years, fit, colour = level, fill = level)) +
      geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = .15, colour = NA) +
      geom_line(linewidth = .45) + coord_cartesian(xlim = c(0,6), ylim = mpacc_lim) + labs(y = "mPACC")
  }
  stopifnot(nrow(lab) == 2, uniqueN(d$fluid) == 2)
  # Bottom left, two lines (effect and P on c; HR and P, then events on d), left-aligned
  # at fixed data positions so both lines share one left edge. Translucent white fill without
  # a frame, so the text reads over the curves and the bands still show through.
  yl <- if (progression) c(.6, 1) else mpacc_lim
  lab[, `:=`(x = 0.05, y2 = yl[1] + .04 * diff(yl), y1 = yl[1] + .17 * diff(yl))]
  st <- function(y, l) geom_label(data = lab, aes(x = x, y = .data[[y]], label = .data[[l]]),
       inherit.aes = FALSE, parse = TRUE, hjust = 0, vjust = 0, size = TXT_STAT, colour = "grey20",
       fill = scales::alpha("white", .75), border.colour = NA, linewidth = 0,
       label.padding = unit(1, "pt"))
  p <- p + st("y2", "l2") + st("y1", "l1") +
    # Fluid strips on c only: the protein heads both rows (header() above c), and d keeps
    # c's columns, so its strips are empty.
    facet_wrap(~fluid, nrow = 1, labeller = as_labeller(function(x)
      rep("", length(x)))) +   # fluid names are the map titles above, shared by the column
    scale_colour_manual(values = cols, name = "Protein level") +
    scale_fill_manual(values = cols, guide = "none") +
    labs(x = "Years from baseline") + base +
    # CSF and plasma of one protein a little apart (the risk row below uses the same gap)
    theme(panel.spacing.x = unit(D_GAP, "pt"))
  # One time axis for both rows (0-6 years, ticks every 2): the mPACC predictions stop at 5
  # years, where 11c's do, without extrapolation. Wider x padding, shared with the risk row
  # below, so its edge numbers sit under the ticks.
  p <- p + scale_x_continuous(breaks = RISK_T, expand = expansion(add = RISK_PAD))
  p <- p + theme(strip.text = element_text(margin = margin(0, 0, 0, 0)))
  # the time axis title sits under the N at risk row (risk_row), right below the tick labels
  if (progression) p <- p + theme(strip.text = element_text(margin = margin(0, 0, 0, 0)),
                                  axis.title.x = element_blank(),
                                  plot.margin = margin(5.5, 5.5, 0, 5.5))
  # the time axis is labelled once, under the progression row (both rows share it)
  if (!progression) p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  if (!show_y) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
                              axis.ticks.y = element_blank())
  font_layers(p)
}
# Protein over its CSF | plasma columns of c and d, ruled like a nested column title. Its
# panel is aligned by patchwork with the curve panels below, so the rule spans both.
# One colour per example protein, for its point in a and its name over c's columns; neither
# blue/orange (fluids) nor the tertile blue/grey/red of c.
PROT_COL <- c(NPTX2 = "#7B3294", NCAM1 = "#1B7837")
# Column header of one protein, one fixed block for every figure: the protein name, a rule
# halfway down, and the fluid names under each half, name and fluids equally far from the
# rule. The plots below carry no fluid titles of their own. FLUID_X: the centres of the CSF
# and plasma panels (the two halves, less the gap between them).
FLUID_X <- c(.245, .755)
header <- function(g) font_layers(ggplot() +
  annotate("text", x = .5, y = .82, label = g, size = 7 / .pt, fontface = "bold",
           colour = if (g %in% names(PROT_COL)) PROT_COL[[g]] else "black") +
  annotate("segment", x = .005, xend = .995, y = .5, yend = .5, linewidth = .3, colour = "grey30") +
  annotate("text", x = FLUID_X, y = .18, label = c("CSF", "Plasma"), size = 7 / .pt) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void())
# Number at risk under each progression panel: the whole model sample (the curves are
# adjusted predictions for tertile medians, not observed groups), at the axis breaks.
RISK_T <- c(0, 2, 4, 6); RISK_PAD <- .5
n0 <- merge(rk[years == 0, .(snp, n_risk)], ct[model == "Cox AD-CI, CU" & term == "g", .(snp, n)], by = "snp")
stopifnot(nrow(n0) == uniqueN(sv$snp), n0$n_risk == n0$n, all(RISK_T %in% rk$years))
risk_row <- function(g, show_y = TRUE) {
  # One framed row of counts under each curve panel's x title. One row, all tertiles together:
  # the curves are model predictions, not observed groups.
  p <- ggplot(rk[gene == g & years %in% RISK_T], aes(years, 0, label = n_risk)) +
    geom_text(size = TXT, colour = "grey20") +
    # empty strips with no margin: the final theme_pgd() would restore an element_blank()
    facet_wrap(~fluid, nrow = 1, labeller = as_labeller(function(x) rep("", length(x)))) +
    coord_cartesian(xlim = c(0, 6), ylim = c(-1, 1)) +
    scale_x_continuous(expand = expansion(add = RISK_PAD)) +
    labs(x = "Years from baseline", y = "N at risk") + base +
    # "N at risk" level in the y-title column
    theme(strip.text = element_text(margin = margin(0, 0, 0, 0)), panel.grid = element_blank(),
          panel.border = element_blank(),   # no frame round the counts
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title.y = element_text(angle = 0, vjust = .5), plot.margin = margin(0, 5.5, 0, 5.5),
          axis.title.x = element_text(margin = margin(t = 4)),
          panel.spacing.x = unit(D_GAP, "pt"))
  if (!show_y) p <- p + theme(axis.title.y = element_blank())
  font_layers(p)
}
# ---- a: genetic against clinical between-fluid difference (12b) ------------------------
# One grey: the result is the overall (absent) correlation. Statistics (|z| of the
# CSF-plasma lead-pQTL difference, mean z^2 of the association differences) in the caption.
prim <- t12[test == "Spearman(G, P)" & P_def == "P"]
stopifnot(nrow(prim) == 1)
plain_num <- function(b) format(b, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
# The two proteins of c and d marked: both near the top (largest clinical differences),
# NPTX2 with a divergent pQTL signal and NCAM1 with one detected in both fluids.
ex12 <- g12[gene %in% genes]
stopifnot(nrow(ex12) == 2)
pg <- ggplot(g12, aes(G, P)) +
  geom_point(size = .6, alpha = .55, colour = "grey60", stroke = 0) +
  geom_point(data = ex12, aes(colour = gene), size = 1.5) +
  geom_text_repel(data = ex12, aes(label = gene, colour = gene), size = TXT, seed = 1,
                  min.segment.length = 0, segment.size = .2, box.padding = .3) +
  scale_colour_manual(values = PROT_COL, guide = "none") +
  scale_x_log10(labels = plain_num) + scale_y_log10(labels = plain_num) +
  # bottom left, clear of the marked proteins at the top; rho over P, two lines
  annotate("text", x = min(g12$G), y = min(g12$P) * c(2.2, 1.45), hjust = 0, vjust = 0, size = TXT,
           parse = TRUE,
           label = c(sprintf('"Spearman"~rho=="%s"', sub("^-", "\u2212", sprintf("%.2f", prim$estimate))),
                     p_expr(prim$p))) +
  labs(x = "Genetic difference", y = "Clinical difference") +   # short; defined in the caption
  base + theme(panel.grid.minor = element_blank())
pg <- font_layers(pg)
# ---- b: proteins by A/T stage ----------------------------------------------------------
# Stage names only: the schematic beside a defines them.
CAT <- c(Other = "Other", Early = "Early", Core = "Core", `Late, up` = "Late, up",
         `Late, down` = "Late, down")
stopifnot(setequal(pp$category, names(CAT)), all(names(CAT) %in% pt$group))
pp[, cat := factor(CAT[category], levels = CAT)]
pt <- pt[group %in% names(CAT)][, cat := factor(CAT[group], levels = CAT)]
xlab_n <- setNames(sprintf("%s\n(%d)", CAT, pt[match(names(CAT), group), n]), CAT)   # two lines: a shares the row
ymax <- max(pp$P)
# stage colour per box: Late up and down share the Late purple
cat_col <- setNames(c("grey60", STAGE_COL[c("Early", "Core", "Late", "Late")]), CAT)
pa <- ggplot(pp, aes(cat, P)) +
  geom_boxplot(aes(fill = cat), outlier.shape = NA, width = .55, linewidth = .3, colour = "grey30",
               alpha = .35) +
  geom_jitter(data = pp[category != "Other"], aes(colour = cat), width = .15, height = 0,
              size = .5, alpha = .8) +
  scale_fill_manual(values = cat_col, guide = "none") +
  scale_colour_manual(values = cat_col, guide = "none") +
  geom_text(data = pt[group != "Other"], aes(cat, ymax * 2, label = p_expr(p_P)), parse = TRUE,
            size = TXT_P, colour = "grey20", inherit.aes = FALSE) +
  # Above Other, in the P row: says what each group's P is tested against.
  annotate("text", x = 1, y = ymax * 2, label = 'italic(P)~"vs. Other"', parse = TRUE,
           size = TXT_P, colour = "grey20") +
  scale_y_log10(expand = expansion(mult = c(.05, .12))) + scale_x_discrete(labels = xlab_n) +
  labs(x = NULL, y = "Clinical difference") + base +   # as the y axis of a
  theme(panel.grid.major.x = element_blank())
# b: P within each outcome type (12f_outcome_tests.csv), Late up and down together; outlined
# cells differ from Other at P < 0.05.
OT <- c("Baseline structure", "Structural change", "Cognitive decline", "Progression")
GRP <- c("Other", "Early", "Core", "Late")
ot <- rd("12f_outcome_tests.csv")
stopifnot(setequal(ot$outcome_type, OT), setequal(ot$group, GRP), nrow(ot) == 16)
ot[, `:=`(outcome_type = factor(outcome_type, levels = rev(OT)), group = factor(group, levels = GRP),
          sig = (p_vs_other < 0.05) %in% TRUE)]
pb <- ggplot(ot, aes(group, outcome_type)) +
  geom_tile(aes(fill = median_P), colour = "white", linewidth = .6) +
  geom_tile(data = ot[sig == TRUE], fill = NA, colour = "grey15", linewidth = .25,
            width = .92, height = .88) +
  # white numbers on the darkest cells
  geom_text(aes(label = sprintf("%.1f", median_P), colour = median_P > 5), size = TXT) +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white"), guide = "none") +
  scale_fill_gradient(low = "white", high = STAGE_COL[["Core"]], trans = "log10") +
  scale_x_discrete(position = "bottom") +   # group sizes are on the boxplot axis
  scale_y_discrete(labels = function(x) sub(" ", "\n", x)) +   # two lines: a shares the row
  labs(x = NULL, y = NULL, title = "Median clinical difference") + base +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(margin = margin(b = 1)),
        legend.position = "none")   # each cell carries its value
pa <- font_layers(pa); pb <- font_layers(pb)
# How the groups were defined, drawn top to bottom beside a: the three A/T stages and the
# change(s) defining each group (vertical, so it needs no row of its own)
stg <- data.table(y = c(3, 2, 1), lab = c("A\u2212T\u2212", "A+T\u2212", "A+T+"),
                  fill = c("grey95", "grey88", "grey80"))
ps <- ggplot() +
  geom_tile(data = stg, aes(1, y, fill = fill), width = 1, height = .42, colour = NA) +
  scale_fill_identity() +
  geom_text(data = stg, aes(1, y, label = lab), size = TXT7, colour = "grey20") +
  annotate("segment", x = 1, xend = 1, y = c(2.76, 1.76), yend = c(2.24, 1.24),
           colour = STAGE_COL[c("Early", "Late")],
           linewidth = .3, arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("text", x = 1.12, y = c(2.5, 1.5), label = c("Early", "Late"), hjust = 0,
           size = TXT7, colour = STAGE_COL[c("Early", "Late")]) +
  annotate("segment", x = c(1.95, 1.85, 1.85), xend = c(1.95, 1.95, 1.95), y = c(2.5, 2.5, 1.5),
           yend = c(1.5, 2.5, 1.5), colour = STAGE_COL[["Core"]], linewidth = .3) +
  annotate("text", x = 2.05, y = 2, label = "Core\n(both)", hjust = 0, lineheight = .9,
           size = TXT7, colour = STAGE_COL[["Core"]]) +
  coord_cartesian(xlim = c(.45, 2.95), ylim = c(.7, 3.3), expand = FALSE) + theme_void()
ps <- font_layers(ps)

# theme_pgd() first: the maps are wrapped below, where the outer `fig & theme_pgd()`
# does not reach, so without it they fall back to the default font.
theme_maps <- theme_pgd() + theme(plot.title = element_text(size = 7, face = "plain", hjust = .5,
                                                         margin = margin(t = -5, b = 9)),   # as far below the protein rule as the name is above it
  legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
  legend.key.width = unit(18, "pt"), legend.key.height = unit(5, "pt"))
# ---- c: baseline subcortical volume of both proteins (Supplementary: cortical thickness) --
# Benjamini-Hochberg over all regions of an outcome in both fluids, per protein (the fluids
# are compared), before keeping the regions drawn; FDR < 0.05 outlined, no regions named.
# One colour scale per outcome, shared by both proteins and both fluids.
atlas_c <- aseg; atlas_c$data <- atlas_c$data[atlas_c$data$side == "coronal", ]
region_data <- function(g, m, a, to_lab) {
  d <- ba[gene == g & measure == m & analysis == a]
  stopifnot(nrow(d) > 0, uniqueN(d$fluid) == 2)
  d[, `:=`(label = to_lab(region), fdr = p.adjust(p, "BH"))]
  d
}
sub_lim <- ba[gene %in% genes & measure == "subcortical volume" & analysis == "cross-sectional",
              max(abs(std_beta), na.rm = TRUE)]
# All 32 regions as a heatmap, one per column of c (protein x fluid): rows are structures,
# bilateral ones as a left and a right cell, midline ones as one wide cell; every region is
# named and every FDR < 0.05 cell outlined (a coronal map showed only part of the regions,
# without names). Row names on the first column only, so the four align with the curves.
SUB_ROWS <- data.table(rk = c("Lateral_Ventricle", "Inf_Lat_Vent", "3rd_Ventricle", "4th_Ventricle",
    "Caudate", "Putamen", "Pallidum", "Accumbens_area", "Thalamus_Proper", "VentralDC",
    "Hippocampus", "Amygdala", "Cerebellum_Cortex", "Cerebellum_White_Matter", "Brain_Stem",
    "CC_Anterior", "CC_Mid_Anterior", "CC_Central", "CC_Mid_Posterior", "CC_Posterior"),
  # full names except the corpus callosum segments (CC, in the caption)
  lab = c("Lateral ventricle", "Inferior lateral ventricle", "Third ventricle", "Fourth ventricle",
    "Caudate", "Putamen", "Pallidum", "Accumbens", "Thalamus", "Ventral diencephalon",
    "Hippocampus", "Amygdala", "Cerebellar cortex", "Cerebellar white matter", "Brain stem",
    "CC anterior", "CC mid-anterior", "CC central", "CC mid-posterior", "CC posterior"))
# ---- c: coronal maps of the 8 structures in the coronal view, both proteins and fluids ---
# The structures are chosen by anatomy (all of the view, significant or not); FDR as for the
# full heatmap (Supplementary): BH over all 32 regions of the outcome in both fluids, per protein.
COR_NAMES <- c(`thalamus proper` = "Thalamus", `lateral ventricle` = "Lat. ventricle",
  hippocampus = "Hippocampus", putamen = "Putamen", amygdala = "Amygdala", `ventral DC` = "Ventral DC",
  pallidum = "Pallidum", caudate = "Caudate")
cor_ref <- unique(as.data.frame(atlas_c)[grepl("^Left-", as.data.frame(atlas_c)$label) &
  !is.na(as.data.frame(atlas_c)$region), c("label", "region")])
names(cor_ref) <- c("label", "text"); cor_ref$text <- COR_NAMES[cor_ref$text]
stopifnot(nrow(cor_ref) == 8, !anyNA(cor_ref$text))
cor_maps <- function(i) {
  d <- region_data(genes[i], "subcortical volume", "cross-sectional", to_aseg)
  ps <- lapply(c("CSF", "Plasma"), function(fl)
    brain(d[fluid == fl & label %in% atlas_c$data$label], atlas_c, sub_lim, fl, "Standardized \u03b2",
          outline = d[fluid == fl & fdr < 0.05, label],
          names = if (i == 1 && fl == "CSF") cor_ref else NULL) |>
      font_layers() + theme_maps +
      labs(title = NULL))   # fluid names are in the protein header
  ps
}
cor_l <- lapply(seq_along(genes), cor_maps)
cor_key <- cowplot::get_legend(cor_l[[1]][[1]] + theme(legend.position = "bottom", legend.direction = "horizontal",
  legend.box = "horizontal", legend.title = element_text(size = 6, vjust = .8),
  legend.key.width = unit(22, "pt"), legend.key.height = unit(5, "pt"), legend.spacing.x = unit(10, "pt")))
cor_row <- function(i) wrap_plots(lapply(cor_l[[i]], function(p) p + guides(fill = "none", linetype = "none")), nrow = 1)
# Supplementary heatmap of all 32 subcortical regions, one per column (protein x fluid), so it
# shares the column headers of the cortical maps below it: rows are structures (left and
# right cells for bilateral ones, one cell for midline ones), every region named, every
# FDR < 0.05 cell outlined.
hm <- rbindlist(lapply(genes, function(g) region_data(g, "subcortical volume", "cross-sectional", identity)))
hm[, `:=`(side = fifelse(grepl("^Left_", region), "L", fifelse(grepl("^Right_", region), "R", "M")),
          rk = sub("^(Left|Right)_", "", region))]
stopifnot(nrow(hm) == 4 * 32, setequal(hm$rk, SUB_ROWS$rk))
hm[, `:=`(y = match(rk, rev(SUB_ROWS$rk)),
          xmin = fcase(side == "R", 1, default = 0), xmax = fcase(side == "L", 1, default = 2),
          fill = pmax(pmin(std_beta, sub_lim), -sub_lim), sig = (fdr < 0.05) %in% TRUE)]
hm[, key2 := fifelse(sig, "FDR < 0.05", NA_character_)]
vheat <- function(g, fl, first) {
  d <- hm[gene == g & fluid == fl]
  p <- ggplot(d) +
    geom_rect(aes(xmin = xmin + .04, xmax = xmax - .04, ymin = y - .44, ymax = y + .44, fill = fill)) +
    geom_rect(data = d[sig == TRUE], aes(xmin = xmin + .04, xmax = xmax - .04, ymin = y - .44,
              ymax = y + .44, linetype = key2), fill = NA, colour = "grey5", linewidth = .32) +
    scale_fill_gradient2(low = BETA_COL[["low"]], mid = BETA_COL[["mid"]], high = BETA_COL[["high"]],
      midpoint = 0, limits = c(-sub_lim, sub_lim), name = "Standardized \u03b2",
      guide = guide_colourbar(order = 1, theme = theme(legend.frame = element_rect(colour = "grey30", linewidth = .25)))) +
    scale_linetype_manual(values = c(`FDR < 0.05` = "solid"), name = NULL, drop = FALSE,
      guide = guide_legend(order = 2, override.aes = list(fill = "white", linewidth = .32),
        theme = theme(legend.key.width = unit(7, "pt"), legend.key.height = unit(7, "pt")))) +
    scale_x_continuous(breaks = c(.5, 1.5), labels = c("L", "R"), position = "top", expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_len(nrow(SUB_ROWS)), labels = rev(SUB_ROWS$lab), expand = c(0, .1)) +
    labs(x = NULL, y = if (first) "Baseline subcortical volume" else NULL, title = NULL) + theme_maps +
    theme(panel.grid = element_blank(), panel.border = element_blank(), panel.background = element_blank(),
          axis.ticks = element_blank(), axis.text.x.top = element_text(size = 5.5, colour = "grey30"),
          axis.text.y = if (first) element_text(size = 6, colour = "grey15", margin = margin(r = 3)) else element_blank(),
          axis.title.y = element_text(size = 7, angle = 90, margin = margin(r = 4)),
          plot.title = element_text(size = 7, hjust = .5, margin = margin(t = 0, b = 2)),
          plot.margin = margin(0, 10, 0, 10))
  font_layers(p)
}
thick_lim <- ba[gene %in% genes & measure == "cortical thickness" & analysis == "longitudinal",
                max(abs(std_beta), na.rm = TRUE)]
THICK_TTL_MM <- 26   # offset of the Supplementary cortical row title, to sit under the heatmaps' title
thick_maps <- function(g, first = FALSE) {
  d <- region_data(g, "cortical thickness", "longitudinal", to_dk)
  m <- lapply(c("CSF", "Plasma"), function(fl)
    brain(d[fluid == fl], dk, thick_lim, fl, "Standardized \u03b2 per year",
          position = position_brain(hemi ~ side), outline = d[fluid == fl & fdr < 0.05, label]) |>
      font_layers() + theme_maps + labs(title = NULL))   # fluid titles on the heatmaps above
  # row title drawn outside the first map, at the x of the heatmaps' y title above
  if (first) m[[1]] <- m[[1]] + coord_sf(clip = "off") +
    annotation_custom(grid::textGrob("Cortical thickness change", rot = 90,
      x = unit(0, "npc") - unit(THICK_TTL_MM, "mm"), gp = grid::gpar(fontsize = 7, fontfamily = FIG_FAMILY)))
  wrap_plots(m, nrow = 1)
}
# A single grid aligns cognition and progression rows, including the legend space.
# One panel c: mPACC on top, progression with its number-at-risk row below; NPTX2 block
# left, NCAM1 right.
# Tag c on the header row, so the header sits right above the fluid strips.
# One panel c: the protein headers and four columns (protein x fluid) shared by three rows,
# brain maps, mPACC and progression.
# Anatomical reference beside the heatmaps: the coronal view uncoloured, its structures
# named once (anatomy only, not significance), so readers can place the heatmap rows.
ref_names <- unique(as.data.frame(atlas_c)[grepl("^Left-", as.data.frame(atlas_c)$label) &
  !is.na(as.data.frame(atlas_c)$region), c("label", "region")]); names(ref_names) <- c("label", "text")
ref_d <- data.table(label = ref_names$label, std_beta = 0, p = 0)
ref_names$text <- c(`thalamus proper` = "Thalamus", `lateral ventricle` = "Lat. ventricle",
  hippocampus = "Hippocampus", putamen = "Putamen", amygdala = "Amygdala", `ventral DC` = "Ventral DC",
  pallidum = "Pallidum", caudate = "Caudate")[ref_names$text]
stopifnot(!anyNA(ref_names$text))
# a few landmark structures, named outside the drawing on thin leaders (the heatmap names
# all regions); a caption says it is a reference, not a result
ref_names <- ref_names[ref_names$text %in% c("Lat. ventricle", "Caudate", "Thalamus", "Putamen", "Hippocampus"), ]
ref_map <- brain(ref_d, atlas_c, 1, NULL, "", label_ns = FALSE, names = ref_names,
                 max_labels = nrow(ref_names), outside = TRUE) |> font_layers()
ref_map <- ref_map + guides(fill = "none") + theme_maps + labs(caption = "Anatomical reference") +
  theme(plot.caption = element_text(size = 6, colour = "grey35", hjust = .5, margin = margin(t = 12)))
# One panel c: protein headers and four columns (protein x fluid) shared by three rows, the
# coronal maps, mPACC and progression. Each map pair is spread over its two curve panels by a
# spacer (the maps keep their aspect); the maps' row title is drawn outside the first map, at
# the x of the curves' y titles, left of the structure names.
MAP_GAP <- .12
ROW_TTL_MM <- 15
cor_row2 <- function(i) {
  m <- lapply(cor_l[[i]], function(p) p + guides(fill = "none", linetype = "none"))
  if (i == 1) m[[1]] <- m[[1]] + annotation_custom(grid::textGrob("Baseline subcortical volume", rot = 90,
    x = unit(0, "npc") - unit(ROW_TTL_MM, "mm"), gp = grid::gpar(fontsize = 7, fontfamily = FIG_FAMILY)))
  wrap_plots(m[[1]], plot_spacer(), m[[2]], nrow = 1, widths = c(1, MAP_GAP, 1))
}
clinical <- list(header(genes[1]) + labs(tag = "c"), header(genes[2]),
                 cor_row2(1), cor_row2(2), wrap_elements(full = cor_key),
                 curve(genes[1]), curve(genes[2], show_y = FALSE),
                 curve(genes[1], progression = TRUE),
                 curve(genes[2], progression = TRUE, show_y = FALSE),
                 risk_row(genes[1]), risk_row(genes[2], show_y = FALSE))
# axis_titles = "collect": one "Years from baseline" per row
bottom <- wrap_plots(clinical, design = "AB\nCD\nEE\nFG\nHI\nJK", heights = c(.17, 1, .2, .72, .72, .13),
                     guides = "collect",
                     axis_titles = "collect") &
  theme(legend.position = "bottom", legend.box.spacing = unit(0, "pt"))   # legend close to the risk row
# top and bottom nested, not wrapped: their tags then sit in the same column as c, and
# the final theme_pgd() reaches their text.
# one panel: b shares the group definitions drawn at its left
# free(type = "label"): a's x title sits under its own axis, not under b's two-line labels
# a sits left in its column, with a wider gap before b
pg <- pg + theme(axis.title.y = element_text(margin = margin(r = 1)),
                 plot.margin = margin(5.5, 26, 5.5, 0))
top <- (free(pg + labs(tag = "a"), type = "label")) + (ps + labs(tag = "b")) + pa + pb +
  plot_layout(widths = c(.7, .43, 1.32, .68))
fig <- wrap_plots(list(top, bottom), ncol = 1, heights = c(.44, 1.66)) &
  theme(plot.tag = element_text(size = 8, face = "bold"))
save_fig(fig & theme_pgd(), file.path(out_dir, "figures"), "12_clinical_integrated", 170)
# Supplementary: all 32 subcortical regions as the heatmap (Fig. 6c shows the coronal view)
# Supplementary: the two proteins' regional results under shared column headers (protein,
# then fluid): a, all 32 subcortical volumes (Fig. 6c shows the coronal view); b, cortical
# thickness change. Row titles at the left; the keys collected at the bottom.
# Each row's own key under it, in one line: the subcortical colour bar with the FDR outline,
# then the cortical colour bar (per year).
key_row <- function(p) wrap_elements(full = cowplot::get_legend(p + theme(
  legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
  legend.title = element_text(size = 6.5, vjust = .8), legend.key.width = unit(22, "pt"),
  legend.key.height = unit(5, "pt"), legend.text = element_text(size = 6),
  legend.spacing.x = unit(12, "pt"))))
heat_src <- vheat(genes[1], "CSF", TRUE)
stopifnot(hm[gene == genes[1] & fluid == "CSF", any(sig)])   # the source shows the FDR outline key
thick_src <- thick_maps(genes[1])[[1]]
nolegend <- function(p) p & theme(legend.position = "none")
brain_supp <- wrap_plots(list(header(genes[1]), header(genes[2]),
                              nolegend(wrap_plots(heat_src, vheat(genes[1], "Plasma", FALSE), nrow = 1)),
                              nolegend(wrap_plots(vheat(genes[2], "CSF", FALSE), vheat(genes[2], "Plasma", FALSE), nrow = 1)),
                              key_row(heat_src),
                              nolegend(thick_maps(genes[1], first = TRUE)), nolegend(thick_maps(genes[2])),
                              key_row(thick_src)),
                         design = "AB\nCD\nEE\nFG\nHH", heights = c(.1, 1, .08, .42, .08))   # header as tall as in Fig. 6c (about 8 mm)
save_fig(brain_supp & theme_pgd() & theme(legend.position = "none"), file.path(out_dir, "figures"), "12_brain_regions", 132)
