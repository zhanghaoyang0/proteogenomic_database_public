#!/usr/bin/env Rscript
# Clinical main figures from existing summary outputs only (split 2026-12-09).
# Fig. 6, 12_clinical_differences.png:
#   a     Spearman correlation of the genetic effect difference G with |z| of the clinical
#         association difference, one row per outcome with its 95% CI (12b; 1208-N1: no
#         average over outcomes)
#   b     proteins by the A/T stage at which their CSF level changes (Pichet Binette et al.
#         2024; 12f): Early, Core and Late in columns, rows as in a; median |z_CSF| - |z_plasma|
#         of the joint model with 95% bootstrap CI, stage against the other measured proteins
#         (12f_outcome_direction.csv); the stage schematic at the right (2026-12-12; heatmap and
#         G box plot dropped)
# Fig. 7, 12_clinical_examples.png: the three example proteins of 12f (1208-N3; pQTL detected
#   in CSF, in plasma, in both) in columns, CSF and plasma within each: a, lead pQTL effect in
#   each fluid (10a); b, baseline subcortical volume (coronal view, 8 of 32 regions; FDR < 0.05
#   outlined); c, mPACC trajectories; d, progression
#   12e_subcortical_regions.csv: all 32 subcortical regions of the three proteins (beta, SE,
#         P, FDR as outlined in Fig. 7b), the Supplementary Table; the Supplementary heatmap
#         figure was dropped for it (2026-12-11)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(ggrepel); library(sf); library(ggseg)
})
source("code/09_statistical_analysis/lib/brain_maps.R")
source("code/09_statistical_analysis/lib/fig_theme.R")   # theme_pgd, save_fig, p_expr
out_dir <- "output"
# PGD_FIG_DIR=tmp/proteogenomic_database draws a draft without touching output/figures/
FIG_DIR <- Sys.getenv("PGD_FIG_DIR", file.path(out_dir, "figures"))
rd <- function(f) fread(file.path(out_dir, f))
ba <- rd("11a_protein_brain_assoc.csv")
ct <- rd("11c_protein_clinical_assoc.csv")
tj <- rd("11c_protein_clinical_traj.csv")
sv <- rd("11c_protein_clinical_surv.csv")[outcome == "AD-CI"]
rk <- rd("11c_protein_clinical_risk.csv")[outcome == "AD-CI"]
pt <- rd("12f_tests.csv")
t12 <- rd("12b_tests.csv")
ex <- rd("12f_examples.csv")
genes <- ex$gene
stopifnot(length(genes) == 3)
# Lead pQTL of each example (the 10a signal 12b took for G): effect in each fluid's paired sample
fh <- rd("10a_fluid_heterogeneity.csv")[apoe_region == FALSE & !is.na(p_het) & gene %in% genes]
p_lead <- rd("S1_pqtl_finemapping.csv.gz")[is_cs_lead == TRUE, .(cs_key, p_disc = p)]
fh <- merge(fh, unique(p_lead, by = "cs_key"), by = "cs_key")[order(gene, p_disc)][, .SD[1], by = gene]
stopifnot(setequal(fh$gene, genes))
GROUP_LAB <- c(`Divergent, CSF signal` = "pQTL detected in CSF", `Divergent, plasma signal` = "pQTL detected in plasma",
               Shared = "pQTL detected in both")
stopifnot(all(ex$example_group %in% names(GROUP_LAB)))
stopifnot(all(genes %in% sub("__.*", "", ba$snp)), all(genes %in% sub("__.*", "", ct$snp)))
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
TXT_RISK <- 5.5 / .pt  # the numbers at risk under d
D_GAP <- 5  # pt between the CSF and plasma panels of one protein in c and d
PROT_GAP <- .07  # spacer between protein columns, relative to a column's width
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
surv_floor <- floor(sv[gene %in% genes, min(surv)] * 10) / 10   # lowest curve shown whole
curve <- function(g, progression = FALSE, show_y = TRUE) {
  if (progression) {
    d <- sv[gene == g]
    lab <- ct[gene == g & model == "Cox AD-CI, CU" & term == "g",
      # HR, then P (events: caption; one line held HR, P and events, too wide for a panel)
      .(fluid, l1 = sprintf('HR=="%.2f"', est), l2 = p_expr(p))]
    p <- ggplot(d, aes(years, surv, colour = level, fill = level)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .13, colour = NA) +
      geom_step(linewidth = .45) + coord_cartesian(xlim = c(0,6), ylim = c(surv_floor, 1)) +
      labs(y = "Free of Aβ+\nMCI or dementia")
  } else {
    d <- tj[gene == g]
    lab <- ct[gene == g & model == "mPACC, CU" & term == "years:g",
      # beta of the protein level x time term: mPACC change per year per SD of protein level
      .(fluid, l1 = sprintf('"\u03b2"[int]=="%s"', sub("-", "\u2212", sprintf("%.3f", est))),
               l2 = p_expr(p))]
    p <- ggplot(d, aes(years, fit, colour = level, fill = level)) +
      geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = .15, colour = NA) +
      geom_line(linewidth = .45) + coord_cartesian(xlim = c(0,6), ylim = mpacc_lim) + labs(y = "mPACC")
  }
  stopifnot(nrow(lab) == 2, uniqueN(d$fluid) == 2)
  # The statistics above each panel as its strip, so the y range is set by the curves alone:
  # HR and P on one line; beta_int (defined in the caption) and P on two, as one line cuts off
  # a P in scientific notation. Levels in fluid order keep CSF left of plasma. Axis lines on
  # every panel, labels on the outer ones only.
  lab <- lab[order(fluid)][, l1 := if (progression) paste0(l1, '*","~', l2) else l1]
  stopifnot(uniqueN(lab$l1) == 2)   # one panel per fluid
  d <- merge(d, lab[, .(fluid, l1, l2)], by = "fluid")
  d[, `:=`(l1 = factor(l1, levels = lab$l1), l2 = factor(l2, levels = unique(lab$l2)))]
  p$data <- d
  p <- p + facet_wrap(if (progression) ~ l1 else ~ l1 + l2, nrow = 1, labeller = label_parsed,
                      axes = "all", axis.labels = "margins") +
    scale_colour_manual(values = cols, name = "Protein level") +
    scale_fill_manual(values = cols, guide = "none") +
    labs(x = "Years from baseline") + base +
    # CSF and plasma of one protein a little apart (the risk row below uses the same gap)
    theme(panel.spacing.x = unit(D_GAP, "pt"))
  # One time axis for both rows (0-6 years, ticks every 2): the mPACC predictions stop at 5
  # years, where 11c's do, without extrapolation. Wider x padding, shared with the risk row
  # below, so its edge numbers sit under the ticks.
  p <- p + scale_x_continuous(breaks = RISK_T, expand = expansion(add = RISK_PAD))
  # strip.text.x, not strip.text: the final theme_pgd() resets strip.text to 7 pt
  p <- p + theme(strip.text.x = element_text(size = 5.5, colour = "grey20", margin = margin(.5, 0, 1.5, 0)),
                 # left and bottom axis lines only, light horizontal grid lines, none vertical
                 panel.border = element_blank(), axis.line = element_line(colour = "grey30", linewidth = .3),
                 panel.grid.major.x = element_blank(),
                 panel.grid.major.y = element_line(colour = "grey93", linewidth = .25))
  # the time axis title sits under the N at risk row (risk_row), right below the tick labels
  if (progression) p <- p + theme(axis.title.x = element_blank(),
                                  plot.margin = margin(5.5, 5.5, 0, 5.5))
  # the time axis is labelled once, under the progression row (both rows share it)
  if (!progression) p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  if (!show_y) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
                              axis.ticks.y = element_blank())
  font_layers(p)
}
# Protein over its CSF | plasma columns of c and d, ruled like a nested column title. Its
# panel is aligned by patchwork with the curve panels below, so the rule spans both.
# Example proteins are named in black, with their pQTL group under the name.
# Column header of one protein, one fixed block for every figure: the protein name, a rule
# halfway down, and the fluid names under each half, name and fluids equally far from the
# rule. The plots below carry no fluid titles of their own. FLUID_X: the centres of the CSF
# and plasma panels (the two halves, less the gap between them).
FLUID_X <- c(.245, .755)
# fluids = FALSE (Fig. 7): name and group above the rule only; the fluid names are the map
# titles, since the pQTL row under the header spans both fluids.
header <- function(g, fluids = TRUE) {
  y <- if (fluids) c(.88, .64, .45) else c(.8, .38, .04)   # name, group, rule
  p <- ggplot() +
    annotate("text", x = .5, y = y[1], label = g, size = 7 / .pt, fontface = "bold") +
    annotate("text", x = .5, y = y[2], label = GROUP_LAB[[ex[gene == g, example_group]]], size = 6 / .pt,
             colour = "grey30") +
    annotate("segment", x = .005, xend = .995, y = y[3], yend = y[3], linewidth = .3, colour = "grey30")
  if (fluids) p <- p + annotate("text", x = FLUID_X, y = .18, label = c("CSF", "Plasma"), size = 7 / .pt)
  font_layers(p + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void())
}
# Number at risk under each progression panel: the whole model sample (the curves are
# adjusted predictions for tertile medians, not observed groups), at the axis breaks.
RISK_T <- c(0, 2, 4, 6); RISK_PAD <- .5
n0 <- merge(rk[years == 0, .(snp, n_risk)], ct[model == "Cox AD-CI, CU" & term == "g", .(snp, n)], by = "snp")
stopifnot(nrow(n0) == uniqueN(sv$snp), n0$n_risk == n0$n, all(RISK_T %in% rk$years))
risk_row <- function(g, show_y = TRUE) {
  # One framed row of counts under each curve panel's x title. One row, all tertiles together:
  # the curves are model predictions, not observed groups.
  p <- ggplot(rk[gene == g & years %in% RISK_T], aes(years, 0, label = n_risk)) +
    geom_text(size = TXT_RISK, colour = "grey20") +
    # empty strips with no margin: the final theme_pgd() would restore an element_blank()
    facet_wrap(~fluid, nrow = 1, labeller = as_labeller(function(x) rep("", length(x)))) +
    coord_cartesian(xlim = c(0, 6), ylim = c(-1, 1), clip = "off") +   # 4-digit counts at the edges
    scale_x_continuous(expand = expansion(add = RISK_PAD)) +
    labs(x = "Years from baseline", y = "At risk (all)") + base +
    # "At risk (all)" level in the y-title column: one count for all participants
    theme(strip.text = element_text(margin = margin(0, 0, 0, 0)), panel.grid = element_blank(),
          panel.border = element_blank(),   # no frame round the counts
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title.y = element_text(angle = 0, vjust = .5), plot.margin = margin(0, 5.5, 0, 5.5),
          axis.title.x = element_text(margin = margin(t = 4)),
          panel.spacing.x = unit(D_GAP, "pt"))
  if (!show_y) p <- p + theme(axis.title.y = element_blank())
  font_layers(p)
}
# One title style for a, b and b's box plot: same size, plain, centred, little space below.
TITLE_TH <- element_text(size = 6, face = "plain", hjust = .5, margin = margin(b = 1))
# ---- a: one Spearman rho per outcome (12b) ------------------------------------------------
# rho of G with |z| of the clinical association difference, 95% CI; outcome order as in the
# Methods. Rows on one numeric axis with horizontal group headings (Baseline, Longitudinal),
# outcomes indented below them. None reaches the Bonferroni threshold (caption).
OUT_LAB <- c(HV = "Hippocampal volume", LV = "Lateral ventricle", ct_adsign_surfwt_lr = "AD-signature thickness",
             mPACC = "mPACC", `AD-CI` = "Aβ+ MCI or dementia")
# Progression is longitudinal too: two row groups.
AN_LAB <- c(baseline = "Baseline", longitudinal = "Longitudinal", progression = "Longitudinal")
# indent: white text, since ggtext collapses every kind of leading space
INDENT <- "<span style='color:white'>ww</span>"
fa <- copy(t12)
stopifnot(nrow(fa) == 8, all(fa$outcome %in% names(OUT_LAB)), all(fa$analysis %in% names(AN_LAB)))
fa[, an := AN_LAB[analysis]]
fa <- fa[order(match(an, unique(AN_LAB)), match(outcome, names(OUT_LAB)))]
stopifnot(identical(fa$an, rep(c("Baseline", "Longitudinal"), c(3, 5))))
# y from the top: heading, its outcomes, a gap, the next heading
fa[, y := c(10, 9, 8, 5.6, 4.6, 3.6, 2.6, 1.6)]
a_head <- data.table(y = c(11, 6.6), lab = c("Baseline", "Longitudinal"))
a_brk <- c(fa$y, a_head$y)
a_lab <- c(paste0(INDENT, OUT_LAB[fa$outcome]), a_head$lab)
pg <- ggplot(fa, aes(rho, y)) +
  geom_vline(xintercept = 0, linewidth = .3, colour = "grey60", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .35, colour = "grey30") +
  geom_point(size = 1.2, colour = "grey15") +
  scale_y_continuous(breaks = a_brk, labels = a_lab, limits = c(1.1, 11.5), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-.25, .25), breaks = c(-.2, 0, .2),
                     labels = function(x) sub("-", "−", format(x, drop0trailing = TRUE, trim = TRUE))) +
  labs(x = "Spearman ρ (95% CI)", y = NULL,
       title = "Correlation of genetic and clinical differences") + base +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = ggtext::element_markdown(hjust = 0, size = 6),
        # centred over the whole panel, outcome names included
        plot.title.position = "plot", plot.title = TITLE_TH)
pg <- font_layers(pg)
# ---- b: which fluid carries the clinical association, by A/T stage (2026-12-12) --------------
# Proteins grouped by the A/T stage at which their CSF level changes (Pichet Binette et al. 2024;
# 12f): one column per stage, rows as in a. Per outcome, the median of s = |z_CSF| - |z_plasma|
# of the joint model (> 0: CSF more strongly associated) with its 95% bootstrap CI, for the
# stage (colour) and for the other measured proteins (grey, repeated in every column); a filled
# stage point differs from Other at P < 0.05 (two-sided Wilcoxon, uncorrected; 12f_outcome_direction.csv).
STAGES <- c(Early = "Early", Core = "Core", Late = "Late (up or down)")   # label -> 12f group
dr <- rd("12f_outcome_direction.csv")
stopifnot(setequal(dr$group, c(STAGES, "Other")), nrow(dr) == 8 * 4,
          !anyDuplicated(dr[, .(analysis, outcome, group)]))
# the stage sizes are 12f's (the n of its G tests, which the text reads)
st_n <- merge(dr[group %in% STAGES, .(n = n[1]), by = group], pt[, .(group, n_pt = n)], by = "group")
stopifnot(nrow(st_n) == 3, st_n[, all(n == n_pt)])
dr[, y := fa$y[match(paste(analysis, outcome), paste(fa$analysis, fa$outcome))]]
stopifnot(!anyNA(dr$y))
strip_lab <- setNames(sprintf("<span style='color:%s'>%s</span> (%d)", STAGE_COL[names(STAGES)], names(STAGES),
                              st_n$n[match(STAGES, st_n$group)]), names(STAGES))
# each stage with its own copy of Other, the stage just above the row line and Other just below
bd <- rbindlist(lapply(names(STAGES), function(k) rbind(
  dr[group == STAGES[[k]]][, `:=`(col = k, who = "stage", yy = y + .2)],
  dr[group == "Other"][, `:=`(col = k, who = "Other", yy = y - .2)])))
bd[, `:=`(col = factor(col, levels = names(STAGES)), sig = (p_vs_other < 0.05) %in% TRUE)]
bd[, fill := fifelse(who == "Other", "grey60", fifelse(sig, STAGE_COL[as.character(col)], "white"))]
bd[, line := fifelse(who == "Other", "grey60", STAGE_COL[as.character(col)])]
pb <- ggplot(bd, aes(median_s, yy)) +
  geom_vline(xintercept = 0, linewidth = .3, colour = "grey60", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = line), height = 0, linewidth = .35) +
  geom_point(aes(fill = fill, colour = line), shape = 21, size = 1.2, stroke = .4) +
  scale_colour_identity() + scale_fill_identity() +
  facet_grid(. ~ col, labeller = as_labeller(strip_lab)) +
  scale_y_continuous(breaks = a_brk, labels = NULL, limits = c(1.1, 11.5), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 2, 4), labels = function(x) sub("-", "−", x)) +
  labs(x = "← Plasma stronger | CSF stronger →", y = NULL,
       title = "Fluid with the stronger clinical association") + base +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), axis.ticks.y = element_blank(),
        strip.background = element_blank(), strip.text.x = ggtext::element_markdown(size = 6, margin = margin(b = 1)),
        panel.spacing.x = unit(4, "pt"), plot.title = TITLE_TH)
pb <- font_layers(pb)
# How the stages are defined, drawn top to bottom (restored from before the 2026-12-09 split):
# the three A/T stages and the change(s) defining each group; also the key to the column colours.
stg <- data.table(y = c(3, 2, 1), lab = c("A−T−", "A+T−", "A+T+"),
                  fill = c("grey95", "grey88", "grey80"))
ps <- ggplot() +
  geom_tile(data = stg, aes(1, y, fill = fill), width = 1, height = .42, colour = NA) +
  scale_fill_identity() +
  geom_text(data = stg, aes(1, y, label = lab), size = TXT, colour = "grey20") +
  annotate("segment", x = 1, xend = 1, y = c(2.76, 1.76), yend = c(2.24, 1.24),
           colour = STAGE_COL[c("Early", "Late")],
           linewidth = .3, arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("text", x = 1.12, y = c(2.5, 1.5), label = c("Early", "Late"), hjust = 0,
           size = TXT, colour = STAGE_COL[c("Early", "Late")]) +
  annotate("segment", x = c(1.95, 1.85, 1.85), xend = c(1.95, 1.95, 1.95), y = c(2.5, 2.5, 1.5),
           yend = c(1.5, 2.5, 1.5), colour = STAGE_COL[["Core"]], linewidth = .3) +
  annotate("text", x = 2.05, y = 2, label = "Core\n(both)", hjust = 0, lineheight = .9,
           size = TXT, colour = STAGE_COL[["Core"]]) +
  # key to b's points below the stages: Other in grey; a filled stage point differs from Other
  annotate("point", x = .62, y = c(.05, -.35), shape = 21, size = 1.2, stroke = .4,
           colour = c("grey60", "grey30"), fill = c("grey60", "grey30")) +
  annotate("text", x = .8, y = c(.05, -.35), hjust = 0, size = 5.5 / .pt, colour = "grey20",
           label = c("Other proteins", "P < 0.05 vs. Other")) +
  coord_cartesian(xlim = c(.45, 3.1), ylim = c(-1.6, 4.4), expand = FALSE) + theme_void()
ps <- font_layers(ps)

# theme_pgd() first: the maps are wrapped below, where the outer `fig & theme_pgd()`
# does not reach, so without it they fall back to the default font.
theme_maps <- theme_pgd() + theme(plot.title = element_text(size = 7, face = "plain", hjust = .5,
                                                         margin = margin(t = -5, b = 9)),   # as far below the protein rule as the name is above it
  legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
  legend.key.width = unit(18, "pt"), legend.key.height = unit(5, "pt"))
# ---- c: baseline subcortical volume of the example proteins (all 32 regions in the table) --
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
# The 32 subcortical regions, bilateral ones once (rk) with their display name (lab), in the
# order of the Supplementary Table.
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
      labs(title = fl) + theme(plot.title = element_text(margin = margin(t = 2, b = 2))))
  ps
}
cor_l <- lapply(seq_along(genes), cor_maps)
cor_key <- cowplot::get_legend(cor_l[[1]][[1]] + theme(legend.position = "bottom", legend.direction = "horizontal",
  legend.box = "horizontal", legend.title = element_text(size = 6, vjust = .8),
  legend.key.width = unit(22, "pt"), legend.key.height = unit(5, "pt"), legend.spacing.x = unit(10, "pt")))
# All 32 subcortical regions of the three proteins, with the FDR of the maps (region_data), for
# the Supplementary Table (Fig. 7b draws the 8 regions of the coronal view).
hm <- rbindlist(lapply(genes, function(g) region_data(g, "subcortical volume", "cross-sectional", identity)))
hm[, `:=`(side = fifelse(grepl("^Left_", region), "Left", fifelse(grepl("^Right_", region), "Right", "")),
          rk = sub("^(Left|Right)_", "", region))]
stopifnot(nrow(hm) == 2 * length(genes) * 32, setequal(hm$rk, SUB_ROWS$rk), hm[, all(fit == "ok")])
hm[, structure := SUB_ROWS$lab[match(rk, SUB_ROWS$rk)]]
hm[, structure := trimws(paste(side, sub("^CC", "Corpus callosum,", structure)))]
hm[, structure := sub("^(Left|Right) ([A-Z])", "\\1 \\L\\2", structure, perl = TRUE)]
setorder(hm, gene, fluid)
hm[, ord := match(rk, SUB_ROWS$rk) * 3 + match(side, c("", "Left", "Right"))]
setorder(hm, gene, fluid, ord)
# Standardized beta (SD of volume per SD of protein, as the maps) and its SE (the raw SE on the
# same scale); P and FDR as the maps.
hm[, std_se := se * std_beta / beta]
stopifnot(hm[, all(is.finite(std_se) & std_se > 0)])
fwrite(hm[, .(gene, fluid, region = structure, freesurfer_region = region, n, std_beta, std_se,
              p, fdr)], file.path(out_dir, "12e_subcortical_regions.csv"))
# pQTL row of c: the lead signal's effect in each fluid (paired sample, 10a), 95% CI, one
# shared y range; the variant and effect allele as the panel title.
pq <- rbind(fh[, .(gene, fluid = "CSF", beta = beta_csf, se = se_csf)],
            fh[, .(gene, fluid = "Plasma", beta = beta_plasma, se = se_plasma)])
pq[, fluid := factor(fluid, levels = c("CSF", "Plasma"))]
pq_lim <- pq[, range(c(0, beta - 1.96 * se, beta + 1.96 * se))]
pqtl_row <- function(g, show_y = TRUE) {
  v <- fh[gene == g]
  p <- ggplot(pq[gene == g], aes(fluid, beta, colour = fluid)) +
    geom_hline(yintercept = 0, linewidth = .3, colour = "grey50") +
    geom_pointrange(aes(ymin = beta - 1.96 * se, ymax = beta + 1.96 * se), size = .25, linewidth = .4) +
    scale_colour_manual(values = FLUID_COL, guide = "none") +
    coord_flip(ylim = pq_lim) + scale_x_discrete(limits = c("Plasma", "CSF")) +
    labs(x = NULL, y = "pQTL \u03b2", title = sprintf("%s-%s", v$snp, v$ea)) + base +
    theme(plot.title = element_text(size = 6, margin = margin(b = 1)), axis.title.x = element_text(size = 6))
  if (!show_y) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  font_layers(p)
}
# One panel c: protein headers and four columns (protein x fluid) shared by three rows, the
# coronal maps, mPACC and progression. Each map pair is spread over its two curve panels by a
# spacer (the maps keep their aspect); the maps' row title is drawn outside the first map, at
# the x of the curves' y titles, left of the structure names.
MAP_GAP <- .05
ROW_TTL_MM <- 15
cor_row2 <- function(i) {
  m <- lapply(cor_l[[i]], function(p) p + guides(fill = "none", linetype = "none"))
  if (i == 1) m[[1]] <- m[[1]] + annotation_custom(grid::textGrob("Baseline subcortical volume", rot = 90,
    x = unit(0, "npc") - unit(ROW_TTL_MM, "mm"), gp = grid::gpar(fontsize = 7, fontfamily = FIG_FAMILY)))
  wrap_plots(m[[1]], plot_spacer(), m[[2]], nrow = 1, widths = c(1, MAP_GAP, 1))
}
# a beside b on the same rows (b has no row labels of its own); the stage schematic at the right
pg <- pg + theme(plot.margin = margin(5.5, 10, 5.5, 0))
top <- pg + labs(tag = "a") + pb + labs(tag = "b") + ps + plot_layout(widths = c(.42, 1, .27))
# Fig. 6: a and b (author's choice 2026-12-09: the examples are Fig. 7)
save_fig(top & theme_pgd() & theme(plot.tag = element_text(size = 8, face = "bold")),
         FIG_DIR, "12_clinical_differences", 78)
# Fig. 7: the three proteins in columns; a, pQTL effects; b, baseline subcortical volume;
# c, mPACC; d, progression. Tags on the first protein's plot of each row.
cor_row_tag <- function(i, tag = NULL) {
  m <- lapply(cor_l[[i]], function(p) p + guides(fill = "none", linetype = "none"))
  if (!is.null(tag)) m[[1]] <- m[[1]] + labs(tag = tag) +
    theme(plot.tag.position = c(0, 1), plot.tag = element_text(size = 8, face = "bold"))
  if (i == 1) m[[1]] <- m[[1]] + annotation_custom(grid::textGrob("Baseline subcortical volume", rot = 90,
    x = unit(0, "npc") - unit(ROW_TTL_MM, "mm"), gp = grid::gpar(fontsize = 7, fontfamily = FIG_FAMILY)))
  wrap_plots(m[[1]], plot_spacer(), m[[2]], nrow = 1, widths = c(1, MAP_GAP, 1))
}
examples <- list(header(genes[1], FALSE), header(genes[2], FALSE), header(genes[3], FALSE),
                 pqtl_row(genes[1]) + labs(tag = "a"), pqtl_row(genes[2], FALSE), pqtl_row(genes[3], FALSE),
                 cor_row_tag(1, "b"), cor_row_tag(2), cor_row_tag(3), wrap_elements(full = cor_key),
                 curve(genes[1]) + labs(tag = "c"), curve(genes[2], show_y = FALSE), curve(genes[3], show_y = FALSE),
                 curve(genes[1], progression = TRUE) + labs(tag = "d"),
                 curve(genes[2], progression = TRUE, show_y = FALSE),
                 curve(genes[3], progression = TRUE, show_y = FALSE),
                 risk_row(genes[1]), risk_row(genes[2], show_y = FALSE), risk_row(genes[3], show_y = FALSE))
# Spacer columns (#) between the proteins, wider than the CSF-plasma gap inside one, so the
# three proteins read as groups.
fig7 <- wrap_plots(examples, design = "A#B#C\nD#E#F\nG#H#I\nJJJJJ\nK#L#M\nN#O#P\nQ#R#S",
                   widths = c(1, PROT_GAP, 1, PROT_GAP, 1),
                   heights = c(.2, .36, .62, .08, .6, .64, .12),
                   guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom", legend.box.spacing = unit(0, "pt"),
        plot.tag = element_text(size = 8, face = "bold"))
save_fig(fig7 & theme_pgd(), FIG_DIR, "12_clinical_examples", 145)
