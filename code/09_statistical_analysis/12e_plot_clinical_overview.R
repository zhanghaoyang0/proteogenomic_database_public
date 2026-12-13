#!/usr/bin/env Rscript
# Clinical main figures from existing summary outputs only.
# Fig. 6, 12_clinical_differences.png:
#   a     Spearman correlation of the genetic effect difference G with |z| of the clinical
#         association difference, one row per outcome with its 95% CI (12b; no
#         average over outcomes)
#   b     proteins by the A/T stage at which their CSF level changes (Pichet Binette et al.
#         2024; 12f): Early, Core and Late in columns, rows as in a; median |z_CSF| - |z_plasma|
#         of the joint model with 95% bootstrap CI, stage against the other measured proteins
#         (12f_outcome_direction.csv)
#   above a and b, schematics: what a correlates (G from the lead-pQTL effects, |z_k| from the
#         joint clinical model; no causal arrows) and how b's stages are defined
# Fig. 7, 12_clinical_examples.png: the three example proteins of 12f (pQTL detected
#   in CSF, in plasma, in both) in columns, CSF and plasma within each: a, lead pQTL effect in
#   each fluid (10a); b, baseline subcortical volume (coronal view, 8 of 32 regions; FDR < 0.05
#   outlined); c, mPACC trajectories; d, progression
#   12e_subcortical_regions.csv: all 32 subcortical regions of the three proteins (beta, SE,
#         P, FDR as outlined in Fig. 7b), the Supplementary Table
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(ggrepel); library(sf); library(ggseg)
})
source("code/09_statistical_analysis/lib/brain_maps.R")
source("code/09_statistical_analysis/lib/fig_theme.R")
out_dir <- "output"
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
cols <- LEVEL_COL
ter <- c(`0` = "Low", `1` = "Middle", `2` = "High")
for (d in list(tj, sv)) d[, level := factor(ter[as.character(genotype)], levels = names(cols))]
TXT <- 6 / .pt
TXT_RISK <- 5.5 / .pt
D_GAP <- 5
PROT_GAP <- .07
base <- theme_bw(base_size = 7) + theme(panel.grid.minor = element_blank(),
  strip.background = element_blank(), strip.text = element_text(size = 7),
  axis.text = element_text(size = 6), legend.text = element_text(size = 6),
  legend.title = element_text(size = 7), legend.key.height = unit(6, "pt"),
  plot.title = element_text(size = 7, face = "plain", hjust = .5), legend.position = "bottom",
  plot.tag = element_text(size = 8, face = "bold"))

mpacc_lim <- tj[gene %in% genes & years <= 5, range(c(fit - 1.96 * se, fit + 1.96 * se))]
surv_floor <- floor(sv[gene %in% genes, min(surv)] * 10) / 10
curve <- function(g, progression = FALSE, show_y = TRUE) {
  if (progression) {
    d <- sv[gene == g]
    lab <- ct[gene == g & model == "Cox AD-CI, CU" & term == "g",
      .(fluid, l1 = sprintf('HR=="%.2f"', est), l2 = p_expr(p))]
    p <- ggplot(d, aes(years, surv, colour = level, fill = level)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .13, colour = NA) +
      geom_step(linewidth = .45) + coord_cartesian(xlim = c(0,6), ylim = c(surv_floor, 1)) +
      labs(y = "Free of Aβ+\nMCI or dementia")
  } else {
    d <- tj[gene == g]
    lab <- ct[gene == g & model == "mPACC, CU" & term == "years:g",
      .(fluid, l1 = sprintf('"\u03b2"[int]=="%s"', sub("-", "\u2212", sprintf("%.3f", est))),
               l2 = p_expr(p))]
    p <- ggplot(d, aes(years, fit, colour = level, fill = level)) +
      geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = .15, colour = NA) +
      geom_line(linewidth = .45) + coord_cartesian(xlim = c(0,6), ylim = mpacc_lim) + labs(y = "mPACC")
  }
  stopifnot(nrow(lab) == 2, uniqueN(d$fluid) == 2)
  yl <- if (progression) c(surv_floor, 1) else mpacc_lim
  lab[, `:=`(x = 0, y1 = yl[1] + (if (progression) .12 else .085) * diff(yl), y2 = yl[1] - .035 * diff(yl))]
  p <- p +
    geom_text(data = lab, aes(x, y1, label = l1), parse = TRUE, hjust = 0, vjust = 0,
              size = 5.5 / .pt, colour = "grey20", inherit.aes = FALSE) +
    geom_text(data = lab, aes(x, y2, label = l2), parse = TRUE, hjust = 0, vjust = 0,
              size = 5.5 / .pt, colour = "grey20", inherit.aes = FALSE) +
    facet_wrap(~ fluid, nrow = 1, axes = "all", axis.labels = "margins") +
    scale_colour_manual(values = cols, name = "Protein level") +
    scale_fill_manual(values = cols, guide = "none") +
    labs(x = "Years from baseline") + base +
    theme(panel.spacing.x = unit(D_GAP, "pt"))
  p <- p + scale_x_continuous(breaks = RISK_T, expand = expansion(add = RISK_PAD))
  p <- p + theme(strip.text.x = element_blank(), strip.background = element_blank(),
                 panel.border = element_blank(), axis.line = element_line(colour = "grey30", linewidth = .3),
                 panel.grid.major.x = element_blank(),
                 panel.grid.major.y = element_line(colour = "grey93", linewidth = .25),
                 axis.title.y = element_text(vjust = .5))
  if (progression) p <- p + theme(axis.title.x = element_blank(),
                                  plot.margin = margin(5.5, 5.5, 0, 5.5))
  if (!progression) p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  if (!show_y) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
                              axis.ticks.y = element_blank())
  font_layers(p)
}
FLUID_X <- c(.245, .755)
header <- function(g, fluids = TRUE) {
  y <- if (fluids) c(.88, .64, .45) else c(.8, .38, .04)
  p <- ggplot() +
    annotate("text", x = .5, y = y[1], label = g, size = 7 / .pt, fontface = "bold") +
    annotate("text", x = .5, y = y[2], label = GROUP_LAB[[ex[gene == g, example_group]]], size = 6 / .pt,
             colour = "grey30") +
    annotate("segment", x = .005, xend = .995, y = y[3], yend = y[3], linewidth = .3, colour = "grey30")
  if (fluids) p <- p + annotate("text", x = FLUID_X, y = .18, label = c("CSF", "Plasma"), size = 7 / .pt)
  font_layers(p + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void())
}
RISK_T <- c(0, 2, 4, 6); RISK_PAD <- .5
n0 <- merge(rk[years == 0, .(snp, n_risk)], ct[model == "Cox AD-CI, CU" & term == "g", .(snp, n)], by = "snp")
stopifnot(nrow(n0) == uniqueN(sv$snp), n0$n_risk == n0$n, all(RISK_T %in% rk$years))
risk_row <- function(g, show_y = TRUE) {
  p <- ggplot(rk[gene == g & years %in% RISK_T], aes(years, 0, label = n_risk)) +
    geom_text(size = TXT_RISK, colour = "grey20") +
    facet_wrap(~fluid, nrow = 1, labeller = as_labeller(function(x) rep("", length(x)))) +
    coord_cartesian(xlim = c(0, 6), ylim = c(-1, 1), clip = "off") +
    scale_x_continuous(expand = expansion(add = RISK_PAD)) +
    labs(x = "Years from baseline", y = "At risk (all)") + base +
    theme(strip.text = element_text(margin = margin(0, 0, 0, 0)), panel.grid = element_blank(),
          panel.border = element_blank(),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title.y = element_text(angle = 0, vjust = .5), plot.margin = margin(0, 5.5, 0, 5.5),
          axis.title.x = element_text(margin = margin(t = 1)),
          panel.spacing.x = unit(D_GAP, "pt"))
  if (!show_y) p <- p + theme(axis.title.y = element_blank())
  font_layers(p)
}
TITLE_TH <- element_text(size = 6, face = "plain", hjust = .5, margin = margin(b = 1))
OUT_LAB <- c(HV = "Hippocampal volume", LV = "Lateral ventricle volume", ct_adsign_surfwt_lr = "AD-signature thickness",
             mPACC = "mPACC", `AD-CI` = "Aβ+ MCI or dementia")
AN_LAB <- c(baseline = "Cross-sectional", longitudinal = "Longitudinal", progression = "Longitudinal")
INDENT <- "<span style='color:white'>ww</span>"
fa <- copy(t12)
stopifnot(nrow(fa) == 8, all(fa$outcome %in% names(OUT_LAB)), all(fa$analysis %in% names(AN_LAB)))
fa[, an := AN_LAB[analysis]]
fa <- fa[order(match(an, unique(AN_LAB)), match(outcome, names(OUT_LAB)))]
stopifnot(identical(fa$an, rep(c("Cross-sectional", "Longitudinal"), c(3, 5))))
fa[, y := c(10, 9, 8, 5.6, 4.6, 3.6, 2.6, 1.6)]
a_head <- data.table(y = c(11, 6.6), lab = c("Cross-sectional", "Longitudinal"))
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
        plot.title.position = "plot", plot.title = TITLE_TH)
pg <- font_layers(pg)
STAGES <- c(Early = "Early", Core = "Core", Late = "Late (up or down)")
dr <- rd("12f_outcome_direction.csv")
stopifnot(setequal(dr$group, c(STAGES, "Other")), nrow(dr) == 8 * 4,
          !anyDuplicated(dr[, .(analysis, outcome, group)]))
st_n <- merge(dr[group %in% STAGES, .(n = n[1]), by = group], pt[, .(group, n_pt = n)], by = "group")
stopifnot(nrow(st_n) == 3, st_n[, all(n == n_pt)])
dr[, y := fa$y[match(paste(analysis, outcome), paste(fa$analysis, fa$outcome))]]
stopifnot(!anyNA(dr$y))
strip_lab <- setNames(sprintf("%s (%d)", names(STAGES), st_n$n[match(STAGES, st_n$group)]), names(STAGES))
bd <- rbindlist(lapply(names(STAGES), function(k) rbind(
  dr[group == STAGES[[k]]][, `:=`(col = k, who = "stage", yy = y + .2)],
  dr[group == "Other"][, `:=`(col = k, who = "Other", yy = y - .2)])))
bd[, col := factor(col, levels = names(STAGES))]
bd[, fill := fifelse(who == "Other", "grey60", STAGE_COL[as.character(col)])]
bd[, line := fifelse(who == "Other", "grey60", STAGE_COL[as.character(col)])]
dir_lab <- data.table(col = factor(names(STAGES)[1], levels = names(STAGES)),
                      x = c(-.15, .15), hj = c(1, 0),
                      lab = c("← Stronger\nin plasma", "Stronger\nin CSF →"),
                      colour = FLUID_COL[c("Plasma", "CSF")])
pb <- ggplot(bd, aes(median_s, yy)) +
  geom_vline(xintercept = 0, linewidth = .3, colour = "grey60", linetype = "dashed") +
  geom_text(data = dir_lab, aes(x, 11.05, label = lab, hjust = hj, colour = colour),
            size = 5.5 / .pt, lineheight = .9, inherit.aes = FALSE) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = line), height = 0, linewidth = .35) +
  geom_point(aes(fill = fill, colour = line), shape = 21, size = 1.2, stroke = .4) +
  scale_colour_identity() + scale_fill_identity() +
  facet_grid(. ~ col, labeller = as_labeller(strip_lab)) +
  scale_y_continuous(breaks = a_brk, labels = NULL, limits = c(1.1, 11.5), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 2, 4), labels = function(x) sub("-", "−", x),
                     expand = expansion(mult = c(.24, .04))) +
  labs(x = quote("Difference in association strength (|" * italic(z) * "|)"), y = NULL,
       title = "Fluid with the stronger clinical association") + base +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), axis.ticks.y = element_blank(),
        strip.background = element_blank(), strip.text.x = element_text(size = 6, margin = margin(b = 1)),
        panel.spacing.x = unit(4, "pt"), plot.title = TITLE_TH)
pb <- font_layers(pb)
bracket <- function(x1, x2, y, tick = .25, stem = .2)
  data.table(x = c(x1, x2, x1, (x1 + x2) / 2), xend = c(x1, x2, x2, (x1 + x2) / 2),
             y = c(y + tick, y + tick, y, y), yend = c(y, y, y, y - stem))
br <- rbind(bracket(1.4, 3.6, 2.45), bracket(6.4, 8.6, 2.45), bracket(2.5, 7.5, 1.35, stem = .1))
SCHEM_Y <- c(.7, 3.72)
sa <- ggplot() +
  annotate("text", x = c(2.5, 7.5), y = 3.48, size = TXT, colour = "grey20",
           label = c("Variant–protein association", "Protein–outcome association")) +
  annotate("text", x = c(1.4, 3.6, 6.4, 8.6), y = 3.0, parse = TRUE, size = TXT,
           label = c("'β'[CSF]", "'β'[plasma]", "'θ'[CSF]", "'θ'[plasma]"),
           colour = FLUID_COL[c("CSF", "Plasma", "CSF", "Plasma")]) +
  geom_segment(data = br, aes(x, y, xend = xend, yend = yend), linewidth = .3, colour = "grey40") +
  annotate("text", x = c(2.5, 7.5), y = 1.98, parse = TRUE, size = TXT, colour = "grey20",
           label = c("'Genetic difference ('*italic(G)*')'",
                     "'Clinical difference (|'*italic(z)[italic(k)]*'|)'")) +
  annotate("text", x = 5, y = .95, label = "Spearman correlation across proteins", size = TXT,
           colour = "grey20") +
  coord_cartesian(xlim = c(0, 10), ylim = SCHEM_Y, expand = FALSE) + theme_void()
sa <- font_layers(sa)
stg <- data.table(x = c(3, 5, 7), lab = c("A−T−", "A+T−", "A+T+"),
                  fill = c("grey95", "grey88", "grey80"))
KEY_COL <- c(STAGE_COL[names(STAGES)], Other = "grey60")
KEY_Y <- seq(3.5, 1.1, length.out = 4)
ps <- ggplot() +
  geom_tile(data = stg, aes(x, 2.4, fill = fill), width = 1.2, height = .7, colour = NA) +
  scale_fill_identity() +
  geom_text(data = stg, aes(x, 2.4, label = lab), size = TXT, colour = "grey20") +
  annotate("segment", x = c(3.65, 5.65), xend = c(4.35, 6.35), y = 2.4, yend = 2.4,
           colour = STAGE_COL[c("Early", "Late")],
           linewidth = .3, arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("text", x = c(4, 6), y = 3.05, label = c("Early", "Late"),
           size = TXT, colour = STAGE_COL[c("Early", "Late")]) +
  annotate("segment", x = c(4, 6, 4), xend = c(4, 6, 6), y = c(1.95, 1.95, 1.7),
           yend = c(1.7, 1.7, 1.7), colour = STAGE_COL[["Core"]], linewidth = .3) +
  annotate("text", x = 5, y = 1.3, label = "Core (both)", size = TXT, colour = STAGE_COL[["Core"]]) +
  annotate("point", x = 8.7, y = KEY_Y, shape = 21, size = 1.2, stroke = .4,
           colour = KEY_COL, fill = KEY_COL) +
  annotate("text", x = 8.9, y = KEY_Y, hjust = 0, size = 5.5 / .pt, colour = "grey20",
           label = paste(names(KEY_COL), "proteins")) +
  coord_cartesian(xlim = c(-1.5, 11.5), ylim = SCHEM_Y, expand = FALSE) + theme_void()
ps <- font_layers(ps)

theme_maps <- theme_pgd() + theme(plot.title = element_text(size = 7, face = "plain", hjust = .5,
                                                         margin = margin(t = -5, b = 9)),
  legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
  legend.key.width = unit(18, "pt"), legend.key.height = unit(5, "pt"))
atlas_c <- aseg; atlas_c$data <- atlas_c$data[atlas_c$data$side == "coronal", ]
region_data <- function(g, m, a, to_lab) {
  d <- ba[gene == g & measure == m & analysis == a]
  stopifnot(nrow(d) > 0, uniqueN(d$fluid) == 2)
  d[, `:=`(label = to_lab(region), fdr = p.adjust(p, "BH"))]
  d
}
sub_lim <- ba[gene %in% genes & measure == "subcortical volume" & analysis == "cross-sectional",
              max(abs(std_beta), na.rm = TRUE)]
SUB_ROWS <- data.table(rk = c("Lateral_Ventricle", "Inf_Lat_Vent", "3rd_Ventricle", "4th_Ventricle",
    "Caudate", "Putamen", "Pallidum", "Accumbens_area", "Thalamus_Proper", "VentralDC",
    "Hippocampus", "Amygdala", "Cerebellum_Cortex", "Cerebellum_White_Matter", "Brain_Stem",
    "CC_Anterior", "CC_Mid_Anterior", "CC_Central", "CC_Mid_Posterior", "CC_Posterior"),
  lab = c("Lateral ventricle", "Inferior lateral ventricle", "Third ventricle", "Fourth ventricle",
    "Caudate", "Putamen", "Pallidum", "Accumbens", "Thalamus", "Ventral diencephalon",
    "Hippocampus", "Amygdala", "Cerebellar cortex", "Cerebellar white matter", "Brain stem",
    "CC anterior", "CC mid-anterior", "CC central", "CC mid-posterior", "CC posterior"))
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
hm[, std_se := se * std_beta / beta]
stopifnot(hm[, all(is.finite(std_se) & std_se > 0)])
fwrite(hm[, .(gene, fluid, region = structure, freesurfer_region = region, n, std_beta, std_se,
              p, fdr)], file.path(out_dir, "12e_subcortical_regions.csv"))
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
    theme(plot.title = element_text(size = 6, margin = margin(b = 1)), axis.title.x = element_text(size = 6),
          panel.border = element_blank(), axis.line = element_line(colour = "grey30", linewidth = .3),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey93", linewidth = .25))
  if (!show_y) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  font_layers(p)
}
MAP_GAP <- .05
ROW_TTL_MM <- 15
cor_row2 <- function(i) {
  m <- lapply(cor_l[[i]], function(p) p + guides(fill = "none", linetype = "none"))
  if (i == 1) m[[1]] <- m[[1]] + annotation_custom(grid::textGrob("Baseline subcortical volume", rot = 90,
    x = unit(0, "npc") - unit(ROW_TTL_MM, "mm"), gp = grid::gpar(fontsize = 7, fontfamily = FIG_FAMILY)))
  wrap_plots(m[[1]], plot_spacer(), m[[2]], nrow = 1, widths = c(1, MAP_GAP, 1))
}
pg <- pg + labs(title = NULL) + theme(plot.margin = margin(5.5, 10, 5.5, 0))
pb <- pb + labs(title = NULL)
sa <- sa + labs(tag = "a", title = "Correlation of genetic and clinical differences") +
  theme(plot.title = TITLE_TH)
ps <- ps + labs(tag = "b", title = "Clinical association differences by pathology stage") +
  theme(plot.title = TITLE_TH)
top <- free(sa) + free(ps) + pg + pb +
  plot_layout(design = "A#B\nC#D", widths = c(.5, .06, 1.13), heights = c(.295, 1))
save_fig(top & theme_pgd() & theme(plot.tag = element_text(size = 8, face = "bold")),
         FIG_DIR, "12_clinical_differences", 92)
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
fig7 <- wrap_plots(examples, design = "A#B#C\nD#E#F\nG#H#I\nJJJJJ\nK#L#M\nN#O#P\nQ#R#S",
                   widths = c(1, PROT_GAP, 1, PROT_GAP, 1),
                   heights = c(.2, .36, .62, .08, .7, .56, .12),
                   guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom", legend.justification = "right", legend.box.spacing = unit(0, "pt"),
        legend.margin = margin(t = -7, r = 0, b = 0, l = 0),
        plot.tag = element_text(size = 8, face = "bold"))
save_fig(fig7 & theme_pgd(), FIG_DIR, "12_clinical_examples", 135)
