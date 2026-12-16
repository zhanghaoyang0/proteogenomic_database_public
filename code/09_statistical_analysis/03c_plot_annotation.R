#!/usr/bin/env Rscript
# Plotting only, from paired effects, variant annotation and exported tissue/locus summaries.
#
#   03_variant_annotation        integrated cross-fluid effects and regulatory contexts
#     a  paired CSF against plasma effects (data prepared by lib/paired_panels.R), with the
#        class key and short definitions above it
#     b  CSF and plasma effects of all divergent signals by pattern (CSF effect only, plasma
#        effect only, opposite directions), aligned, as split violins (CSF left, plasma right)
#     c  conditional GTEx support by protein-level detection class
#     d  brain pQTL direction agreement by fluid and class (04d summary)
#     e  brain-region/cell-type colocalization matrix on the common protein set
# Row 1: a | b | c over d. Row 2: e at full width.
#   03_supp_single_fluid          shared and single-fluid signals (supplement)
#     a  single-fluid class shares by discovery strength (lib/paired_panels.R make_b)
#     b  cross-fluid protein correlation (10a) and albumin-quotient association (10h)
#     c  VEP consequences of shared and single-fluid signals
#   (beta in Abeta+ against Abeta- moved to Supplementary Fig. 1c, 09h / lib/repl_panel.R)
# All source observations, consequence categories and matrix rows/columns are retained.
# The Roadmap chromatin contrast (03b) is reported in the text only (no contrast survives
# FDR).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
OUT_DIR <- "output"
source("code/09_statistical_analysis/lib/paired_panels.R")
source("code/09_statistical_analysis/lib/fig_theme.R")

CLASS_COLS <- c(Shared = "grey45", `CSF-specific` = FLUID_COL[["CSF"]], `Plasma-specific` = FLUID_COL[["Plasma"]])
CLASSES <- names(CLASS_COLS)
CSQ_LV <- c("Protein-altering", "Splice region", "5' UTR", "3' UTR", "Synonymous",
            "Non-coding exon", "Up/downstream", "Intronic", "Intergenic")
CSQ_GRP <- c(`Protein-altering` = "Protein-altering", `Splice region` = "Other exonic",
             `5' UTR` = "Other exonic", `3' UTR` = "Other exonic", Synonymous = "Other exonic",
             `Non-coding exon` = "Other exonic", `Up/downstream` = "Up/downstream",
             Intronic = "Intronic", Intergenic = ">5 kb from gene")
stopifnot(setequal(names(CSQ_GRP), CSQ_LV))
GRP_LV <- unique(CSQ_GRP)
GRP_COL <- c(`Protein-altering` = VEP_COL[["Protein-altering"]], `Other exonic` = VEP_SOFT_COL[["5' UTR"]],
             `Up/downstream` = VEP_SOFT_COL[["Up/downstream"]], Intronic = VEP_SOFT_COL[["Intronic"]],
             `>5 kb from gene` = VEP_SOFT_COL[["Intergenic"]])
TYPE_LAB <- c(cis = "cis signals", trans = "trans signals")

bt <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(), axis.ticks.length = unit(2, "pt"),
        axis.text = element_text(size = 6))

csq <- fread(file.path(OUT_DIR, "03b_consequence.csv"))[set == "proteins assayed in both fluids"]
stopifnot(setequal(unique(csq$class), CLASSES), all(csq$csq %in% CSQ_LV))
csq <- csq[, .(share = sum(share)), by = .(class, type, n_signals, csq = CSQ_GRP[csq])]
stopifnot(csq[, abs(sum(share) - 1) < 1e-6, by = .(class, type)]$V1)
VEP_CLASS_LAB <- c(Shared = "Shared", `CSF-specific` = "CSF only", `Plasma-specific` = "Plasma only")
stopifnot(setequal(names(VEP_CLASS_LAB), CLASSES))
csq[, `:=`(csq = factor(csq, rev(GRP_LV)), class = factor(class, rev(CLASSES), labels = VEP_CLASS_LAB[rev(CLASSES)]))]
nlab <- unique(csq[, .(class, type, n = n_signals)])
pa <- ggplot(csq, aes(100 * share, class, fill = csq)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  geom_text(data = nlab, aes(x = 102, y = class, label = n), inherit.aes = FALSE,
            hjust = 0, size = pt_size(5.5)) +
  geom_text(data = csq[csq == "Protein-altering"],
            aes(x = 100 * share / 2, label = sprintf("%.0f", 100 * share)),
            colour = "white", size = pt_size(5.5), fontface = "bold") +
  geom_text(data = data.frame(type = c("cis", "trans"), y = length(CLASSES) + .36), aes(x = 102, y = y),
            label = "n", inherit.aes = FALSE, hjust = 0, size = pt_size(5.5), fontface = "italic") +
  scale_y_discrete(expand = expansion(add = c(.6, .65))) +
  facet_grid(. ~ type, labeller = as_labeller(TYPE_LAB)) +
  scale_fill_manual(values = GRP_COL, breaks = GRP_LV, name = NULL) +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Share of fine-mapped probability (%)", y = NULL) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
  bt + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
             legend.key.size = unit(6, "pt"),
             panel.border = element_blank(), axis.line.x = element_line(linewidth = .3),
             strip.background = element_blank(),
             strip.text = element_text(size = 7, margin = margin(1.5, 0, 1.5, 0)),
             panel.spacing.y = unit(8, "pt"))

reg <- new.env(parent = globalenv())
sys.source("code/09_statistical_analysis/lib/regulatory_panels.R", envir = reg)
FONT <- FIG_FAMILY
theme_set(theme_compact())
invisible(cowplot::set_null_device("agg"))
update_geom_defaults("text", list(family = FONT))
update_geom_defaults("label", list(family = FONT))
cl_order <- c("Shared (both fluids)", "Undetermined", "Concordant", "Divergent")
setorder(fh, display_class)
fh[, draw_order := match(display_class, cl_order)]
setorder(fh, draw_order)
scatter_col <- c(`Shared (both fluids)` = CLASS_COL[["shared"]], Undetermined = CLASS_COL[["unresolved"]],
                 Concordant = CLASS_COL[["present"]], Divergent = CLASS_COL[["effect-specific"]])
lim <- max(abs(c(fh$beta_csf, fh$beta_plasma))) * 1.04
f4a <- ggplot(fh[display_class != "Undetermined"], aes(beta_plasma, beta_csf)) +
  geom_hline(yintercept = 0, colour = "grey88", linewidth = .25) +
  geom_vline(xintercept = 0, colour = "grey88", linewidth = .25) +
  geom_abline(slope = 1, intercept = 0, colour = "grey45", linetype = "dashed", linewidth = .3) +
  geom_point(aes(colour = display_class), size = .65, alpha = .6, stroke = 0) +
  scale_colour_manual(values = scatter_col, guide = "none") +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
  scale_x_continuous(breaks = -2:2) + scale_y_continuous(breaks = -2:2) +
  labs(tag = NULL, title = NULL, x = "Plasma pQTL effect (β)", y = "CSF pQTL effect (β)") +
  theme(aspect.ratio = 1)

vep_supp <- pa + theme_compact() +
  scale_fill_manual(values = GRP_COL, breaks = GRP_LV, name = NULL) +
  labs(tag = NULL, title = NULL, subtitle = NULL,
       x = "Fine-mapped probability (%)") +
  guides(fill = guide_legend(nrow = 1,
                             label.position = "right")) +
  theme(legend.position = "bottom", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_text(size = 6, hjust = .5, margin = margin(1, 0, 2, 0)),
        legend.box.spacing = unit(0, "pt"), panel.spacing.x = unit(10, "pt"),
        legend.text = element_text(size = 6), legend.key.size = unit(8, "pt"),
        legend.justification = "center",
        plot.margin = margin(3, 1, 3, 2))

PAT <- c("CSF effect only", "Plasma effect only", "Opposite directions")
dv <- copy(fh[class == "effect-specific"])
stopifnot(all(dv$disc_fluid %in% c("CSF", "Plasma")), !anyNA(dv$other_ci_has_0))
dv[, pattern := factor(fcase(!other_ci_has_0, PAT[3], disc_fluid == "CSF", PAT[1], default = PAT[2]), PAT)]
npat <- dv[, .N, keyby = pattern]
dv[, ref := fifelse(pattern == PAT[2], sign(beta_plasma), sign(beta_csf))]
stopifnot(!anyNA(dv$ref), all(dv$ref != 0))
bd <- rbind(dv[, .(pattern, fluid = "CSF", b = beta_csf * ref)],
            dv[, .(pattern, fluid = "Plasma", b = beta_plasma * ref)])
bd[, fluid := factor(fluid, c("CSF", "Plasma"))]
stopifnot(bd[pattern == PAT[3] & fluid == "Plasma", all(b < 0)])
pat_lab <- setNames(sprintf("%s\n%s (%.0f%%)",
                            sub("^(CSF|Plasma) effect only", "\\1\neffect only",
                                sub("^Opposite directions", "Opposite\ndirections", npat$pattern)),
                            format(npat$N, big.mark = ","), 100 * npat$N / sum(npat$N)),
                    as.character(npat$pattern))
HALF <- .42
SIDE <- c(CSF = -1, Plasma = 1)
bd[, xi := as.integer(pattern)]
vd <- bd[, {
  d <- density(b, n = 512, from = min(b), to = max(b))
  .(y = d$x, w = HALF * d$y / max(d$y))
}, by = .(xi, fluid)]
vpoly <- vd[, .(x = c(xi + SIDE[as.character(fluid)] * w, rep(xi[1], .N)), y = c(y, rev(y))), by = .(xi, fluid)]
vq <- bd[, .(q1 = quantile(b, .25), med = median(b), q3 = quantile(b, .75)), by = .(xi, fluid)]
vq[, x := xi + SIDE[as.character(fluid)] * .06]
stopifnot(nrow(vq) == 6, vd[, all(is.finite(w))])
f4b <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed", linewidth = .25) +
  geom_polygon(data = vpoly, aes(x, y, fill = fluid, colour = fluid, group = interaction(xi, fluid)),
               alpha = .35, linewidth = .3) +
  geom_segment(data = vq, aes(x = x, xend = x, y = q1, yend = q3, colour = fluid), linewidth = 1.1,
               show.legend = FALSE) +
  geom_point(data = vq, aes(x, med), shape = 21, fill = "white", colour = "grey20", size = .9,
             stroke = .3, show.legend = FALSE) +
  scale_colour_manual(values = FLUID_COL[c("CSF", "Plasma")], name = NULL) +
  scale_fill_manual(values = FLUID_COL[c("CSF", "Plasma")], name = NULL) +
  scale_x_continuous(breaks = seq_along(PAT), labels = pat_lab[PAT], expand = expansion(add = .5)) +
  guides(fill = guide_legend(override.aes = list(alpha = 1, colour = NA)), colour = "none") +
  labs(tag = "b", x = NULL, y = "Aligned pQTL effect (β)") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "pt"), legend.key.size = unit(6, "pt"),
        legend.text = element_text(size = 6), panel.grid.major.x = element_blank(),
        axis.text.x = element_text(size = 5.6, lineheight = .95))

BQ_CLS <- c(`CSF divergent` = "effect-specific", `Plasma divergent` = "effect-specific",
            `CSF concordant` = "present", `Plasma concordant` = "present", shared = "shared")
bq <- fread(file.path(OUT_DIR, "04d_brain_pqtl_summary.csv"))[group %in% names(BQ_CLS)]
stopifnot(nrow(bq) == length(BQ_CLS), all(bq$n_support > 0), all(bq$n_same_dir <= bq$n_support))
bq[, c("est", "lo", "hi") := {
  ci <- binom.test(n_same_dir, n_support)$conf.int
  .(100 * n_same_dir / n_support, 100 * ci[1], 100 * ci[2])
}, by = group]
bq[, `:=`(cls = BQ_CLS[group], lab = fifelse(group == "shared", "Both fluids", group))]
bq[, lab := factor(lab, rev(c("CSF divergent", "Plasma divergent", "CSF concordant",
                              "Plasma concordant", "Both fluids")))]
f4d <- ggplot(bq, aes(est, lab, colour = cls)) +
  geom_vline(xintercept = 50, colour = "grey60", linetype = "dashed", linewidth = .3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = .2, linewidth = .35, orientation = "y") +
  geom_point(size = 1.4) +
  geom_text(aes(x = 103, label = sprintf("%d/%d", n_same_dir, n_support)), hjust = 0,
            size = pt_size(5.5), colour = "grey30") +
  annotate("text", x = 103, y = nrow(bq) + .75, label = "n/N", hjust = 0, size = pt_size(5.5),
           fontface = "italic", colour = "grey30") +
  scale_colour_manual(values = CLASS_COL, guide = "none") +
  scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(.5, 1))) +
  coord_cartesian(clip = "off") +
  labs(tag = "d", x = "Direction agreement with brain (%)", y = NULL) +
  theme(axis.text.y = element_text(size = 6), panel.grid.major.y = element_blank())

nbc <- reg$n_by_class
stopifnot(reg$gb[where == "Peripheral only", all(n / n_proteins > .3)])
c_lab <- setNames(as.character(nbc$class), as.character(nbc$class))
C_ORDER <- c("Plasma only", "Both fluids", "CSF only")
stopifnot(setequal(as.character(nbc$class), C_ORDER))
f4c <- reg$bridge + theme_compact() + coord_flip(ylim = c(0, 1), clip = "off") +
  geom_text(data = nbc, aes(x = class, y = .98, label = sprintf("n = %d", n_proteins)),
            inherit.aes = FALSE, hjust = 1, size = pt_size(5.5), colour = "grey20") +
  labs(tag = "c", title = NULL, subtitle = NULL, x = NULL, y = "Proportion of proteins") +
  scale_x_discrete(labels = c_lab, limits = rev(C_ORDER)) +
  scale_fill_manual(values = reg$WHERE_COL, name = NULL,
                    breaks = c("Brain only", "Brain + peripheral", "Peripheral only")) +
  guides(fill = guide_legend(nrow = 1)) +
  theme(legend.position = "top", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.x = element_line(linewidth = .3), axis.text.y = element_text(size = 6),
        legend.text = element_text(size = 5.8, margin = margin(l = 1.5)), legend.key.size = unit(6, "pt"),
        legend.key.width = unit(4.5, "pt"), legend.key.spacing.x = unit(4, "pt"), legend.box.spacing = unit(2, "pt"))

f4e <- reg$heat + theme_compact() +
  labs(tag = "e", title = NULL, subtitle = NULL) +
  scale_fill_manual(values = reg$HEAT_FILL, name = NULL, breaks = names(reg$HEAT_FILL)) +
  guides(fill = guide_legend(nrow = 1,
                             override.aes = list(colour = c(NA, NA, NA, "grey70"), linewidth = .2))) +
  theme(axis.line = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 5.8),
        strip.text.y.left = element_text(size = 5.5, angle = 90, colour = "grey30"),
        strip.placement = "outside", panel.spacing.y = unit(1.5, "pt"),
        legend.position = "bottom", legend.title = element_text(size = 6),
        legend.text = element_text(size = 6), legend.key.size = unit(6, "pt"),
        legend.box.spacing = unit(3, "pt"))

SCH_H <- 11; SCH_FS <- 6
key4 <- data.table(y = c(9.5, 6.5, 3.5), lab = c("Both fluids", "Concordant", "Divergent"),
                   def = c("Credible sets overlap", "Same direction, P < 0.05", "Effects differ (FDR < 0.05),\nno same-direction effect"),
                   col = scatter_col[c("Shared (both fluids)", "Concordant", "Divergent")])
stopifnot(!anyNA(key4$col))
f4s <- ggplot(key4) +
  geom_point(aes(1, y, colour = col), size = 1.4) +
  geom_text(aes(2.5, y, label = lab), hjust = 0, size = SCH_FS / .pt, colour = "grey20") +
  geom_text(aes(17, y, label = def), hjust = 0, vjust = 1, nudge_y = 1, lineheight = .9, size = SCH_FS / .pt, colour = "grey20") +
  scale_colour_identity() +
  coord_cartesian(xlim = c(0, 46), ylim = c(0, SCH_H), expand = FALSE) +
  labs(tag = "a") + theme_void()
f4s <- font_layers(f4s)

row_th <- theme(plot.tag = element_text(size = 8, face = "bold", family = FONT),
                plot.tag.position = c(0.02, 1), plot.tag.location = "plot",
                plot.margin = margin(2, 3, 3, 3))
cd <- wrap_elements(full = (f4c + row_th) / (f4d + row_th) + plot_layout(heights = c(1, 1.15)))
acol <- wrap_elements(full = (f4s + row_th) / (f4a + row_th) + plot_layout(heights = c(SCH_H, 50)))
row1 <- acol + (f4b + row_th) + cd + plot_layout(widths = c(1, .9, 1.25))
fig4 <- wrap_plots(wrap_elements(full = row1),
                   wrap_elements(full = f4e + row_th + theme(plot.margin = margin(4, 4, 3, 3))),
                   ncol = 1, heights = c(68 + SCH_H - 4, 44))
save_fig(fig4, file.path(OUT_DIR, "figures"), "03_variant_annotation", 112 + SCH_H - 4, dpi = 350, raster_device = "ragg")

BOX_LV <- c(present = "Concordant", `effect-specific` = "Divergent")
rr_u <- fh[class %in% c("shared", names(BOX_LV)),
           .(class = protein_code(class), y = unique(resid_r)), by = gene][class %in% names(BOX_LV)]
stopifnot(!anyDuplicated(rr_u$gene), !anyNA(rr_u$y))
rr_p <- wilcox.test(y ~ class, data = rr_u)$p.value
alb <- fread(file.path(OUT_DIR, "10h_albumin_protein.csv"))[
  signal_group %in% c("concordant", "divergent") & !is.na(p_qalb)]
alb[, `:=`(class = fifelse(signal_group == "divergent", "effect-specific", "present"), y = b_qalb)]
alb_s <- fread(file.path(OUT_DIR, "10h_albumin_summary.csv"))[statistic == "b_qalb"]
stopifnot(nrow(alb_s) == 1, alb[class == "effect-specific", .N] == alb_s$n_divergent,
          alb[class == "present", .N] == alb_s$n_concordant,
          all(merge(alb[, .(gene, class)], rr_u[, .(gene, cb = class)], by = "gene")[, class == cb]))
cor_n <- rr_u[, .N, by = class]
alb_n <- alb[, .N, by = class]
group_n <- merge(cor_n, alb_n, by = "class", all.x = TRUE, suffixes = c("_cor", "_alb"))
group_n[, label := fifelse(is.na(N_alb) | N_cor == N_alb,
                          sprintf("%s\n(n = %d)", BOX_LV[class], N_cor),
                          sprintf("%s\n(n = %d / %d)", BOX_LV[class], N_cor, N_alb))]
group_labels <- setNames(group_n$label, group_n$class)
box_panel <- function(d, p, title, ylab) {
  rg <- range(d$y); by <- rg[2] + 0.05 * diff(rg); tk <- 0.025 * diff(rg)
  ggplot(cbind(d, panel = title), aes(class, y)) +
    geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed", linewidth = .25) +
    geom_point(aes(colour = class), position = position_jitter(width = .15, height = 0, seed = 1),
               size = .4, alpha = .5, stroke = 0) +
    geom_boxplot(aes(fill = class), outlier.shape = NA, width = .5,
                 alpha = .35, linewidth = .3, colour = "grey25") +
    scale_x_discrete(limits = names(BOX_LV), labels = group_labels) +
    scale_colour_manual(values = CLASS_COL[names(BOX_LV)], guide = "none") +
    scale_fill_manual(values = CLASS_COL[names(BOX_LV)], guide = "none") +
    annotate("segment", x = 1, xend = 2, y = by, yend = by, linewidth = .3, colour = "grey30") +
    annotate("segment", x = c(1, 2), xend = c(1, 2), y = by - tk, yend = by, linewidth = .3, colour = "grey30") +
    annotate("text", x = 1.5, y = by + tk, label = p_expr(p), parse = TRUE,
             vjust = 0, size = pt_size(6), family = FONT) +
    scale_y_continuous(breaks = seq(-0.3, 0.9, 0.3), expand = expansion(mult = c(.04, .14))) +
    facet_wrap(~ panel) +
    labs(x = NULL, y = ylab) +
    theme(axis.ticks.x = element_blank(), axis.text.x = element_text(size = 5.5, lineheight = .9),
          strip.text = element_text(size = 7))
}
supp_tag <- theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))
open_axes <- theme(panel.border = element_blank(),
                   axis.line = element_line(linewidth = .3, colour = "grey30"))
s_a <- make_b() + labs(subtitle = NULL, tag = "a") +
  guides(fill = guide_legend(nrow = 1)) + theme_pgd() + open_axes + supp_tag +
  theme(axis.text.x = element_text(size = 5.5), panel.spacing.x = unit(3, "pt"), legend.position = "top", legend.box.spacing = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0))
s_b <- box_panel(rr_u, rr_p, "Cross-fluid\ncorrelation", "Correlation (r)") +
  labs(tag = "b") + supp_tag
s_b_alb <- box_panel(alb, alb_s$p, "Albumin quotient\nassociation", "Association (β)")
s_c <- vep_supp + facet_wrap(~ type, ncol = 1, labeller = as_labeller(
    c(cis = "italic(cis)~signals~(target~gene)", trans = "italic(trans)~signals~(any~gene)"),
    default = label_parsed)) +
  labs(x = "Proportion of fine-mapped probability (%)") +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  labs(tag = "c") + supp_tag + theme(legend.position = "top", legend.box.spacing = unit(0, "pt"),
                                     legend.margin = margin(0, 0, 0, 0),
                                     panel.spacing.y = unit(4, "pt"), legend.text = element_text(size = 5.5),
                                     legend.key.spacing.x = unit(3, "pt"))
SUPP_SF_MM <- 72
supp_sf <- (s_a | s_b | s_b_alb | s_c) + plot_layout(widths = c(1.33, .6, .6, 1.17))
save_fig(supp_sf, file.path(OUT_DIR, "figures"), "03_supp_single_fluid", SUPP_SF_MM, dpi = 350,
         raster_device = "ragg", max_h_mm = FIG_H_MAX_SUPP_MM)
message("03c_plot_annotation.R done")
