#!/usr/bin/env Rscript
# Plotting only, from paired effects, variant annotation and exported tissue/locus summaries.
#
#   03_variant_annotation        integrated cross-fluid effects and regulatory contexts
#     a  paired CSF against plasma effects (data prepared by 10_plot.R)
#     b  strongest divergent signals of each pattern (CSF effect only, plasma effect only,
#        opposite directions), five per pattern, as a forest plot
#     c  conditional GTEx support by protein-level detection class
#     d  brain-region/cell-type colocalization matrix on the common protein set
# Row 1 (a, b): cross-fluid effects. Row 2 (c, d): colocalization. Layout settled
# 2026-11-26 (manuscript_review, Settled): the ROR1/THY1 loci and the matrix's per-row
# proportion bars were dropped, and the correlation/albumin panels moved to the supplement.
#   03_supp_single_fluid          shared and single-fluid signals (supplement)
#     a  single-fluid class shares by discovery strength (10_plot.R make_b)
#     b  cross-fluid correlation of proteins by the signal classes of main a (10a resid_r)
#     c  albumin-quotient effect on CSF level, divergent vs concordant-only proteins (10h)
#     d  VEP consequences of shared and single-fluid signals
#   (beta in Abeta+ against Abeta- moved to Supplementary Fig. 1c, 09f / lib/repl_panel.R)
# All source observations, consequence categories and matrix rows/columns are retained.
# The Roadmap chromatin contrast (03b) is reported in the text only; its supplementary
# figure was dropped on 2026-10-29 (no contrast survives FDR).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
OUT_DIR <- "output"
source("code/09_statistical_analysis/10_plot.R")           # fh, MAIN_COL, make_a; draws nothing when sourced
source("code/09_statistical_analysis/lib/fig_theme.R")   # theme_pgd, save_fig, pt_size, p_expr

# Only the names are used (class order and checks); no layer is coloured by these.
CLASS_COLS <- c(Shared = "grey45", `CSF-specific` = FLUID_COL[["CSF"]], `Plasma-specific` = FLUID_COL[["Plasma"]])
CLASSES <- names(CLASS_COLS)
CSQ_LV <- c("Protein-altering", "Splice region", "5' UTR", "3' UTR", "Synonymous",
            "Non-coding exon", "Up/downstream", "Intronic", "Intergenic")
# Grouped for display (2026-11-26): the text discusses only the protein-altering share and the
# non-coding majority, so the other eight 03b classes (Methods) are pooled into three.
CSQ_GRP <- c(`Protein-altering` = "Protein-altering", `Splice region` = "Other exonic",
             `5' UTR` = "Other exonic", `3' UTR` = "Other exonic", Synonymous = "Other exonic",
             `Non-coding exon` = "Other exonic", `Up/downstream` = "Up/downstream",
             Intronic = "Intronic or intergenic", Intergenic = "Intronic or intergenic")
stopifnot(setequal(names(CSQ_GRP), CSQ_LV))
GRP_LV <- unique(CSQ_GRP)
GRP_COL <- c(`Protein-altering` = VEP_COL[["Protein-altering"]], `Other exonic` = VEP_SOFT_COL[["5' UTR"]],
             `Up/downstream` = VEP_SOFT_COL[["Up/downstream"]], `Intronic or intergenic` = VEP_SOFT_COL[["Intronic"]])
TYPE_LAB <- c(cis = "cis signals", trans = "trans signals")

bt <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(), axis.ticks.length = unit(2, "pt"),
        axis.text = element_text(size = 6))

# ---- supplementary VEP consequences --------------------------------------------
csq <- fread(file.path(OUT_DIR, "03b_consequence.csv"))[set == "proteins assayed in both fluids"]
stopifnot(setequal(unique(csq$class), CLASSES), all(csq$csq %in% CSQ_LV))
csq <- csq[, .(share = sum(share)), by = .(class, type, n_signals, csq = CSQ_GRP[csq])]
stopifnot(csq[, abs(sum(share) - 1) < 1e-6, by = .(class, type)]$V1)
# Displayed as CSF only / Plasma only: detection in one fluid, kept apart from the
# effect-specific class of panel a. The data keep their CSF-/Plasma-specific keys.
VEP_CLASS_LAB <- c(Shared = "Shared", `CSF-specific` = "CSF only", `Plasma-specific` = "Plasma only")
stopifnot(setequal(names(VEP_CLASS_LAB), CLASSES))
csq[, `:=`(csq = factor(csq, rev(GRP_LV)), class = factor(class, rev(CLASSES), labels = VEP_CLASS_LAB[rev(CLASSES)]))]
nlab <- unique(csq[, .(class, type, n = n_signals)])
pa <- ggplot(csq, aes(100 * share, class, fill = csq)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  geom_text(data = nlab, aes(x = 102, y = class, label = n), inherit.aes = FALSE,
            hjust = 0, size = pt_size(5.5)) +
  geom_text(data = csq[csq == "Protein-altering"],
            aes(x = 100 * share / 2, label = sprintf("%.0f%%", 100 * share)),
            colour = "white", size = pt_size(5.5), fontface = "bold") +
  # Column header for the signal counts, above the first row of the cis facet only.
  geom_text(data = data.frame(type = "cis", y = length(CLASSES) + .5), aes(x = 102, y = y),
            label = "n", inherit.aes = FALSE, hjust = 0, size = pt_size(5.5), fontface = "italic") +
  facet_wrap(~ type, ncol = 1, labeller = as_labeller(TYPE_LAB)) +
  scale_fill_manual(values = GRP_COL, breaks = GRP_LV, name = NULL) +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Share of fine-mapped probability (%)", y = NULL) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
  bt + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
             legend.key.size = unit(6, "pt"),
             # plain strip titles, no frames; only the x axis line is kept
             panel.border = element_blank(), axis.line.x = element_line(linewidth = .3),
             strip.background = element_blank(),
             strip.text = element_text(size = 7, margin = margin(1.5, 0, 1.5, 0)),
             panel.spacing.y = unit(8, "pt"))

# The previous standalone regulatory figure exposes its panel definitions when sourced.
an <- list(fh = fh, pa = pa, csq = csq)
reg <- new.env(parent = globalenv())
sys.source("code/09_statistical_analysis/10d_plot_regulatory_context.R", envir = reg)
FONT <- FIG_FAMILY
theme_set(theme_compact())
invisible(cowplot::set_null_device("agg"))
update_geom_defaults("text", list(family = FONT))
update_geom_defaults("label", list(family = FONT))
fh <- copy(an$fh)
# Drawn shared, concordant, divergent (on top). The few undetermined signals (2026-11-26:
# 18) are left out of a; the caption gives their number.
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
  scale_colour_manual(values = scatter_col, breaks = c("Divergent", "Concordant", "Shared (both fluids)"),
                      labels = c("Divergent", "Concordant", "Both fluids"), name = NULL) +
  # Key inside the empty lower-right corner (no point lies there).
  guides(colour = guide_legend(ncol = 1, override.aes = list(alpha = 1, size = 1.4))) +
  # Equal limits and a square panel (CSF and plasma effects on the same scale); patchwork
  # sizes a's column from the row height, so its bottom still lines up with b's.
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
  scale_x_continuous(breaks = -2:2) + scale_y_continuous(breaks = -2:2) +
  labs(tag = "a", title = NULL, x = "Plasma pQTL effect (β)", y = "CSF pQTL effect (β)") +
  theme(aspect.ratio = 1)
a_key <- theme(legend.position = "inside", legend.position.inside = c(.99, .01),
               legend.justification.inside = c(1, 0), legend.text = element_text(size = 5.8),
               legend.key.size = unit(6, "pt"),
               legend.background = element_rect(fill = alpha("white", .85), colour = NA))

# Four display groups (CSQ_GRP), soft context colours around the PAV highlight.
vep_supp <- an$pa + theme_compact() +
  scale_fill_manual(values = GRP_COL, breaks = GRP_LV, name = NULL) +
  labs(tag = NULL, title = NULL, subtitle = NULL,
       x = "Fine-mapped probability (%)") +
  # Full width (2026-11-12): the key runs in one row under the bars.
  guides(fill = guide_legend(nrow = 1,
                             label.position = "right")) +
  theme(legend.position = "bottom", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_text(size = 6, hjust = 0), panel.spacing.y = unit(3, "pt"),
        legend.text = element_text(size = 6), legend.key.size = unit(8, "pt"),
        legend.justification = "center",
        plot.margin = margin(3, 1, 3, 2))

# ---- b: strongest divergent signals of each pattern (forest) --------------------------
# Patterns of divergent signals (APOE region excluded, as in a): no effect detected in the
# other fluid (its 95% CI includes zero), split by discovery fluid, or an other-fluid effect
# in the opposite direction (divergent = no same-direction effect at P < 0.05 there, so a CI
# excluding zero is opposite). Shown: the five with the smallest between-fluid P per pattern,
# one signal per protein (its strongest); n, all divergent signals of the pattern.
PAT <- c("CSF effect only", "Plasma effect only", "Opposite directions")
dv <- copy(fh[class == "effect-specific"])
stopifnot(all(dv$disc_fluid %in% c("CSF", "Plasma")), !anyNA(dv$other_ci_has_0))
dv[, pattern := factor(fcase(!other_ci_has_0, PAT[3], disc_fluid == "CSF", PAT[1], default = PAT[2]), PAT)]
npat <- dv[, .N, keyby = pattern][, lab := sprintf("n = %s (%.0f%%)", format(N, big.mark = ","), 100 * N / sum(N))]
setorder(dv, p_het)
N_EX <- 5
sel <- dv[!duplicated(gene)][, head(.SD, N_EX), keyby = pattern]
stopifnot(sel[, .N, by = pattern]$N == N_EX)
sel[, y := -rowid(pattern)]
OFF <- .13   # CSF just above the row, plasma just below
fp <- rbind(sel[, .(pattern, y = y + OFF, fluid = "CSF", b = beta_csf, se = se_csf)],
            sel[, .(pattern, y = y - OFF, fluid = "Plasma", b = beta_plasma, se = se_plasma)])
fp[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
# Row labels drawn as text (protein in black, sentinel below in smaller grey); the
# transparent two-line axis text, as long as the longest of each, only reserves their width.
lab_w <- paste0(sel[which.max(nchar(snp)), snp], "\n", sel[which.max(nchar(gene)), gene])
f4b <- ggplot(fp, aes(b, y, colour = fluid)) +
  geom_vline(xintercept = 0, colour = "grey70", linetype = "dashed", linewidth = .25) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = .14, linewidth = .3, orientation = "y") +
  geom_point(size = .9) +
  geom_text(data = sel, aes(x = -Inf, y = y, label = paste0(gene, "  ")), inherit.aes = FALSE,
            hjust = 1, vjust = -.12, size = pt_size(5.8), colour = "grey15") +
  geom_text(data = sel, aes(x = -Inf, y = y, label = paste0(snp, "  ")), inherit.aes = FALSE,
            hjust = 1, vjust = 1.12, size = pt_size(5), colour = "grey50") +
  geom_text(data = npat, aes(x = 0, y = Inf, label = lab), inherit.aes = FALSE, vjust = -.6,
            size = pt_size(5.8), colour = "grey45") +
  facet_wrap(~ pattern, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = FLUID_COL[c("CSF", "Plasma")], name = NULL) +
  scale_y_continuous(breaks = -seq_len(N_EX), labels = function(b) rep(lab_w, length(b)),
                     expand = expansion(add = .45)) +
  scale_x_continuous(breaks = seq(-1, 1, .5), labels = c("-1", "-0.5", "0", "0.5", "1")) +
  coord_cartesian(clip = "off") +
  labs(tag = "b", x = "pQTL effect (β, 95% CI)", y = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 5.8, colour = "transparent", lineheight = 1.1),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        strip.text = element_text(size = 6.4, margin = margin(1, 0, 9, 0)),
        panel.spacing.x = unit(6, "pt"))

# ---- c: GTEx brain colocalization by detection class ---------------------------------
# n under each class name (as b's n), key in one row below.
nbc <- reg$n_by_class
c_lab <- setNames(sprintf("%s\n(n = %d)", as.character(nbc$class), nbc$n_proteins), as.character(nbc$class))
f4c <- reg$bridge + theme_compact() +
  labs(tag = "c", title = NULL, subtitle = NULL, x = NULL, y = "Proportion of proteins") +
  scale_x_discrete(labels = c_lab) +
  scale_fill_manual(values = reg$WHERE_COL, name = NULL,
                    breaks = c("Brain only", "Brain + peripheral", "Peripheral only")) +
  guides(fill = guide_legend(nrow = 1)) +
  theme(legend.position = "bottom", axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_text(size = 6), legend.text = element_text(size = 5.8),
        legend.key.spacing.x = unit(3, "pt"))

# ---- d: brain colocalization matrix (its per-row proportion bars dropped) --------------
f4d <- reg$heat + theme_compact() +
  labs(tag = "d", title = NULL, subtitle = NULL) +
  scale_fill_manual(values = reg$STATES, name = "Colocalization",
                    breaks = c("Both fluids", "CSF only", "Plasma only")) +
  guides(fill = guide_legend(nrow = 1, title.position = "left")) +
  theme(axis.line = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x.top = element_text(size = 5.5, angle = 90, hjust = 0, vjust = .5, face = "italic"),
        axis.text.y = element_text(size = 6.2),
        strip.text.y.left = element_text(size = 5.7, angle = 90),
        strip.placement = "outside", panel.spacing.y = unit(1.5, "pt"),
        # the key below the column-group labels, not over them
        legend.position = "bottom", legend.title = element_text(size = 6),
        legend.text = element_text(size = 6), legend.key.size = unit(6, "pt"),
        legend.box.spacing = unit(11, "pt"),
        plot.margin = margin(1, 4, 3, 3))

# ---- layout ---------------------------------------------------------------------------
# Row 1 in one patchwork, so a and b share their panel edges. Row 2 wraps c and d apart, so
# c's key does not stretch the matrix. Tags at the top left of each plot.
row_th <- theme(plot.tag = element_text(size = 8, face = "bold", family = FONT),
                plot.tag.position = c(0.02, 1), plot.tag.location = "plot",
                plot.margin = margin(0, 3, 3, 3),
                legend.justification = c(0.5, 1))
row1 <- (f4a + row_th + a_key) + (f4b + row_th) + plot_layout(nrow = 1, widths = c(2.85, 7.15))
row2 <- wrap_plots(wrap_elements(full = f4c + row_th + theme(plot.margin = margin(9, 3, 3, 3))),
                   wrap_elements(full = f4d), nrow = 1, widths = c(2.5, 4.75))
fig4 <- wrap_plots(wrap_elements(full = row1), row2, ncol = 1, heights = c(61, 59))
save_fig(fig4, file.path(OUT_DIR, "figures"), "03_variant_annotation", 120, dpi = 350, raster_device = "ragg")

# ---- supplementary: shared and single-fluid signals -----------------------------------
# b and c compare the same mutually exclusive protein groups (2026-11-26; b counted a protein
# in each class it carried before, so its groups overlapped): divergent = any divergent signal,
# else concordant = any concordant signal, else both fluids (shared signals only). This is
# 10h's rule for c's two groups, and the qmd's (sec2-numbers chunk) for b's test.
# b, 10a resid_r, constant within a protein; P, divergent versus both fluids. c, 10h's
# albumin-quotient effect; its n and P must be 10h's summary row.
BOX_LV <- c(shared = "Both fluids", present = "Concordant", `effect-specific` = "Divergent")
rr_u <- fh[class %in% names(BOX_LV),
           .(class = if (any(class == "effect-specific")) "effect-specific" else if (any(class == "present")) "present" else "shared",
             y = unique(resid_r)), by = gene]
stopifnot(!anyDuplicated(rr_u$gene), !anyNA(rr_u$y))
rr_p <- wilcox.test(y ~ class, data = rr_u[class != "present"])$p.value
alb <- fread(file.path(OUT_DIR, "10h_albumin_protein.csv"))[
  signal_group %in% c("concordant", "divergent") & !is.na(p_int)]
alb[, `:=`(class = fifelse(signal_group == "divergent", "effect-specific", "present"), y = b_qalb)]
alb_s <- fread(file.path(OUT_DIR, "10h_albumin_summary.csv"))[statistic == "b_qalb"]
stopifnot(nrow(alb_s) == 1, alb[class == "effect-specific", .N] == alb_s$n_divergent,
          alb[class == "present", .N] == alb_s$n_concordant,
          # c's groups are b's divergent and concordant proteins
          all(merge(alb[, .(gene, class)], rr_u[, .(gene, cb = class)], by = "gene")[, class == cb]))
# Boxes over jittered proteins, n under each group; a bracket from the first to the last box
# carries the P.
box_panel <- function(d, p, ylab, tag, ref = NULL) {
  d <- copy(d)[, class := droplevels(factor(class, names(BOX_LV), BOX_LV))]
  cols <- setNames(CLASS_COL[names(BOX_LV)], BOX_LV)
  nl <- d[, .N, keyby = class][, setNames(sprintf("%s\n(n = %d)", class, N), class)]
  k <- nlevels(d$class)
  top <- max(d$y) + .06 * diff(range(d$y))
  g <- ggplot(d, aes(class, y))
  if (!is.null(ref)) g <- g + geom_hline(yintercept = ref, colour = "grey70",
                                         linetype = "dashed", linewidth = .25)
  g + geom_point(aes(colour = class), position = position_jitter(width = .22, height = 0, seed = 1),
                 size = .4, alpha = .5, stroke = 0) +
    geom_boxplot(aes(fill = class), outlier.shape = NA, width = .55, alpha = .35,
                 linewidth = .3, colour = "grey25") +
    annotate("segment", x = 1, xend = k, y = top, yend = top, linewidth = .25, colour = "grey25") +
    annotate("text", x = (1 + k) / 2, y = top, label = p_expr(p), parse = TRUE, vjust = -.4,
             size = pt_size(6), family = FONT) +
    scale_x_discrete(labels = nl) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_fill_manual(values = cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(.03, .14))) +
    labs(tag = tag, x = NULL, y = ylab) +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.x = element_text(size = 5.8))
}
supp_tag <- theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))
# Open axes, no panel boxes, as in the main figures (2026-11-12).
open_axes <- theme(panel.border = element_blank(),
                   axis.line = element_line(linewidth = .3, colour = "grey30"))
s_a <- make_b() + labs(subtitle = NULL, tag = "a") + theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 1)) + theme_pgd() + open_axes + supp_tag
s_b <- box_panel(rr_u, rr_p, "Cross-fluid protein correlation (r)", "b", ref = 0) + supp_tag
s_c <- box_panel(alb, alb_s$p, "Association of albumin quotient\nwith CSF protein level (β)", "c", ref = 0) + supp_tag
# d's four consequence groups in one row under the full width.
s_d <- vep_supp + labs(tag = "d") + guides(fill = guide_legend(nrow = 1)) + supp_tag
SUPP_SF_MM <- 130
supp_sf <- wrap_plots((s_a | s_b | s_c) + plot_layout(widths = c(2, 1.6, 1.2)), s_d,
                      ncol = 1, heights = c(1.15, 1))
save_fig(supp_sf, file.path(OUT_DIR, "figures"), "03_supp_single_fluid", SUPP_SF_MM, dpi = 350,
         raster_device = "ragg", max_h_mm = FIG_H_MAX_SUPP_MM)
message("03c_plot_annotation.R done")
