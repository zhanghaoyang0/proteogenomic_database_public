#!/usr/bin/env Rscript
# One scatter per trans-pQTL hotspot: the representative variant's effect on every protein
# assayed in both fluids, plasma (x) against CSF (y), same effect allele within a panel
# (14a). Supplementary Figure; the colours mark P < 0.05 / proteins in each fluid.
#
# Usage (repo root): Rscript code/09_statistical_analysis/14b_plot_trans_hotspot_effects.R
#   PGD_OUT_DIR=tmp/proteogenomic_database reads and writes there (test runs, as 14a).

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel) })
source("code/09_statistical_analysis/lib/fig_theme.R")   # FLUID_COL, theme_pgd, save_fig, pt_size

OUT_DIR <- Sys.getenv("PGD_OUT_DIR", "output")
IN <- file.path(OUT_DIR, "14a_trans_hotspot_effects.csv.gz")
if (!file.exists(IN)) stop("missing input: ", IN, " (run 14a first)")
N_LABEL <- 4   # most significant proteins labelled per panel

d <- fread(IN)
n_prot <- uniqueN(d$ensembl_gene_id)
P_SHOW <- 0.05 / n_prot
SIG_COL <- c(`Both fluids` = "grey20", `CSF only` = FLUID_COL[["CSF"]],
             `Plasma only` = FLUID_COL[["Plasma"]], Neither = "grey85")
d[, sig := factor(fcase(p_csf < P_SHOW & p_plasma < P_SHOW, "Both fluids",
                        p_csf < P_SHOW, "CSF only", p_plasma < P_SHOW, "Plasma only",
                        default = "Neither"), levels = names(SIG_COL))]

# CSF hotspots first, then by number of targets in the hotspot's fluid
ord <- unique(d[, .(regulator, hotspot_fluid, n_max = pmax(n_csf, n_plasma))])[
  order(hotspot_fluid != "CSF", -n_max), regulator]

# Counts of significant proteins as a key in the upper-left corner of each panel, one line
# per class in its colour, the same position and size in every panel (no box: it would cut the
# reference lines). Labels are kept out of that corner. The bottom legend keeps only the
# threshold and the light-grey class.
KEY <- c(`CSF only` = "CSF only", `Plasma only` = "Plasma only", `Both fluids` = "Both")
panel <- function(r) {
  x <- d[regulator == r]
  lim <- max(abs(c(x$beta_csf, x$beta_plasma))) * 1.08
  n <- table(x$sig)
  key <- data.table(sig = names(KEY), x = -0.94 * lim, y = lim * (0.9 - 0.15 * (0:2)),
                    lab = sprintf("%s: %d", KEY, as.integer(n[names(KEY)])))
  lab <- x[sig != "Neither"][order(pmin(p_csf, p_plasma))][seq_len(min(.N, N_LABEL))]
  # ggrepel avoids every point it is given: the labelled proteins plus a grid of unlabelled
  # dummy points over the count key, so no label is placed on the key.
  rep <- rbind(lab[, .(beta_plasma, beta_csf, gene)],
               CJ(beta_plasma = lim * seq(-0.94, -0.2, length.out = 12),
                  beta_csf = lim * seq(0.9, 0.42, length.out = 6))[, gene := ""])
  # labels of points high in the panel start to their right, away from the key, so that
  # ggrepel is not trapped between the key and the top edge (LRRK2)
  rep[, nx := fifelse(gene != "" & beta_csf > 0.4 * lim, 0.25 * lim, 0)]
  ggplot(x, aes(beta_plasma, beta_csf)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey60") +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.25, linetype = "dashed", colour = "grey40") +
    geom_point(data = x[order(sig != "Neither")], aes(colour = sig, size = sig)) +
    geom_text_repel(data = rep, aes(label = gene), size = pt_size(5), seed = 1, nudge_x = rep$nx,
                    segment.size = 0.2, min.segment.length = 0, max.overlaps = Inf,
                    point.size = 0.9, xlim = c(-lim, lim), ylim = c(-lim, lim),
                    box.padding = 0.3, force = 3, force_pull = 0.3, max.iter = 1e6, max.time = 10) +
    geom_text(data = key, aes(x, y, label = lab, colour = sig), hjust = 0, vjust = 1,
              size = pt_size(5.5), family = FIG_FAMILY, lineheight = 1, show.legend = FALSE) +
    scale_colour_manual(values = SIG_COL, breaks = "Neither", labels = "neither fluid",
                        name = sprintf("P < 0.05/%s in", format(n_prot, big.mark = ",")),
                        guide = guide_legend(override.aes = list(size = 1.5))) +
    scale_size_manual(values = c(0.9, 0.9, 0.9, 0.35), drop = FALSE, guide = "none") +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(title = sprintf("%s  %s (%s)", r, x$lead_snp[1], x$ea[1]),
         subtitle = sprintf("%s hotspot", x$hotspot_fluid[1]),
         x = NULL, y = NULL) +
    theme_bw(base_size = 7) + axes_fig + theme(panel.grid = element_blank())
}

# Axis titles shared: y on the first column, x on the bottom row only (separate title cells
# left white space under the fixed-ratio panels).
cells <- lapply(seq_along(ord), function(i) panel(ord[i]) +
  labs(x = if (i > length(ord) - 4) "β plasma" else NULL, y = if (i %% 4 == 1) "β CSF" else NULL))
fig <- wrap_plots(cells, ncol = 4, guides = "collect") &
  theme_pgd() & theme(legend.position = "bottom")
# Supplementary Figure (manuscript _supp.qmd), saved like the other supplementary figures
save_fig(fig, file.path(OUT_DIR, "figures"), "14_supp_hotspot_effects",
         height_mm = 15 + 52 * ceiling(length(ord) / 4), dpi = 350, raster_device = "ragg",
         max_h_mm = FIG_H_MAX_SUPP_MM)
print(d[, .N, by = .(regulator, sig)][, dcast(.SD, regulator ~ sig, value.var = "N", fill = 0)])
message("14b done: ", length(ord), " panels")
