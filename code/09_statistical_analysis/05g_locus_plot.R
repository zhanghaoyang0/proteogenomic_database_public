#!/usr/bin/env Rscript
# Locus panels of the redesigned protein-disease figure, from the tables 05f writes:
# one column per case (EGFR - Alzheimer disease, CSF only; GRN - Alzheimer disease, both
# fluids), stacking
# the disease GWAS, CSF pQTL and plasma pQTL, each as -log10 P coloured by LD r2 with
# the disease lead above a strip with the SuSiE PIP of that track's credible-set
# variants (points), and the protein's own gene below. A diamond marks each track's lead
# variant (the highest-PIP variant of its credible set), as in Fig. 3b. The variants in both
# the disease and the CSF credible sets, the ones the colocalization rests on (EGFR two,
# r2 0.95; GRN rs5848 alone), are red in the PIP strips. The disease lead is
# named only at GRN, where it is the one shared variant. The view is the disease lead +/- 250 kb (the SuSiE
# window is +/- 500 kb, too wide to label the genes). CD58 is shown at
# 117.00-117.16 Mb and GRN at the disease lead +/-100 kb. Look after the GWAS / eQTL locus
# panels the author pointed to (2026-10-27; Fig. 3c,f of doi:10.1038/s41588-024-01896-3).
#
# Plotting only. Panels b-c of 05_protein_disease.png: 05c_plot.R sources this file
# with PANEL_EXPORT_ONLY set and calls case_column(). Run on its own it saves a preview,
# tmp/proteogenomic_database/05g_locus.png at the repo root.
# Usage: Rscript code/09_statistical_analysis/05g_locus_plot.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("code/09_statistical_analysis/lib/fig_theme.R")
PGD <- "."
OUT_DIR <- "tmp/proteogenomic_database"
dir.create(OUT_DIR, showWarnings = FALSE)

tr    <- fread(file.path(PGD, "output", "05f_locus_tracks.csv.gz"))
genes <- fread(file.path(PGD, "output", "05f_locus_genes.csv"))
meta  <- fread(file.path(PGD, "output", "05f_locus_meta.csv"))

# EGFR replaced CD58 - multiple sclerosis on 2026-11-26: CD58's MR direction runs against the
# known biology (protective alleles raise CD58) and its plasma signal is attenuated, not
# absent. 05f also builds CD58 and SERPINF2; only the shown cases are kept.
CASE_ORDER <- c("EGFR", "GRN")
DISEASE_SHORT <- c("Multiple sclerosis" = "MS", "Alzheimer disease" = "AD")
# Colours, LD bins and line styles from lib/fig_theme.R, shared with Fig. 5c-e (10d).
NA_COL <- "grey80"
GENE_COL <- "grey15"
CD58_VIEW <- c(117e6, 117.16e6)
# EGFR: from the colocalizing credible set upstream of the gene (54.94-54.97 Mb) to the
# gene's first exons, with the further CSF credible sets inside the gene (55.13-55.25 Mb)
EGFR_VIEW <- c(54.85e6, 55.28e6)
GRN_VIEW_HALF <- 1e5

tr[, `:=`(mlp = -log10(pmax(p, 1e-300)), ld = cut(r2, LD_BREAKS, LD_LABELS, right = FALSE))]

ax_theme <- theme_classic(base_size = 7) +
  theme(axis.text = element_text(size = 5.6, colour = "black"),
        axis.title = element_text(size = 6),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        plot.title = element_text(size = 6.5, hjust = 0.5, margin = margin(b = 1)),
        plot.title.position = "panel",
        plot.margin = margin(1, 2, 1, 2))
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
              axis.title.x = element_blank(), axis.line.x = element_blank())

case_column <- function(g) {
  d  <- tr[gene == g]
  m  <- meta[gene == g]
  dz <- DISEASE_SHORT[[m$disease[1]]]
  lead_snp <- m$disease_lead[1]
  lead_pos <- d[track == "Disease" & snp == lead_snp, pos[1]]
  if (is.na(lead_pos)) stop(g, ": disease lead ", lead_snp, " not in the disease track")
  # each track's lead variant: the highest-PIP variant of its credible set
  tl <- d[in_cs == TRUE, .SD[which.max(pip)], by = track]
  # the labelled disease lead must be the disease credible set's lead, or the diamond and
  # the label (and the r2 reference) would name different variants
  stopifnot(tl[track == "Disease", snp] == lead_snp)
  # likewise each pQTL track's diamond must be its colocalizing protein lead (05f meta), not
  # the top variant of another credible set in the window
  pl <- merge(m[, .(track = fluid, protein_lead)], tl[, .(track, snp)], by = "track", all.x = TRUE)
  stopifnot(nrow(pl) == nrow(m), pl$snp == pl$protein_lead)
  view_bp <- switch(g,
                    CD58 = CD58_VIEW,
                    EGFR = EGFR_VIEW,
                    GRN = lead_pos + c(-GRN_VIEW_HALF, GRN_VIEW_HALF),
                    stop("no display window for ", g))
  xr <- view_bp / 1e6
  x_breaks <- if (g == "CD58") c(117.00, 117.04, 117.08, 117.12) else scales::pretty_breaks(4)(xr)
  d <- d[pos / 1e6 >= xr[1] & pos / 1e6 <= xr[2]]
  shared <- intersect(d[track == "Disease" & in_cs, pos], d[track == "CSF" & in_cs, pos])
  stopifnot(length(shared) > 0)
  shared_all <- intersect(tr[gene == g & track == "Disease" & in_cs, pos],
                          tr[gene == g & track == "CSF" & in_cs, pos])
  if (!all(shared_all >= view_bp[1] & shared_all <= view_bp[2]))
    stop(g, ": display window excludes disease/CSF credible-set variants")
  # The shared variants are marked only by the red points of the PIP strips; a line (one
  # variant) or band (the interval of several) repeated them with a second mark.
  xs <- scale_x_continuous(limits = xr, breaks = x_breaks,
                           labels = function(x) sprintf("%.2f", x), expand = c(0, 0))

  assoc <- function(t, title) {
    dt <- d[track == t]
    setorder(dt, r2, na.last = FALSE)                     # high-LD points drawn on top
    # The top 25% of the track is left for the lead's rsID, above both the data and the
    # genome-wide line.
    ytop <- max(dt$mlp, -log10(P_GWS)) / 0.75
    p <- ggplot(dt, aes(pos / 1e6, mlp)) + GW_LINE +
      geom_blank(data = data.frame(x = xr[1], y = ytop), aes(x, y)) +
      geom_point(aes(colour = ld), size = 0.8, stroke = 0) +
      # every LD bin present (invisibly) in every track, so the keys of the two columns are
      # identical and patchwork collects them into one
      geom_point(data = data.frame(x = xr[1], y = 0, ld = factor(LD_LABELS, levels = LD_LABELS)),
                 aes(x, y, colour = ld), alpha = 0, inherit.aes = FALSE) +
      geom_point(data = tl[track == t], shape = 23, size = 1.5,
                 fill = LEAD_COL, colour = "black", stroke = 0.2) +
      scale_colour_manual(values = setNames(LD_COLS, LD_LABELS), breaks = LD_LABELS,
                          na.value = NA_COL, drop = FALSE,
                          name = expression(italic(r)^2 ~ "with disease lead"),
                          guide = guide_legend(nrow = 1, override.aes = list(size = 1.6, alpha = 1))) +
      # ticks over the data only, about three to a track (the tracks are ~8 mm tall);
      # bottom headroom keeps the 0 label clear of the PIP strip's 1 below it
      scale_y_continuous(breaks = function(l) pretty(c(0, l[2] * 0.6), 2),
                         expand = expansion(mult = c(0.1, 0))) +
      # Same wording as the Fig. 3b and 4c,d locus plots; expression(-log[10]...) set the
      # minus apart as "− log".
      # Track title centred above the panel (not over the y axis), as in Fig. 3b and 4c,d.
      xs + labs(y = "−log₁₀ P", title = parse(text = title)[[1]]) + ax_theme + no_x
    # The disease lead is named only where one variant carries the shared signal (GRN
    # rs5848); with several shared variants (EGFR two) a name would single out one of them.
    if (t == "Disease" && length(shared) == 1L) p <- p +
      # centred above the lead, in a white box
      geom_label(data = dt[pos == lead_pos], aes(label = snp), hjust = 0.5, vjust = -0.6,
                 size = pt_size(5), family = FIG_FAMILY, fill = "white", linewidth = 0,
                 label.padding = unit(0.5, "pt"))
    p
  }
  pip <- function(t) {
    dt <- d[track == t & in_cs]
    p <- ggplot(dt, aes(pos / 1e6, pip)) +
      geom_hline(yintercept = 1, colour = "grey85", linewidth = 0.2) +
      # padded so its 1 and 0 labels clear the 0 of the track above and the next title
      xs + scale_y_continuous(limits = c(-0.3, 1.3), breaks = c(0, 1), expand = c(0, 0)) +
      # Vertical like the -log10 P titles (2026-11-12): horizontal, it widened the title
      # column and pushed every -log10 P title away from its axis.
      labs(y = "PIP") + ax_theme + no_x
    # points at their PIP (no stems), red for the variants also in the other credible set
    # of the disease-CSF pair, grey otherwise; diamonds are kept for the lead variants above
    dt[, sh := pos %in% shared]
    setorder(dt, sh)
    if (nrow(dt)) p + geom_point(aes(colour = sh), size = 1, stroke = 0) +
      scale_colour_manual(values = c(`TRUE` = LEAD_LINE_COL, `FALSE` = "grey45"), guide = "none")
    else p + annotate("text", x = xr[1], y = 0.5, label = "No fine-mapped signal", hjust = -0.05,
                      size = pt_size(5), colour = "grey40", family = FIG_FAMILY)
  }

  # the protein's own gene only, named below its bar; the other genes in the window
  # (20 at GRN) are too small to name and are left out
  gg <- genes[gene == g & symbol == g]
  stopifnot(nrow(gg) == 1)
  gg[, `:=`(x0 = pmax(start, xr[1] * 1e6), x1 = pmin(end, xr[2] * 1e6))]
  # label kept inside the view, so a gene running off either edge keeps its name
  gg[, lx := pmin(pmax((x0 + x1) / 2e6, xr[1] + 0.04 * diff(xr)), xr[2] - 0.04 * diff(xr))]
  gp <- ggplot(gg) +
    geom_segment(aes(x = x0 / 1e6, xend = x1 / 1e6, y = 0, yend = 0),
                 colour = GENE_COL, linewidth = 1.2) +
    geom_text(aes(x = lx, y = -0.35, label = symbol), fontface = "bold.italic",
              colour = GENE_COL, size = pt_size(5), family = FIG_FAMILY, vjust = 1) +
    scale_y_continuous(limits = c(-1, 0.4)) +
    coord_cartesian(clip = "off") +
    xs + labs(x = sprintf("Chromosome %s (Mb)", d$chr[1]), y = NULL) + ax_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank())

  # a gap after each track's PIP strip, so the association and PIP rows read as one
  # group per track (disease, CSF, plasma)
  gap <- plot_spacer()
  wrap_plots(
    assoc("Disease", sprintf("%s~GWAS", dz)), pip("Disease"), gap,
    assoc("CSF", sprintf("CSF~'%s'~pQTL", g)), pip("CSF"), gap,
    assoc("Plasma", sprintf("Plasma~'%s'~pQTL", g)), pip("Plasma"),
    gp, ncol = 1, heights = c(3.2, 1.3, 0.35, 3.2, 1.3, 0.35, 3.2, 1.3, 1))
}

tr <- tr[gene %in% CASE_ORDER]
stopifnot(setequal(unique(tr$gene), CASE_ORDER))
if (!exists("PANEL_EXPORT_ONLY")) {
# the identical r2 scales of the six association panels collect into one legend
fig <- (case_column("EGFR") | case_column("GRN")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = 6),
        legend.title = element_text(size = 6))
fig <- fig & theme(text = element_text(family = FIG_FAMILY))
save_fig(fig, OUT_DIR, "05g_locus", height_mm = 95)
message("05g_locus_plot done")
}
