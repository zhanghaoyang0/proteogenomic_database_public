# The trans-hotspot panel: the trans-protein count per locus across the genome
# (01_pqtl_architecture.png c). Plotting only, from the table 01b_hotspot_data.R writes,
# so 01d_plot.R draws it without re-running 01b (which needs the cluster's VEP
# annotation). Needs ggplot2, lib/common.R (CHR_LEN_HG19, HOTSPOT_MIN) and
# lib/fig_theme.R (FLUID_COL).
#   loci     - 01b_hotspot_loci.csv

hotspot_autosomes <- as.character(1:22)
hotspot_chr_len <- CHR_LEN_HG19[hotspot_autosomes]
hotspot_chr_offset <- CHR_OFFSET_HG19[hotspot_autosomes]

make_hotspot_map <- function(loci, label_size = 3, headroom = 0.12,
                             base_size = 14, title_size = 13, legend_size = 11,
                             short_labels = FALSE, y_title = "N of trans-target proteins",
                             near_frac = 0.04, pair_push = 0.3) {
  autosome_end <- sum(hotspot_chr_len)

  plot_d <- copy(loci)
  plot_d[is.na(regulator), regulator := ""]
  plot_d[, x := to_linear(chr, lead_pos)]
  plot_long <- melt(
    plot_d, id.vars = c("x", "chr", "n_proteins"),
    measure.vars = c("n_csf", "n_plasma"),
    variable.name = "fluid", value.name = "n_fluid"
  )
  plot_long[, fluid := factor(fifelse(fluid == "n_csf", "CSF", "Plasma"),
                              levels = c("CSF", "Plasma"))]
  plot_long <- plot_long[n_fluid > 0]
  plot_long[, is_hotspot := n_fluid >= HOTSPOT_MIN]
  plot_long[, class := factor(fifelse(is_hotspot, as.character(fluid), "other"),
                              levels = c("other", "CSF", "Plasma"))]
  plot_d[, lab := fifelse(regulator != "",
                          sprintf("'chr%s: '*italic('%s')", chr, regulator),
                          sprintf("'chr%s'", chr))]
  plot_d[, lab_short := fifelse(regulator != "", sprintf("italic('%s')", regulator), lab)]
  n_before <- nrow(plot_long)
  plot_long <- merge(plot_long, plot_d[, .(x, lab, lab_short)], by = "x", all.x = TRUE)
  stopifnot(nrow(plot_long) == n_before)

  x_breaks <- unname(hotspot_chr_offset + hotspot_chr_len / 2)
  odd <- seq(1, length(hotspot_autosomes), 2)
  stripe_df <- data.frame(xmin = hotspot_chr_offset[odd],
                          xmax = hotspot_chr_offset[odd] + hotspot_chr_len[odd])

  hs <- plot_long[is_hotspot == TRUE]
  near <- near_frac * autosome_end
  setorder(hs, fluid, x)
  hs[, `:=`(gap_next = shift(x, type = "lead") - x, gap_prev = x - shift(x)), by = fluid]
  hs[, hjust := 0.5]
  hs[(gap_next < near) %in% TRUE, hjust := 0.5 + pair_push]
  hs[(gap_prev < near) %in% TRUE, hjust := 0.5 - pair_push]
  ggplot(plot_long, aes(x, n_fluid)) +
    geom_rect(
      data = stripe_df,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      fill = "grey94", inherit.aes = FALSE
    ) +
    geom_hline(yintercept = HOTSPOT_MIN, linetype = "dashed", colour = "grey50",
               linewidth = 0.3) +
    geom_segment(aes(xend = x, yend = 0), colour = "grey70", linewidth = 0.3) +
    geom_point(aes(fill = class, size = class, alpha = class), shape = 21, stroke = 0.25,
               colour = "grey30") +
    geom_text(
      data = hs, aes(label = if (short_labels) lab_short else lab, hjust = hjust),
      parse = TRUE, size = label_size, colour = "grey15", vjust = -0.8
    ) +
    scale_fill_manual(
      values = c(other = "grey55", FLUID_COL),
      labels = c(other = "Trans locus", CSF = "CSF hotspot", Plasma = "Plasma hotspot"),
      name = NULL,
      guide = guide_legend(override.aes = list(size = 2.4))
    ) +
    scale_size_manual(values = c(other = 1.65, CSF = 2.1, Plasma = 2.1), guide = "none") +
    scale_alpha_manual(values = c(other = 0.7, CSF = 1, Plasma = 1), guide = "none") +
    facet_wrap(~ fluid, ncol = 1, scales = "free_y", strip.position = "right") +
    scale_x_continuous(
      breaks = x_breaks, labels = hotspot_autosomes, limits = c(0, autosome_end),
      expand = expansion(mult = 0, add = 0), name = "Chromosome"
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, headroom)),
      name = y_title
    ) +
    coord_cartesian(clip = "off") +
    theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 6, angle = 90, vjust = 0.5, hjust = 1),
      axis.title = element_text(size = title_size),
      strip.background = element_blank(),
      strip.text = element_text(size = title_size - 1),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.text = element_text(size = legend_size),
      legend.key.spacing.x = unit(6, "pt"),
      legend.margin = margin(0, 0, -2, 0),
      plot.margin = margin(6, 8, 6, 6)
      )
}
