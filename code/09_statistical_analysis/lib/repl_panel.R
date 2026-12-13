# BioFINDER-2 vs BioFINDER-1 effect sizes of the credible-set sentinels (Supplementary
# Fig. 1a), drawn from 01a_fig1_replication.csv. In a lib because 09h_plot_novelty.R puts it
# above the replication of previously unmatched associations in the same figure.
# Needs data.table, ggplot2 and lib/fig_theme.R (FLUID_COL), loaded by the caller.

# Keys below each panel, compact and without a title (the caption says what r and % are);
# inside the panel their white box cut the reference lines (Supplementary Fig. 1, 2026-11-27).
KEY_BELOW <- ggplot2::theme(legend.position = "bottom", legend.direction = "vertical",
  legend.title = ggplot2::element_blank(), legend.text = ggplot2::element_text(size = 6),
  legend.key.size = ggplot2::unit(0.55, "lines"), legend.key.spacing.y = ggplot2::unit(0, "pt"),
  legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = ggplot2::unit(2, "pt"))
read_repl <- function(out_dir) {
  f <- file.path(out_dir, "01a_fig1_replication.csv")
  if (!file.exists(f)) stop("Missing ", f, ": run 01a_pqtl_data.R first.")
  d <- data.table::fread(f)
  d[, cis_lab := factor(cis_lab, levels = c("cis", "trans"))]
  d
}

# BF2 vs BF1 sentinel effect sizes, one square per fluid, each with its own key (cis and
# trans of that fluid). The two nested test sets (exact assay, cross-assay) are pooled and
# the distinction is left to the caption; 01a_pqtl_data.R defines them and the replication
# rule. Colour is fluid, shape is cis (triangle) or trans (circle), as in Fig. 1.
# Returns a two-plot patchwork, the y title on the left square only.
make_repl <- function(d) {
  r <- copy(d)
  lim <- max(abs(c(r$bf2_beta, r$bf1_beta)), na.rm = TRUE)
  # Per fluid x cis/trans: correlation of the effects and the share replicated (same
  # direction and BF1 P < 0.05, the number the text quotes). These are the key labels.
  st <- r[, .(rho = cor(bf2_beta, bf1_beta, use = "complete.obs"),
              pct = 100 * mean(passed, na.rm = TRUE)), keyby = .(fluid_lab, cis_lab)]
  stopifnot(nrow(st) == 4, !anyNA(st$rho), !anyNA(st$pct))
  one <- function(fl) {
    rf <- r[fluid_lab == fl]
    sf <- st[fluid_lab == fl]
    # A share that rounds to 100% but is not 100% reads ">99%", so the key never claims all replicated.
    pct_lab <- fifelse(sf$pct < 100 & round(sf$pct) == 100, ">99%", sprintf("%.0f%%", sf$pct))
    keys <- setNames(sprintf('italic("%s")*":"~italic(r) == "%.2f"*","~"%s"',
                             sf$cis_lab, sf$rho, pct_lab), as.character(sf$cis_lab))
    col <- FLUID_COL[[fl]]
    # BF1 on x: read left to right as "how did it hold up in BF1"; r is symmetric.
    ggplot(rf, aes(bf1_beta, bf2_beta)) +
      geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
      geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
      geom_point(aes(shape = cis_lab), colour = col, fill = col, size = 1.05, stroke = 0.3,
                 alpha = 0.7) +
      scale_shape_manual(values = c(cis = 24, trans = 21), labels = function(x) parse(text = keys[x]),
                         name = NULL, drop = FALSE,
                         guide = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
      coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
      # The cohort names alone do not say which side is which; discovery/replication does.
      labs(title = fl, x = "BioFINDER-1 effect (replication)", y = "BioFINDER-2 effect (discovery)") +
      theme_bw(base_size = 7) +
      theme(panel.grid = element_blank(), axis.title = element_text(size = 7),
            axis.text = element_text(size = 6), plot.title = element_text(size = 7, hjust = 0.5),
            axis.title.x = element_text(margin = margin(t = 2))) +
      KEY_BELOW
  }
  # y title on the left square only, one x title for both (collected)
  (one("CSF") | (one("Plasma") + labs(y = NULL))) + plot_layout(axis_titles = "collect_x")
}

# BF2 effects in amyloid-negative vs amyloid-positive participants (Supplementary Fig. 1c),
# from 10b_pqtl_context.csv, in the style of make_repl: one square per fluid, signed
# effects, identity line, shape cis/trans, key below with r per class. APOE +- 1 Mb is left
# out, as in 10b. Each square is titled with its fluid, as in a. The signals with an
# FDR-significant interaction are marked in red and labelled with their protein, the label
# below-right of the point (the empty side under the identity line) and kept inside the square.
make_amyloid <- function(out_dir, fdr_max = 0.05) {
  f <- file.path(out_dir, "10b_pqtl_context.csv")
  if (!file.exists(f)) stop("Missing ", f, ": run code/09_statistical_analysis/local/10b first.")
  r <- data.table::fread(f)[modifier == "abeta" & apoe_region == FALSE &
                              !is.na(beta_pos) & !is.na(beta_neg)]
  r[, cis_lab := factor(fifelse(is_cis, "cis", "trans"), levels = c("cis", "trans"))]
  lim <- max(abs(c(r$beta_neg, r$beta_pos)))
  st <- r[, .(rho = cor(beta_neg, beta_pos)), keyby = .(fluid, cis_lab)]
  stopifnot(nrow(st) == 4, !anyNA(st$rho), r[fdr_int < fdr_max, .N] >= 1)
  one <- function(fl) {
    rf <- r[fluid == fl]
    sf <- st[fluid == fl]
    keys <- setNames(sprintf('italic("%s")*":"~italic(r) == "%.2f"', sf$cis_lab, sf$rho),
                     as.character(sf$cis_lab))
    col <- FLUID_COL[[fl]]
    hit <- rf[fdr_int < fdr_max][, `:=`(lx = pmin(beta_neg + 0.5, lim - 0.9), ly = beta_pos - 0.65)]
    ggplot(rf, aes(beta_neg, beta_pos)) +
      geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
      geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
      geom_point(aes(shape = cis_lab), colour = col, fill = col, size = 1.05, stroke = 0.3,
                 alpha = 0.7) +
      geom_point(data = hit, aes(shape = cis_lab), colour = "black", fill = "red3", size = 2,
                 stroke = 0.4, show.legend = FALSE) +
      geom_segment(data = hit, aes(xend = lx, yend = ly), linewidth = 0.25, colour = "grey30") +
      geom_text(data = hit, aes(lx, ly, label = gene), hjust = 0, vjust = 0.5, nudge_x = 0.04,
                size = pt_size(6), family = FIG_FAMILY, colour = "grey10") +
      scale_shape_manual(values = c(cis = 24, trans = 21), labels = function(x) parse(text = keys[x]),
                         name = NULL, drop = FALSE,
                         guide = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
      coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
      labs(title = fl, x = expression("A" * beta * "-negative effect"),
           y = expression("A" * beta * "-positive effect")) +
      theme_bw(base_size = 7) +
      theme(panel.grid = element_blank(), axis.title = element_text(size = 7),
            axis.text = element_text(size = 6), plot.title = element_text(size = 7, hjust = 0.5),
            axis.title.x = element_text(margin = margin(t = 2))) +
      KEY_BELOW
  }
  (one("CSF") | (one("Plasma") + labs(y = NULL))) + plot_layout(axis_titles = "collect_x")
}
