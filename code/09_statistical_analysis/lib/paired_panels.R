#!/usr/bin/env Rscript
# What the paired individual-level data add. Plotting only, from the summary table the
# individual-level script code/09_statistical_analysis/local/10a writes, so it runs anywhere without the individual
# data. Sourced by 03c_plot_annotation.R, which draws everything; nothing is drawn here
# (code/10_plot.R until 2026-12-04).
#   fh       the paired signals with their class and display_class (03c's Fig. 4a)
#   make_b   single-fluid class shares by discovery P and fluid (winner's curse), a of
#            03_supp_single_fluid.png
# APOE +- 1 Mb is left out, as in the 10a summary.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("code/09_statistical_analysis/lib/fig_theme.R")   # theme_pgd, save_fig, pt_size
IN_DIR <- "output"

read_out <- function(name) {
  f <- file.path(IN_DIR, name)
  if (!file.exists(f)) stop("Missing ", f, ": run the script in code/09_statistical_analysis/local/ that writes it.")
  fread(f)
}

# Validated with the dataviz palette checker (CVD and normal-vision separation pass).
# Shared is light grey: in panel a it is the background the single-fluid classes are
# read against, and panel b has no shared signals.
# CLASS_COL (the class colours) is shared, in lib/fig_theme.R.
CLASS_LAB <- c(shared = "Shared (both fluids)", present = "Concordant",
               `effect-specific` = "Divergent", unresolved = "Undetermined")
# Legend order and panel-a draw order (later on top): the classes the figure is about last.
DRAW_ORDER <- c("shared", "unresolved", "present", "effect-specific")

# The supplement is drawn at print size (183 mm), so its text is 5-7 pt.
theme_supp <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
        strip.background = element_blank())

# ---- data -------------------------------------------------------------------
fh <- read_out("10a_fluid_heterogeneity.csv")[apoe_region == FALSE]
p_lead <- read_out("S1_pqtl_finemapping.csv.gz")[is_cs_lead == TRUE, .(cs_key, p_gwas = p)]
n0 <- nrow(fh)
fh <- merge(fh, p_lead, by = "cs_key")
fh[, class := paired_code(class)]   # lib/common.R: attenuated + detection-limited = present
stopifnot(nrow(fh) == n0, all(fh$class %in% names(CLASS_COL)))
fh[, class := factor(class, levels = names(CLASS_COL))]

# ---- display classes of Fig. 4a (03c) -------------------------------------------
MAIN_COL <- setNames(CLASS_COL[c("effect-specific", "present", "shared", "unresolved")],
                     c("Divergent", "Concordant", "Shared (both fluids)", "Undetermined"))
fh[, display_class := factor(fcase(class == "effect-specific", "Divergent",
  class == "present", "Concordant", class == "shared", "Shared (both fluids)",
  default = "Undetermined"), levels = names(MAIN_COL))]

# ---- b: class shares by GWAS P in the fluid of detection -----------------------------------------
make_b <- function() {
  one <- fh[class != "shared"]
  one[, p_bin := factor(fcase(p_gwas > 1e-10, "weak", p_gwas > 1e-20, "mid", default = "strong"),
                        levels = c("weak", "mid", "strong"))]
  d <- one[, .N, by = .(disc_fluid, p_bin, class)]
  d[, share := N / sum(N), by = .(disc_fluid, p_bin)]
  n_lab <- one[, .N, by = .(disc_fluid, p_bin)]
  # Divergent share printed on its segment, which sits on top of unresolved
  # (ggplot stacks the first factor level on top, so unresolved is at the bottom).
  es_lab <- merge(d[class == "effect-specific", .(disc_fluid, p_bin, share)],
                  d[class == "unresolved", .(disc_fluid, p_bin, base = share)],
                  by = c("disc_fluid", "p_bin"), all.x = TRUE)
  stopifnot(nrow(es_lab) == nrow(n_lab))
  es_lab[is.na(base), base := 0]
  es_pct <- 100 * mean(one$class == "effect-specific")
  ggplot(d, aes(p_bin, share, fill = class)) +
    # No legend of its own: panel a's, which also has shared, serves both panels.
    geom_col(width = 0.85, colour = "white", linewidth = 0.3, show.legend = TRUE) +
    geom_text(data = es_lab, aes(p_bin, base + share / 2, label = sprintf("%.0f%%", 100 * share)),
              inherit.aes = FALSE, size = pt_size(6), colour = "white", fontface = "bold", family = FIG_FAMILY) +
    geom_text(data = n_lab, aes(p_bin, 1.04, label = N), inherit.aes = FALSE,
              size = pt_size(6), colour = "grey30", family = FIG_FAMILY) +
    # Strips name the fluid each signal was detected in.
    facet_wrap(~ disc_fluid, labeller = as_labeller(c(CSF = "Detected in CSF", Plasma = "Detected in plasma"))) +
    scale_fill_manual(values = CLASS_COL, labels = CLASS_LAB, limits = rev(setdiff(DRAW_ORDER, "shared")),
                      name = NULL, drop = FALSE) +
    # Thresholds in the caption: weak P > 1e-10, moderate 1e-20 to 1e-10, strong P < 1e-20.
    scale_x_discrete(labels = c(weak = "Weak", mid = "Moderate", strong = "Strong")) +
    scale_y_continuous(labels = function(x) paste0(100 * x, "%"), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 1.08), clip = "off") +
    labs(x = "Signal strength", y = "Single-fluid signals",
         subtitle = sprintf("%.0f%% of %s single-fluid signals are divergent",
                            es_pct, format(nrow(one), big.mark = ","))) +
    theme_supp + theme(panel.grid.major.x = element_blank(),
                       plot.subtitle = element_text(size = 7, face = "bold"))
}
