# Shared look of the main figures. Nature's figure guide: Helvetica or Arial, text 5-7 pt,
# panel letters 8-pt bold lowercase, figures drawn at their final size (183 mm double
# column, at most 170 mm tall) and supplied as vector files. Each main-figure script
# finishes with
#   fig <- fig & theme_pgd()
#   save_fig(fig, OUT_DIR, "name", height_mm)
# theme_pgd() sets only elements no panel blanks (font family, legend, strips, titles,
# tags): adding an element_text over an element_blank would bring a hidden axis back
# (theme_void brain maps, a table panel). Axis text and titles therefore come from each
# script's theme_bw(base_size = 7) (axis text 5.6 pt) or explicit sizes within 5-7 pt.
# Needs ggplot2, loaded by the caller.

source("code/09_statistical_analysis/lib/common.R")

FIG_FAMILY   <- "Helvetica"
FIG_W_MM     <- 183
FIG_H_MAX_MM <- 170
FIG_H_MAX_SUPP_MM <- 255

pt_size <- function(pt) pt / ggplot2::.pt

theme_pgd <- function() ggplot2::theme(
  text          = ggplot2::element_text(family = FIG_FAMILY),
  legend.text   = ggplot2::element_text(size = 6),
  legend.title  = ggplot2::element_text(size = 7),
  strip.text    = ggplot2::element_text(size = 7),
  plot.title    = ggplot2::element_text(size = 7, face = "plain"),
  plot.subtitle = ggplot2::element_text(size = 6),
  plot.tag      = ggplot2::element_text(size = 8, face = "bold"),
  legend.key.size = ggplot2::unit(8, "pt")
)

p_expr <- function(p) vapply(p, function(x) {
  if (x >= 1e-3) return(sprintf('italic(P)=="%s"', formatC(x, digits = 2, format = "fg")))
  e <- floor(log10(x))
  sprintf('italic(P)==%.1f%%*%%10^%d', x / 10^e, e)
}, "")

guide_cbar <- function(..., theme = NULL) {
  th <- ggplot2::theme(legend.frame = ggplot2::element_rect(colour = "grey50", linewidth = 0.2))
  ggplot2::guide_colourbar(..., theme = if (is.null(theme)) th else th + theme)
}

save_fig <- function(fig, out_dir, name, height_mm, width_mm = FIG_W_MM,
                     dpi = 300, raster_device = c("cairo", "ragg"), max_h_mm = FIG_H_MAX_MM) {
  raster_device <- match.arg(raster_device)
  if (height_mm > max_h_mm) stop(name, ": ", height_mm, " mm is taller than ", max_h_mm, " mm")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(out_dir, paste0(name, ".png"))
  if (raster_device == "ragg") {
    ggplot2::ggsave(f, fig, width = width_mm, height = height_mm, units = "mm",
                   dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(f, fig, width = width_mm, height = height_mm, units = "mm",
                   dpi = dpi, device = "png", type = "cairo")
  }
  if (!file.exists(f) || file.info(f)$size == 0) stop("not written: ", f)
  message("Saved: ", f, " (", width_mm, " x ", height_mm, " mm)")
}


axes_fig <- ggplot2::theme(
  axis.text.x = ggplot2::element_text(size = 6), axis.text.y = ggplot2::element_text(size = 6),
  axis.title.x = ggplot2::element_text(size = 7), axis.title.y = ggplot2::element_text(size = 7))

FLUID_COL <- c(CSF = "#0072B2", Plasma = "#D55E00")
BETA_COL <- c(low = "#3B6BB0", mid = "white", high = "#E8735A")
CLASS_COL <- c(shared = "grey60", present = "#A9BEDD", `effect-specific` = BETA_COL[["high"]],
               unresolved = "grey85")
PLATFORM_COL <- c(`exact lead` = FLUID_COL[["Plasma"]], `same locus` = "#EAAE7F",
                  `different locus` = "grey60", `no SomaScan signal` = "grey90")
BRAIN_COL <- c(specific = BETA_COL[["high"]], any = "#F4B9AC")
NOVEL_COL <- c(novel = BETA_COL[["high"]], reference = "#7570B3")
NOVELTY_CLS_COL <- c(known = CLASS_COL[["present"]], detected = "#7B8FCB", unresolved = "#C9CEDF",
                     B = BRAIN_COL[["any"]], A = NOVEL_COL[["novel"]], C = "#E8B04B")
NEW_SIGNAL_COL <- "#1B9E77"
PROT_COL <- c(NPTX2 = "#7B3294", NCAM1 = "#1B7837")
STAGE_COL <- c(Early = "#E9A17F", Core = "#CD6859", Late = "#B94B42")
VEP_COL <- c("Protein-altering" = "#b2182b", "Splice region" = "#e6550d", "5' UTR" = "#fdae6b",
             "3' UTR" = "#fdd0a2", "Synonymous" = "#969696", "Non-coding exon" = "#d9d9d9",
             "Up/downstream" = "#c6dbef", "Intronic" = "#6baed6", "Intergenic" = "#08519c")
VEP_SOFT_COL <- vapply(VEP_COL, function(col) {
  z <- grDevices::col2rgb(col) / 255
  grDevices::rgb(z[1] * .7 + .3, z[2] * .7 + .3, z[3] * .7 + .3)
}, character(1))
VEP_SOFT_COL[["Protein-altering"]] <- VEP_COL[["Protein-altering"]]

theme_compact <- function() ggplot2::theme_classic(base_size = 7, base_family = FIG_FAMILY) +
  ggplot2::theme(text = ggplot2::element_text(colour = "grey15"),
    axis.text = ggplot2::element_text(size = 6.2, colour = "grey15"),
    axis.title = ggplot2::element_text(size = 7),
    axis.line = ggplot2::element_line(linewidth = .25, colour = "grey45"),
    axis.ticks = ggplot2::element_line(linewidth = .25, colour = "grey45"),
    axis.ticks.length = ggplot2::unit(1.5, "pt"),
    plot.title = ggplot2::element_text(size = 7.2, face = "plain", hjust = 0,
                                      margin = ggplot2::margin(b = 4)),
    plot.subtitle = ggplot2::element_text(size = 6, colour = "grey40", margin = ggplot2::margin(b = 4)),
    plot.tag = ggplot2::element_text(size = 8, face = "bold"), plot.tag.position = "topleft",
    legend.text = ggplot2::element_text(size = 6), legend.title = ggplot2::element_text(size = 6.5),
    legend.key.size = ggplot2::unit(6, "pt"), legend.key.spacing.x = ggplot2::unit(2, "pt"),
    legend.key.spacing.y = ggplot2::unit(1, "pt"), legend.spacing.x = ggplot2::unit(2, "pt"),
    legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = ggplot2::unit(2, "pt"),
    strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 6.5, face = "plain"),
    panel.grid = ggplot2::element_blank(), plot.margin = ggplot2::margin(3, 4, 3, 3))
LEVEL_COL <- c(Low = BETA_COL[["low"]], Middle = "grey60", High = BETA_COL[["high"]])

LD_BREAKS <- c(0, 0.2, 0.4, 0.6, 0.8, 1.0001)
LD_LABELS <- c("0\u20130.2", "0.2\u20130.4", "0.4\u20130.6", "0.6\u20130.8", "0.8\u20131")
LD_COLS   <- c("#2C3E8C", "#7FB8DA", "#5CB85C", "#EEA236", "#D43F3A")
LEAD_COL  <- "#7B3294"
LEAD_LINE_COL <- "#E57373"
GW_LINE <- ggplot2::geom_hline(yintercept = -log10(P_GWS), linetype = 3, colour = "grey55",
                               linewidth = .3)

font_layers <- function(p) {
  for (l in p$layers) if (inherits(l$geom, c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel")))
    l$aes_params$family <- FIG_FAMILY
  p
}
