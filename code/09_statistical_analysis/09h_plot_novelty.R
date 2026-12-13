#!/usr/bin/env Rscript
# Previously unmatched primary CSF cis associations (plotting only).
#   Fig. 3 (09_novelty.png)
#     a  minor allele frequency x effect of every primary CSF cis association, coloured
#        by its 09a assoc_class in four display groups; the colour key gives the counts per
#        group; the CSF LRRC25 association of b is marked with b's lead diamond
#     b  LRRC25 locus, in evidence order (2026-12-10; not a causal order): CSF and plasma
#        LRRC25 pQTLs, microglial LRRC25 eQTL, Alzheimer's disease GWAS (09f tracks), each with the rs1985157-C effect and 95% CI
#        (09g_lrrc25_alleles.csv) and, for the pQTLs, PP4 with the AD GWAS. Since 2026-11-26
#        the former c (the same effects as a separate forest) is folded into b, and a
#        replication panel was tried and dropped (the rates are in the text).
#     c  under b's gene track (c under a on 2026-11-28, part of b 2026-11-29, c again 2026-12-10),
#        the working model of the Discussion: the risk allele's four observed associations side
#        by side (lower LRRC25 in CSF, plasma and microglia; higher AD risk; solid), and from
#        microglia only, altered inflammatory activity -> AD (hypothesized, dashed). No arrow
#        joins the fluid boxes to anything, so fluid levels are not drawn as mediators.
#   Supplementary Fig. 1 (09_supp_replication.png)
#     a  BF2 vs BF1 effect sizes of all credible-set sentinels (lib/repl_panel.R, 01a table)
#     b  BF2 vs Olink CSF study effects (07c), unmatched and BF1-untestable CSF signals
#     c  effects in amyloid-negative vs amyloid-positive participants (lib/repl_panel.R, 10b)
# (The supplementary protein-features figure, 09_supp_protein_features.png, is drawn by
# 02_protein_features.R.)
# Run 09f_lrrc25_locus.R once for the regional input tables.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
input <- out <- "output"
source("code/09_statistical_analysis/lib/fig_theme.R")
source("code/09_statistical_analysis/lib/cs_signals.R")
source("code/09_statistical_analysis/lib/repl_panel.R")   # make_repl, read_repl
FONT <- FIG_FAMILY
WINE <- NOVEL_COL[["novel"]]
MATCH <- NOVELTY_CLS_COL[["known"]]
# 09a classes in four display groups: the three that could not be called reported or
# unreported (detected in Western, unresolved, not measured) share one light grey. Reported
# signals are a light blue drawn underneath, so the two unreported groups stand out, each
# in its own clearly different colour (red, teal; a lighter red was hard to tell apart).
L_REP <- "Previously reported signal"; L_FIRST <- "First cis-pQTL for protein"
L_NEW <- "New signal for known pQTL protein"; L_UND <- "Undetermined"
CLS <- data.table(
  assoc_class = c("known", "A", "B", "A, detected in Western", "B, detected in Western", "unresolved", "C"),
  label = c(L_REP, L_FIRST, L_NEW, rep(L_UND, 4)))
DISP_COL <- setNames(c(NOVELTY_CLS_COL[["known"]], WINE, NEW_SIGNAL_COL, "grey88"),
                     c(L_REP, L_FIRST, L_NEW, L_UND))
theme_set(theme_compact())
update_geom_defaults("text", list(family = FONT))

# ---- primary CSF cis associations (09a), outside the MHC --------------------------
cand <- fread(file.path(input, "09a_novel_candidates.csv"))
pri <- cand[is_cis == TRUE & in_mhc == FALSE & assoc_class != "secondary"]
stopifnot(all(pri$assoc_class %in% CLS$assoc_class), !anyDuplicated(pri$protein_assay))
res <- fread(file.path(input, "09e_novel_vs_known.csv"))
pri[, grp := fcase(assoc_class %in% c("A", "B"), "Unmatched", assoc_class == "known", "Matched")]
stopifnot(pri[grp == "Unmatched", .N] == res[metric == "abs_beta", novel_n],
          pri[grp == "Matched", .N] == res[metric == "abs_beta", known_n])
s1 <- fread(file.path(input, "S1_pqtl_finemapping.csv.gz"),
            select = c("cs_key", "is_cs_lead", "bf1_beta"))[is_cs_lead == TRUE]
n0 <- nrow(pri)
pri <- merge(pri, s1[, .(cs_key, bf1_beta)], by = "cs_key", all.x = TRUE)
rp <- unique(fread("info/bf_protein/replication/bf1_targeted_replication.tsv.gz",
                   select = c("cohort", "bf2_assay", "SNP", "bf2_eaf", "bf2_beta"))[cohort == "bf2"],
             by = c("bf2_assay", "SNP"))
pri <- merge(pri, rp[, .(protein_assay = bf2_assay, snp = SNP, bf2_eaf, bf2_beta)],
             by = c("protein_assay", "snp"), all.x = TRUE)
stopifnot(nrow(pri) == n0, all(abs(pri$beta - pri$bf2_beta) < 1e-3, na.rm = TRUE))
pri[, maf := pmin(bf2_eaf, 1 - bf2_eaf)]
message(sprintf("a: %d of %d primary associations with a frequency", pri[!is.na(maf), .N], n0))

# ---- a: MAF x effect, inset counts -------------------------------------------------
pri <- merge(pri, CLS, by = "assoc_class", all.x = TRUE)
stopifnot(nrow(pri) == n0, !anyNA(pri$label))
cnt <- pri[, .N, by = label]
stopifnot(sum(cnt$N) == n0, setequal(cnt$label, names(DISP_COL)))
cnt[, row := factor(label, rev(names(DISP_COL)))]
fwrite(pri[, .N, by = .(assoc_class, label)], file.path(out, "09h_primary_classes.csv"))
# a's key: one point per class in its colour, with the class count (replaced the inset count
# bars on 2026-12-10). cis in italics, as in the text.
key_lab <- lapply(names(DISP_COL), function(l) {
  n <- cnt[label == l, N]
  if (grepl("cis-pQTL", l)) bquote(.(sub(" cis-pQTL.*", "", l)) ~ italic("cis") * "-pQTL" * .(sub(".*cis-pQTL", "", l)) ~ "(" * .(n) * ")")
  else paste0(l, " (", n, ")")
})
sc <- pri[!is.na(maf)]
sc[, top := label %in% c(L_FIRST, L_NEW)]
setorder(sc, top)
# The CSF LRRC25 association shown in b, drawn as b's lead diamond and labelled with a short
# leader into the sparser area below it.
lr_pt <- sc[gene == "LRRC25"]
stopifnot(nrow(lr_pt) == 1L, lr_pt$assoc_class == "A")
lr_lab <- lr_pt[, .(maf, beta, lx = maf + .02, ly = beta - .55, lab = paste0("LRRC25\n", snp))]
f3a <- ggplot(sc, aes(maf, beta, fill = label)) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = .25) +
  geom_point(aes(size = top, alpha = top), shape = 21, colour = "white", stroke = .2) +
  geom_segment(data = lr_lab, aes(x = maf, y = beta - .04, xend = lx, yend = ly + .1),
               linewidth = .25, colour = "grey30", inherit.aes = FALSE) +
  geom_point(data = lr_pt, shape = 23, size = 2.1, fill = LEAD_COL, colour = "grey20", stroke = .3) +
  geom_text(data = lr_lab, aes(lx, ly, label = lab), vjust = 1, lineheight = .95,
            size = pt_size(6), family = FONT, inherit.aes = FALSE) +
  scale_fill_manual(values = DISP_COL, breaks = names(DISP_COL), labels = as.expression(key_lab), name = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  scale_size_manual(values = c(`FALSE` = 1.3, `TRUE` = 1.9), guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = .8, `TRUE` = 1), guide = "none") +
  scale_x_continuous(limits = c(0, .5), breaks = seq(0, .5, .1), expand = c(.01, 0)) +
  labs(tag = "a", x = "Minor allele frequency", y = "Effect (s.d. per effect allele)") +
  # key in the sparse upper right of the panel
  theme(legend.position = "inside", legend.position.inside = c(.99, .99),
        legend.justification.inside = c(1, 1), legend.text = element_text(size = 6.5),
        legend.key.size = unit(7, "pt"), legend.key.spacing.y = unit(1, "pt"),
        legend.background = element_rect(fill = alpha("white", .9), colour = NA))

# ---- b: LRRC25 locus, four tracks, each with the rs1985157-C effect --------------------
tr <- fread(file.path(input, "09f_lrrc25_tracks.csv.gz"))
co <- fread(file.path(input, "09f_lrrc25_coloc.csv"))
al <- fread(file.path(input, "09g_lrrc25_alleles.csv"))
TRK <- c("CSF pQTL", "Plasma pQTL", "Microglia eQTL", "AD GWAS")   # evidence order, top to bottom
lead_pos <- unique(tr[lead_variant == TRUE, POS])
stopifnot(length(lead_pos) == 1L, setequal(unique(tr$track), TRK), all(tr$P > 0),
          all(co[status == "ok" & primary == TRUE, PP4] > .99),
          nrow(al) == 4, setequal(al$signal, TRK), uniqueN(al$ea) == 1, all(al$is_lead))
tr[, `:=`(mlp = -log10(P), ld = cut(r2, LD_BREAKS, LD_LABELS, right = FALSE), track = factor(track, TRK))]
setorder(tr, r2, na.last = FALSE)
TRK_LAB <- c(`AD GWAS` = 'Alzheimer*"\'"*s~disease~GWAS', `CSF pQTL` = 'CSF~LRRC25~pQTL',
             `Plasma pQTL` = 'Plasma~LRRC25~pQTL', `Microglia eQTL` = 'Microglial~italic("LRRC25")~eQTL')
# Effect of the AD risk allele (09g aligns every signal to it) with its 95% CI at the top
# right of each track; PP4 with the AD GWAS under it for the two pQTLs. PP4 above 0.99 is
# shown as "> 0.99": more digits only separate values that mean the same.
lr_pp4 <- c(`CSF pQTL` = co[grepl("o2csf", exposure_id) & primary == TRUE, PP4],
            `Plasma pQTL` = co[grepl("o7plasma", exposure_id) & primary == TRUE, PP4])
stopifnot(length(lr_pp4) == 2)
pp4_lab <- function(x) if (x > 0.99) "PP4 > 0.99" else sprintf("PP4 = %.2f", x)
mn <- function(x) sub("^-", "−", sprintf("%.2f", x))
al[, eff := fifelse(signal == "AD GWAS",
  sprintf("OR %.3f (%.3f–%.3f)", exp(beta), exp(beta - 1.96 * se), exp(beta + 1.96 * se)),
  sprintf("β %s (%s to %s)", mn(beta), mn(beta - 1.96 * se), mn(beta + 1.96 * se)))]
al[, lab := eff]
for (s_ in names(lr_pp4)) al[signal == s_, lab := paste0(eff, "\n", pp4_lab(lr_pp4[[s_]]))]
al[, track := factor(signal, TRK)]
xr <- (lead_pos + c(-150000, 150000)) / 1e6
f3b <- ggplot(tr, aes(POS / 1e6, mlp)) +
  geom_hline(yintercept = -log10(P_GWS), colour = "grey68", linetype = "dotted", linewidth = .3) +
  geom_vline(xintercept = lead_pos / 1e6, colour = LEAD_LINE_COL, linewidth = .35, alpha = .7) +
  geom_point(aes(colour = ld), size = 1, alpha = .8, stroke = 0) +
  geom_point(data = tr[lead_variant == TRUE], shape = 23, size = 2.1,
             fill = LEAD_COL, colour = "grey20", stroke = .3) +
  # the variant named once, above its diamond in the first (CSF) track
  geom_text(data = tr[lead_variant == TRUE & track == TRK[1]], label = al$snp[1],
            vjust = -0.9, size = pt_size(6), family = FONT) +
  geom_text(data = al, aes(x = xr[2] - .003, y = Inf, label = lab), hjust = 1, vjust = 1.15,
            lineheight = .95, size = pt_size(6), family = FONT, inherit.aes = FALSE) +
  scale_colour_manual(values = setNames(LD_COLS, LD_LABELS), drop = FALSE,
                      na.value = "grey78", name = "LD r²", breaks = LD_LABELS) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8, alpha = 1))) +
  # track names centred above each track (strips), not inside its top-left corner
  facet_wrap(~ track, ncol = 1, scales = "free_y", labeller = as_labeller(TRK_LAB, default = label_parsed)) +
  scale_x_continuous(limits = xr, breaks = scales::breaks_pretty(4), expand = c(0, 0)) +
  scale_y_continuous(breaks = function(l) pretty(c(0, l[2] * .7), 3),
                     expand = expansion(mult = c(.04, .45))) +
  # No title: the track names say the locus, and the effect allele (C, every label) is in
  # the caption. The LD key centred on top; the x axis sits under the gene track below.
  labs(tag = "b", x = NULL, y = "−log₁₀ P") +
  theme(strip.text = element_text(size = 6.5, hjust = 0.5, margin = margin(b = 1)),
        panel.spacing.y = unit(8, "pt"),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "top", legend.justification = "center", legend.title = element_text(size = 6.5),
        legend.key.width = unit(5, "pt"), legend.spacing.x = unit(1, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"))
stopifnot(lr_pt$snp == al$snp[1])   # a marks the same variant as b
# Gene track under b: the protein's own gene only, as in Fig. 5b,c (GRCh37, info/gene_info.csv).
gi <- fread("info/gene_info.csv")[gene_symbol == "LRRC25"]
stopifnot(nrow(gi) == 1, gi$chr == "19", gi$gene_start / 1e6 > xr[1], gi$gene_end / 1e6 < xr[2])
f3g <- ggplot(gi) +
  geom_segment(aes(x = gene_start / 1e6, xend = gene_end / 1e6, y = 0, yend = 0),
               colour = "grey15", linewidth = 1.2) +
  geom_text(aes(x = (gene_start + gene_end) / 2e6, y = -0.35, label = gene_symbol), vjust = 1,
            fontface = "bold.italic", colour = "grey15", size = pt_size(5.5), family = FONT) +
  scale_x_continuous(limits = xr, breaks = scales::breaks_pretty(4), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-1, 0.4)) + coord_cartesian(clip = "off") +
  labs(x = "Chromosome 19 (Mb, GRCh37)", y = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())

# ---- b, bottom: working model at the LRRC25 locus --------------------------------------
# The hypothesis of the Discussion under b's gene track, as part of b (2026-11-29; redrawn
# 2026-12-10).
# Source box on top; a bus line with four solid arrows to the four observed associations
# (CSF, plasma, microglia, AD) side by side, none leading to another. Below the microglia
# box a dashed box for the hypothesized mechanism, with dashed arrows from microglia and
# on to AD risk. Fluid boxes edged in the fluid colours.
BW <- .44; BH <- .38; GAP <- .04
NODE <- data.table(x = 1:4, y = 0,
  lab = c("Lower CSF\nLRRC25 protein", "Lower plasma\nLRRC25 protein", "Lower microglial\nLRRC25 expression",
          "Higher\nAlzheimer's\ndisease risk"),
  edge = c(FLUID_COL[["CSF"]], FLUID_COL[["Plasma"]], "grey40", "grey40"))
SRC <- data.table(x = 2.5, y = 1.22, hw = .55, hh = .28,
                  lab = sprintf("%s-%s\n(risk allele)", al$snp[1], al$ea[1]))
HYP <- data.table(x = 3.3, y = -1.12, hw = .6, hh = .3,
                  lab = "Altered microglial\ninflammatory activity?")
BUS_Y <- .72
HEAD <- arrow(length = unit(2.5, "pt"), type = "closed")
dashed_arrow <- function(x, y, xend, yend) {   # dashed shaft, short solid end carrying the head
  f <- .9
  list(annotate("segment", x = x, y = y, xend = x + f * (xend - x), yend = y + f * (yend - y),
                linetype = "22", linewidth = .35, colour = "grey30"),
       annotate("segment", x = x + f * (xend - x), y = y + f * (yend - y), xend = xend, yend = yend,
                linewidth = .35, colour = "grey30", arrow = HEAD))
}
LEG_Y <- -1.72
LEG <- data.table(x = c(.7, 2.6), lty = c("solid", "22"), lab = c("Observed association", "Hypothesized mechanism"))
f3m <- ggplot() +
  # observed: source -> bus -> four boxes
  annotate("segment", x = SRC$x, xend = SRC$x, y = SRC$y - SRC$hh, yend = BUS_Y, linewidth = .35, colour = "grey30") +
  annotate("segment", x = 1, xend = 4, y = BUS_Y, yend = BUS_Y, linewidth = .35, colour = "grey30") +
  geom_segment(data = NODE, aes(x = x, xend = x, y = BUS_Y, yend = BH + GAP), linewidth = .35,
               colour = "grey30", arrow = HEAD) +
  geom_rect(data = SRC, aes(xmin = x - hw, xmax = x + hw, ymin = y - hh, ymax = y + hh),
            fill = "white", colour = LEAD_COL, linewidth = .35) +
  geom_text(data = SRC, aes(x, y, label = lab), size = pt_size(5.5), lineheight = .95, family = FONT) +
  geom_rect(data = NODE, aes(xmin = x - BW, xmax = x + BW, ymin = y - BH, ymax = y + BH, colour = edge),
            fill = "white", linewidth = .35) +
  geom_text(data = NODE, aes(x, y, label = lab), size = pt_size(5.5), lineheight = .95, family = FONT,
            colour = "grey10") +
  # hypothesized: microglia -> mechanism -> AD risk
  geom_rect(data = HYP, aes(xmin = x - hw, xmax = x + hw, ymin = y - hh, ymax = y + hh),
            fill = "white", colour = "grey55", linetype = "22", linewidth = .3) +
  geom_text(data = HYP, aes(x, y, label = lab), size = pt_size(5.5), lineheight = .95, family = FONT,
            colour = "grey35") +
  dashed_arrow(3, -BH - GAP, 3, HYP$y + HYP$hh + GAP) +
  annotate("segment", x = HYP$x + HYP$hw + GAP, xend = 4, y = HYP$y, yend = HYP$y,
           linetype = "22", linewidth = .35, colour = "grey30") +
  dashed_arrow(4, HYP$y, 4, -BH - GAP) +
  # line-type key
  geom_segment(data = LEG, aes(x = x, xend = x + .3, y = LEG_Y, yend = LEG_Y, linetype = lty),
               linewidth = .35, colour = "grey30") +
  geom_text(data = LEG, aes(x = x + .36, y = LEG_Y, label = lab), hjust = 0,
            size = pt_size(5.5), colour = "grey20", family = FONT) +
  scale_colour_identity() + scale_linetype_identity() +
  coord_cartesian(xlim = c(1 - BW - .02, 4 + BW + .02), ylim = c(-1.85, 1.55), expand = FALSE, clip = "off") +
  labs(tag = "c") +
  theme_void() + theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))

# a on the left spanning the full height; on the right b's tracks, its gene track and the
# working model, all one panel (b).
fig3 <- f3a + f3b + f3g + f3m +
  plot_layout(design = "AB\nAC\nAD", widths = c(45, 55), heights = c(1, 0.07, 0.42))
save_fig(fig3, file.path(out, "figures"), "09_novelty", 135, dpi = 350, raster_device = "ragg")

# ---- supplementary: replication and protein features -------------------------------
wn <- fread(file.path(input, "07c_western_replication.csv"))[cs_key %in% pri[grp == "Unmatched", cs_key]]
stopifnot(nrow(wn) == pri[grp == "Unmatched", .N])
rep_bf <- res[metric == "bf1_replicated"]
rd <- data.table(study = c("BioFINDER-1", "BioFINDER-1", "External Olink"),
                 group = c("Unmatched", "Matched", "Unmatched"),
                 k = c(rep_bf$novel_k, rep_bf$known_k, sum(wn$western_status == "replicated")),
                 n = c(rep_bf$novel_n, rep_bf$known_n,
                       sum(wn$western_status %in% c("replicated", "tested, not replicated"))),
                 x = c(.87, 1.21, 2.0))
rd[, `:=`(pct = 100*k/n, label = paste0(k, "/", n))]
stopifnot(all(rd$k <= rd$n), all(rd$n > 0))
fwrite(rd, file.path(out, "09h_replication.csv"))
# b: BF2 vs Olink CSF study (Western) effects of the CSF signals whose replication there the
# text reports, the unmatched primary cis associations and the other signals BioFINDER-1
# could not test. rd (above) keeps the counts the text checks; the BF1 rates are in the text.
# The study's effects are on its own scale, so there is no identity line.
wb <- fread(file.path(input, "07c_western_replication.csv"))
wb[, grp := fcase(cs_key %in% pri[grp == "Unmatched", cs_key], "Unmatched",
                  startsWith(bf1_status, "not testable"), "Other")]
wb <- wb[!is.na(grp) & western_status %in% c("replicated", "tested, not replicated")]
stopifnot(wb[grp == "Unmatched", .N] == rd[study == "External Olink", n],
          wb[grp == "Unmatched", sum(western_status == "replicated")] == rd[study == "External Olink", k],
          !anyNA(wb[, .(beta_bf2, beta_western)]))
ws <- wb[, .(r = cor(beta_bf2, beta_western), pct = 100 * mean(western_status == "replicated")),
         keyby = grp]
# Key below the panel, as in a: group, r and % replicated (the caption says what % is).
# Unmatched = 09a class A or B; some of them are not testable in BF1 either, so the grey
# group is the "other" signals not testable there.
W_COL <- c(Unmatched = WINE, Other = "grey60")
W_LAB <- c(Unmatched = '"Previously unreported"~italic(cis)*":"',
           Other = '"Other untestable in BioFINDER-1:"')
w_keys <- setNames(sprintf('%s~italic(r) == "%.2f"*","~"%.0f%%"', W_LAB[ws$grp], ws$r, ws$pct), ws$grp)
setorder(wb, -grp)   # unmatched drawn on top
s_a <- ggplot(wb, aes(beta_western, beta_bf2, colour = grp)) +
  geom_hline(yintercept = 0, linewidth = .2, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = .2, colour = "grey70") +
  geom_point(size = .9, alpha = .75, shape = 16) +
  scale_colour_manual(values = W_COL, breaks = c("Unmatched", "Other"),
                      labels = function(x) parse(text = w_keys[x]), name = NULL,
                      guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = "CSF", x = "Olink CSF study effect (replication)",
       y = "BioFINDER-2 effect (discovery)") +
  theme_bw(base_size = 7) +
  theme(panel.grid = element_blank(), axis.title = element_text(size = 7),
        axis.text = element_text(size = 6), plot.title = element_text(size = 7, hjust = .5),
        axis.title.x = element_text(margin = margin(t = 2)), aspect.ratio = 1) + KEY_BELOW +
  # aligned to the plot's left edge: the key is about as wide as the square
  theme(legend.location = "plot", legend.justification.bottom = "left")

# BioFINDER-1 replication (a, two squares) and the Olink CSF study (b) in the first row,
# amyloid-negative vs amyloid-positive (c, two squares) in the second: equal squares on a
# 3-column grid so that they align, the last cell left empty. Each panel has a heading row
# above it, which carries the panel letter; the fluid titles stay on the squares.
rp <- make_repl(read_repl(input))
am <- make_amyloid(input)
hdr <- function(txt, tag) wrap_elements(full = grid::textGrob(txt,
  gp = grid::gpar(fontsize = 7, fontfamily = FIG_FAMILY))) + labs(tag = tag)
s_fig <- wrap_plots(rp, s_a, am, plot_spacer(),
                    hdr("Replication in BioFINDER-1", "a"),
                    hdr("External replication in the Olink CSF study", "b"),
                    hdr("Genetic effects by amyloid status", "c"),
                    design = "EEF\nAAB\nGG#\nCCD", heights = c(0.06, 1, 0.06, 1)) &
  theme_pgd() & theme(plot.tag = element_text(size = 8, face = "bold"))
save_fig(s_fig, file.path(out, "figures"), "09_supp_replication", 140, dpi = 350, raster_device = "ragg",
         max_h_mm = FIG_H_MAX_SUPP_MM)

message("09h_plot_novelty.R done")
