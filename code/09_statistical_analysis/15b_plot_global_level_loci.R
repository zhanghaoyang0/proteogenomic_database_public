#!/usr/bin/env Rscript
# Effects of the global CSF protein level lead (GMNC-OSTN) and the albumin quotient lead (near
# ZIC1 and ZIC4) on the three global traits and the eight CSF sub-panel means (15). Supplementary
# Figure; beta +/- 95% CI per effect allele, in SD of the inverse-normal-transformed trait.
#
# Usage (repo root): Rscript code/09_statistical_analysis/15b_plot_global_level_loci.R
#   PGD_OUT_DIR=tmp/proteogenomic_database reads and writes there (test runs).

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("code/09_statistical_analysis/lib/fig_theme.R")

OUT_DIR <- Sys.getenv("PGD_OUT_DIR", "output")
IN <- file.path(OUT_DIR, "15_global_level_gwas_leads.csv")
if (!file.exists(IN)) stop("missing input: ", IN, " (run local/15_global_level_gwas.R first)")

LOCI <- data.table(ID = c("rs10937450", "rs113270900"),
                   lead_trait = c("csf_global", "qalb"),
                   lab = c('italic("GMNC")*"–"*italic("OSTN")', '"near"~italic("ZIC1")~"and"~italic("ZIC4")'))
GLOBAL <- c(csf_global = "Global CSF level", plasma_global = "Global plasma level", qalb = "Albumin quotient")

d <- fread(IN)[LOCI[, .(ID, lead_trait)], on = c("ID", "lead_trait"), nomatch = NULL]
if (uniqueN(d$ID) != 2) stop("expected both loci in ", IN)
if (d[, .N, by = ID][, any(N != 11)]) stop("expected 11 traits per locus (3 global + 8 CSF sub-panels)")
if (anyDuplicated(d[, .(ID, trait)])) stop("duplicate locus x trait rows")

d[, group := fifelse(trait %in% names(GLOBAL), "Global traits", "CSF sub-panel means")]
d[, label := fifelse(trait %in% names(GLOBAL), GLOBAL[trait],
                     gsub("_", " ", sub("_o2csf$", "", trait)))]
d[, fluid := fcase(trait == "plasma_global", "Plasma", trait == "qalb", "Albumin quotient",
                   default = "CSF")]
sub_lv <- sort(unique(d[group == "CSF sub-panel means", label]))
d[, label := factor(label, levels = rev(c(GLOBAL, sub_lv)))]
d[, group := factor(group, levels = c("Global traits", "CSF sub-panel means"))]
d <- merge(d, LOCI[, .(ID, lab)], by = "ID")
d[, locus := factor(sprintf('"%s (%s),"~%s', ID, A1, lab), levels = unique(sprintf('"%s (%s),"~%s',
                    LOCI$ID, d[match(LOCI$ID, ID), A1], LOCI$lab)))]
d[, `:=`(lo = beta - 1.96 * se, hi = beta + 1.96 * se)]

COL <- c(CSF = FLUID_COL[["CSF"]], Plasma = FLUID_COL[["Plasma"]], `Albumin quotient` = "grey25")
p <- ggplot(d, aes(beta, label, colour = fluid)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) +
  geom_point(size = 1.3) +
  facet_grid(group ~ locus, scales = "free_y", space = "free_y",
             labeller = labeller(locus = label_parsed)) +
  scale_colour_manual(values = COL, guide = "none") +
  labs(x = "β per effect allele (95% CI)", y = NULL) +
  theme_classic(base_size = 7, base_family = FIG_FAMILY) + theme_pgd() + axes_fig +
  theme(strip.background = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.x = unit(8, "pt"))

save_fig(p, file.path(OUT_DIR, "figures"), "15_supp_global_level_loci", height_mm = 68, width_mm = 150)
message("15b done")
