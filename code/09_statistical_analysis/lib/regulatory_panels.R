#!/usr/bin/env Rscript
# Regulatory-context panel definitions for Fig. 4 (03c_plot_annotation.R), from exported summaries.
#   heat    brain context of colocalization for the head-to-head proteins (Fig. 4e): one
#           column per protein, one row per MetaBrain region / SingleBrain cell type (plus
#           GTEx peripheral as reference), tile = colocalizes in both fluids / CSF only /
#           plasma only / not at all (pale, keyed as "No colocalization")
#   bridge  where GTEx support lies by protein-level pQTL detection class (Fig. 4d, 04)
# Sourced by 03c_plot_annotation.R, which draws the figure; this file writes nothing.
# The GTEx panel is deliberately protein-level: current coloc exports cannot identify
# tested negatives per SuSiE signal (see docs/issues.md). Never join coloc cs_id
# to S1 cs_id: the former is a window index, the latter a credible-set identifier.
# For the same reason a blank tile in a means no retained colocalization, not a
# tested negative.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
IN_DIR <- OUT_DIR <- "output"
source("code/09_statistical_analysis/lib/fig_theme.R")
source("code/09_statistical_analysis/lib/common.R")
source("code/09_statistical_analysis/lib/eqtl_coloc_scope.R")


gradient <- fread(file.path(IN_DIR, "04_eqtl_support_by_specificity.csv"))[
  denominator == "colocalizing anywhere in GTEx"]
stopifnot(nrow(gradient) == 3L, all(gradient$n_proteins > 0))
gb <- gradient[, .(`Brain only` = n_proteins - n_peripheral,
                   `Brain + peripheral` = n_brain + n_peripheral - n_proteins,
                   `Peripheral only` = n_proteins - n_brain), by = .(class, n_proteins, fisher_p)]
gb <- melt(gb, id.vars = c("class", "n_proteins", "fisher_p"), variable.name = "where", value.name = "n")
stopifnot(all(gb$n >= 0))
gb[, `:=`(class = factor(class, levels = c("plasma-only", "shared", "CSF-only"),
                         labels = c("Plasma only", "Both fluids", "CSF only")),
          where = factor(where, levels = rev(c("Brain only", "Brain + peripheral", "Peripheral only"))))]
WHERE_COL <- c(`Brain only` = BRAIN_COL[["specific"]], `Brain + peripheral` = BRAIN_COL[["any"]],
               `Peripheral only` = "grey80")
n_by_class <- unique(gb[, .(class, n_proteins)])
x_labs <- setNames(paste0(sub(" .*", "", as.character(n_by_class$class)), "\n(", n_by_class$n_proteins, ")"),
                   as.character(n_by_class$class))
bridge <- ggplot(gb, aes(class, n / n_proteins, fill = where)) +
  geom_col(width = 0.62) +
  scale_fill_manual(values = WHERE_COL, name = NULL,
                    breaks = c("Brain only", "Peripheral only", "Brain + peripheral")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_discrete(labels = x_labs) +
  scale_y_continuous(labels = scales::percent, breaks = c(0, .5, 1), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.02), clip = "off") +
  labs(x = NULL, y = "Proteins with GTEx support") +
  theme_bw(base_size = 7) + theme(panel.grid = element_blank(), panel.border = element_blank(),
    axis.line.y = element_line(linewidth = .3)) + axes_fig +
  theme(axis.text.x = element_text(size = 6.5, lineheight = .9))

h2h <- fread(file.path(IN_DIR, "03_fluid_specificity_protein.csv"))[cis_both == TRUE, unique(gene)]
ev <- fread(file.path(IN_DIR, "04_protein_tissue_pair_evidence.csv.gz"))
sig <- unique(ev[is_cis == TRUE & cognate == TRUE & coloc_retained == TRUE & PP4 > COLOC_PP4 &
                 gene %in% h2h, .(gene, fluid, resource, tissue_class, tissue)])
db <- fread(file.path(IN_DIR, "04_tissue_dumbbell.csv"))[analysis == "head_to_head"]
chk <- merge(db, sig[, .(n2 = uniqueN(gene)), by = .(fluid, resource, tissue_class, tissue)],
             by = c("fluid", "resource", "tissue_class", "tissue"), all.x = TRUE)
chk[is.na(n2), n2 := 0L]
stopifnot(nrow(chk) == nrow(db), all(chk$n == chk$n2))

STATES <- c(`Both fluids` = "grey35", `CSF only` = FLUID_COL[["CSF"]], `Plasma only` = FLUID_COL[["Plasma"]])
NO_COLOC <- "No colocalization or not tested"
HEAT_FILL <- c(STATES, setNames("grey95", NO_COLOC))
MB <- c(cortex = "Cortex", cerebellum = "Cerebellum", hippocampus = "Hippocampus",
        basalganglia = "Basal ganglia", spinalcord = "Spinal cord")
SB <- CELLTYPE_LAB[c("Ext", "IN", "Ast", "OD", "OPC", "MG", "End")]
ROWS <- c("GTEx peripheral", MB, SB)
GROUP <- setNames(c("Reference", rep("MetaBrain", length(MB)), rep("SingleBrain", length(SB))), ROWS)
GRP_LV <- c("Reference", "MetaBrain", "SingleBrain")
brain <- sig[resource %in% c("MetaBrain", "SingleBrain")]
brain[, ctx := fifelse(resource == "MetaBrain", MB[tissue], SB[tissue])]
stopifnot(!anyNA(brain$ctx))
periph <- sig[resource == "GTEx" & tissue_class == "Peripheral"][, ctx := "GTEx peripheral"]
st <- rbind(brain, periph)[, .(state = fifelse(uniqueN(fluid) == 2L, "Both fluids",
                                fifelse(fluid[1] == "CSF", "CSF only", "Plasma only"))), by = .(gene, ctx)]

genes <- unique(brain$gene)
gs <- st[ctx != "GTEx peripheral", .(nb = sum(state == "Both fluids"), nc = sum(state == "CSF only"),
                                     np = sum(state == "Plasma only")), by = gene]
gs[, grp := fifelse(nb >= pmax(nc, np), "Mostly shared", fifelse(nc > np, "Mostly CSF",
             fifelse(np > nc, "Mostly plasma", "Mostly shared")))]
code <- merge(gs, dcast(st[gene %in% genes], gene ~ factor(ctx, levels = ROWS),
                        value.var = "state", drop = FALSE), by = "gene")
rank_cols <- intersect(c(MB, SB), names(code))
for (r in rank_cols) set(code, j = r, value = match(code[[r]], names(STATES), nomatch = 9L))
code[, grp := factor(grp, levels = c("Mostly shared", "Mostly CSF", "Mostly plasma"))]
setorderv(code, c("grp", rank_cols))
gene_lv <- code$gene
stopifnot(length(gene_lv) == length(genes))

tiles <- st[gene %in% genes]
tiles[, `:=`(gene = factor(gene, levels = gene_lv), ctx = factor(ctx, levels = rev(ROWS)),
             grp = factor(GROUP[as.character(ctx)], levels = GRP_LV))]
grid <- CJ(gene = factor(gene_lv, levels = gene_lv), ctx = factor(ROWS, levels = rev(ROWS)))
grid[, `:=`(grp = factor(GROUP[as.character(ctx)], levels = GRP_LV), state = NO_COLOC)]

heat <- ggplot() +
  geom_tile(data = grid, aes(gene, ctx, fill = state), colour = NA, height = 0.78) +
  geom_tile(data = tiles, aes(gene, ctx, fill = state), colour = NA, height = 0.78, width = 0.75) +
  scale_fill_manual(values = HEAT_FILL, breaks = names(HEAT_FILL), name = NULL) +
  scale_x_discrete(breaks = NULL, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(grp = c(Reference = "", MetaBrain = "MetaBrain", SingleBrain = "SingleBrain"))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 7) +
  theme(axis.text.y = element_text(size = 6),
        panel.grid = element_blank(), panel.spacing.y = unit(2, "pt"),
        strip.text.y.left = element_text(size = 6, angle = 90), strip.background = element_blank(),
        strip.placement = "outside")
