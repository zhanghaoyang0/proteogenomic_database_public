#!/usr/bin/env Rscript
# Summarize BF2 cis-pQTL x tissue eQTL colocalization across three resources:
#   MetaBrain (5 brain regions), GTEx (49 tissues; 13 brain + 36 peripheral) and
#   SingleBrain (7 single-nucleus brain cell types).
# Reframed as "tissue-of-origin": do CSF cis-pQTLs colocalize preferentially with
# brain eQTLs while plasma maps to peripheral tissues? GTEx (whole-body) carries the
# brain-vs-peripheral contrast; MetaBrain is the brain-specific deep resource.
# GTEx-brain and MetaBrain-brain OVERLAP (same regions) so they are kept as separate
# resource rows and never pooled. The intersection with the protein-disease evidence
# (the triangulation) needs 05a and therefore lives in 06_supplementary_tables.R.
# These coloc tests run on cis windows (gene +/-500kb), so they are cis-pQTL x eQTL
# events. SomaLogic is excluded (plasma-only, trans-inflated; 00_dedup_assays.R drops it too) so the
# CSF-vs-plasma comparison rests on a fair Olink (and CSF NuLISA) basis.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

source("code/09_statistical_analysis/lib/common.R")
source("code/09_statistical_analysis/lib/eqtl_coloc_scope.R")

args <- commandArgs(trailingOnly = TRUE)
out_class <- if (length(args) >= 1) args[1] else
  "output/04_protein_eqtl_tissue_class.csv"
out_spec <- if (length(args) >= 2) args[2] else
  "output/04_protein_eqtl_specificity.csv"
out_tissue_evidence <-
  "output/04_protein_tissue_pair_evidence.csv.gz"
out_xtab <-
  "output/04_eqtl_support_by_specificity.csv"
out_dumbbell <-
  "output/04_tissue_dumbbell.csv"

mb_file   <- COLOC_RESULT("mb")
gtex_file <- COLOC_RESULT("gtex")
sb_file   <- COLOC_RESULT("sb")

annot <- load_assay_annot()

cb <- rbindlist(list(
  read_coloc(mb_file, "MetaBrain"),
  read_coloc(gtex_file, "GTEx"),
  read_coloc(sb_file, "SingleBrain")
), use.names = TRUE)
cb[, tissue_class := fifelse(
  resource == "GTEx" & !grepl("^brain_", tissue), "Peripheral", "Brain"
)]

cb <- merge(cb, annot, by = "exposure_id", all = FALSE)
gx_attempted_all <- cb[resource == "GTEx" & status %chin% c("ok", "no_sig_coloc"),
                       unique(gene)]

cb <- apply_cis_cognate_scope(cb[, setdiff(names(cb), names(annot)[names(annot) != "exposure_id"]), with = FALSE], annot)

fwrite(cb, out_tissue_evidence)
message("Saved: ", out_tissue_evidence, " (", nrow(cb), " in-scope coloc rows)")
cb_retained <- cb[coloc_retained == TRUE]
cb_sig <- cb_retained[PP4 > COLOC_PP4]
cb_attempted <- cb[
  status %chin% c("ok", "no_sig_coloc") & is_cis == TRUE & cognate == TRUE
]

summary_dt <- merge(
  cb_retained[, .(n_retained_pairs = .N, n_retained_genes = uniqueN(gene)),
        by = .(fluid, resource, tissue_class, tissue)],
  cb_sig[, .(n_strong_pairs = .N, n_proteins = uniqueN(gene)),
         by = .(fluid, resource, tissue_class, tissue)],
  by = c("fluid", "resource", "tissue_class", "tissue"), all = TRUE
)
summary_dt <- merge(
  cb_attempted[, .(
    n_attempted_pairs = .N, n_attempted_genes = uniqueN(gene)
  ), by = .(fluid, resource, tissue_class, tissue)],
  summary_dt,
  by = c("fluid", "resource", "tissue_class", "tissue"), all = TRUE
)
res_tot <- merge(
  cb_retained[, .(tissue_class = "All", tissue = "All",
            n_retained_pairs = .N, n_retained_genes = uniqueN(gene)),
        by = .(fluid, resource)],
  cb_sig[, .(tissue_class = "All", tissue = "All",
             n_strong_pairs = .N, n_proteins = uniqueN(gene)),
         by = .(fluid, resource)],
  by = c("fluid", "resource", "tissue_class", "tissue"), all = TRUE
)
res_tot <- merge(
  cb_attempted[, .(
    tissue_class = "All", tissue = "All",
    n_attempted_pairs = .N, n_attempted_genes = uniqueN(gene)
  ), by = .(fluid, resource)],
  res_tot,
  by = c("fluid", "resource", "tissue_class", "tissue"), all = TRUE
)
summary_dt <- rbindlist(list(summary_dt, res_tot), use.names = TRUE)
for (col in c(
  "n_attempted_pairs", "n_attempted_genes", "n_retained_pairs",
  "n_retained_genes", "n_strong_pairs", "n_proteins"
)) {
  set(summary_dt, which(is.na(summary_dt[[col]])), col, 0L)
}
setorder(summary_dt, fluid, resource, tissue_class, tissue)
dir.create(dirname(out_class), recursive = TRUE, showWarnings = FALSE)
print(summary_dt)

class_dt <- cb_sig[, .(n_proteins = uniqueN(gene)),
                   by = .(fluid, resource, tissue_class)]
class_retained <- cb_retained[, .(n_retained_genes = uniqueN(gene)),
                      by = .(fluid, resource, tissue_class)]
class_dt <- merge(class_dt, class_retained,
                  by = c("fluid", "resource", "tissue_class"), all = TRUE)
class_attempted <- cb_attempted[, .(n_attempted_genes = uniqueN(gene)),
                                by = .(fluid, resource, tissue_class)]
class_dt <- merge(class_dt, class_attempted,
                  by = c("fluid", "resource", "tissue_class"), all = TRUE)
for (col in c("n_proteins", "n_retained_genes", "n_attempted_genes")) {
  set(class_dt, which(is.na(class_dt[[col]])), col, 0L)
}
setorder(class_dt, fluid, resource, tissue_class)
fwrite(class_dt, out_class)

spec_file <- "output/03_fluid_specificity_protein.csv"
if (!file.exists(spec_file)) {
  stop("Missing ", spec_file, " -- run 03_fluid_specificity.R first.")
}
spec_cls <- fread(spec_file)[class != "neither", .(gene, class)]
gx_sup <- cb_sig[resource == "GTEx", .(
  brain = any(tissue_class == "Brain"),
  peripheral = any(tissue_class == "Peripheral")
), by = gene]
xt <- merge(spec_cls, gx_sup, by = "gene", all.x = TRUE)
xt[is.na(brain), brain := FALSE][is.na(peripheral), peripheral := FALSE]
xt[, tested := gene %chin% gx_attempted_all]

xtab <- function(d, label) {
  out <- d[, .(
    n_proteins = .N,
    n_brain = sum(brain), pct_brain = round(100 * mean(brain), 1),
    n_peripheral = sum(peripheral), pct_peripheral = round(100 * mean(peripheral), 1)
  ), by = class][order(class)]
  out[, denominator := label]
  if (nrow(out) > 1) {
    out[, fisher_p := signif(fisher.test(as.matrix(d[, table(class, brain)]))$p.value, 3)]
  }
  out[]
}
xtab_dt <- rbindlist(list(
  xtab(xt[tested == TRUE], "attempted in GTEx"),
  xtab(xt[tested == TRUE & (brain | peripheral)], "colocalizing anywhere in GTEx")
), use.names = TRUE, fill = TRUE)
fwrite(xtab_dt, out_xtab)
message("eQTL support by fluid-specificity class:")
print(xtab_dt)

gx <- cb_sig[resource == "GTEx",
             .(classes = paste(sort(unique(tissue_class)), collapse = "+")),
             by = .(fluid, gene)]
gx[, spec := fcase(
  classes == "Brain", "Brain-only",
  classes == "Peripheral", "Peripheral-only",
  default = "Shared"
)]
spec_dt <- gx[, .(n_proteins = uniqueN(gene)), by = .(fluid, spec)]
setorder(spec_dt, fluid, spec)
fwrite(spec_dt, out_spec)


fluid_levels <- c("CSF", "Plasma")

inclusive <- summary_dt[tissue != "All" & n_attempted_genes > 0,
                        .(fluid, resource, tissue_class, tissue, n = n_proteins)]

if (!file.exists(spec_file)) {
  stop("Missing ", spec_file, " -- run 03_fluid_specificity.R first.")
}
shared_genes <- fread(spec_file)[cis_both == TRUE, unique(gene)]
n_shared <- length(shared_genes)
message("Paired denominator: ", n_shared,
        " proteins with a cis-pQTL in both fluids")

shared <- cb_sig[gene %in% shared_genes,
                 .(n = uniqueN(gene)),
                 by = .(fluid, resource, tissue_class, tissue)]
shared <- merge(
  unique(inclusive[, .(resource, tissue_class, tissue)])[
    , .(fluid = fluid_levels), by = .(resource, tissue_class, tissue)],
  shared, by = c("fluid", "resource", "tissue_class", "tissue"), all.x = TRUE)
shared[is.na(n), n := 0L]
shared[, rate := 100 * n / n_shared]
fwrite(rbind(inclusive[, .(analysis = "inclusive", fluid, resource, tissue_class, tissue, n)],
             shared[, .(analysis = "head_to_head", fluid, resource, tissue_class, tissue, n)]),
       out_dumbbell)

source("code/09_statistical_analysis/04c_plot_tissue_context.R")
plot_tissue_context(dirname(out_dumbbell))

message(sprintf("GTEx tissue-of-origin (PP4 > %g) unique proteins:", COLOC_PP4))
print(dcast(spec_dt, fluid ~ spec, value.var = "n_proteins", fill = 0L))
message("Brain eQTL unique proteins by resource:")
print(dcast(cb_sig[tissue_class == "Brain",
                   .(n = uniqueN(gene)), by = .(fluid, resource)],
            fluid ~ resource, value.var = "n"))
message("Coloc-tested proteins per fluid x resource, and the shared (both-fluids) set:")
print(merge(dcast(cb_attempted[, .(n = uniqueN(gene)), by = .(resource, fluid)],
                  resource ~ fluid, value.var = "n"),
            cb_sig[gene %in% shared_genes, .(shared_pqtl_hits = uniqueN(gene)),
                   by = resource], by = "resource"))
message("Paired denominator (proteins with a cis-pQTL in both fluids): ", n_shared)
message("Saved: ", out_class)
message("Saved: ", out_spec)
message("Saved: ", out_xtab)
