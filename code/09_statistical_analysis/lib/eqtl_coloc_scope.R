# Shared loading + scoping for the protein x eQTL coloc analyses.
#
# 04_protein_tissue.R (tissue-of-origin) and 04b_protein_celltype.R
# (cell-type-of-origin) must apply exactly the same assay set and the same
# cis+cognate filter, or their counts are not comparable and any sentence that puts
# them side by side is wrong. That is the reason this is shared code rather than
# copied: it is a correctness constraint, not tidiness.
#
# Paths are relative to the repo root, so callers must run from there.
suppressPackageStartupMessages(library(data.table))

SIGNAL_FILE  <- "info/bf_protein/signals.tsv.gz"
COGNATE_FILE <- "info/bf_protein/ensg/assay_ensg.csv"
ANNOT_FILE   <- "info/bf_protein/assay_annot.csv"
KEPT_ASSAYS  <- "output/00_kept_assays.csv"

CELLTYPE_LAB <- c(
  Ast = "Astrocyte", End = "Endothelial", Ext = "Excitatory neuron",
  IN = "Inhibitory neuron", MG = "Microglia", OD = "Oligodendrocyte",
  OPC = "OPC"
)

COLOC_RESULT <- function(chain)
  file.path(COLOC_ROOT, sprintf("protein_x_%s/result/coloc_protein_x_%s.tsv", chain, chain))

load_assay_annot <- function() {
  annot <- fread(ANNOT_FILE,
                 select = c("cohort", "protein_assay", "gene", "tag"))[cohort == "bf2"]
  annot <- unique(annot, by = "protein_assay")
  annot[, exposure_id := paste0("bf2__", protein_assay)]
  annot[, fluid := assay_fluid(tag)]
  annot[, platform := assay_platform(tag)]
  annot <- annot[platform != "SomaLogic"]
  annot <- annot[!is.na(fluid)]
  if (!file.exists(KEPT_ASSAYS))
    stop("Missing ", KEPT_ASSAYS, " -- run the upstream report scripts first.")
  annot[protein_assay %in% fread(KEPT_ASSAYS)$protein_assay]
}

read_coloc <- function(f, res) {
  if (!file.exists(f)) stop("Missing coloc result: ", f)
  d <- fread(f, select = c(
    "exposure_id", "status", "PP4", "tissue", "ENSG", "GENE",
    "cs_id", "lead_snp", "o_lead", "chr", "pos", "coloc_method", "primary"
  ))
  d[, resource := res]
  d
}

apply_cis_cognate_scope <- function(cb, annot, verbose = TRUE) {
  cb <- merge(cb, annot, by = "exposure_id", all = FALSE)

  lead_scope <- fread(SIGNAL_FILE,
    select = c("trait", "cohort", "signal_id", "is_cis"))[cohort == "bf2"]
  lead_scope <- lead_scope[, .(exposure_id = trait, lead_snp = signal_id, is_cis)]

  cognate <- fread(COGNATE_FILE,
    select = c("cohort", "protein_assay", "ensembl_gene_id"))[cohort == "bf2"]
  cognate[, `:=`(exposure_id = paste0(cohort, "__", protein_assay),
                 ensg_key = sub("\\..*$", "", ensembl_gene_id))]
  cognate <- unique(cognate[, .(exposure_id, ensg_key)])

  cb[, ensg_key := sub("\\..*$", "", ENSG)]
  cb <- merge(cb, lead_scope, by = c("exposure_id", "lead_snp"), all.x = TRUE)
  cb <- merge(cb, cognate[, .(exposure_id, ensg_key, cognate = TRUE)],
              by = c("exposure_id", "ensg_key"), all.x = TRUE)
  cb[is.na(cognate), cognate := FALSE]

  if (verbose) {
    n_out <- cb[status == "ok" & (is.na(is_cis) | is_cis != TRUE | cognate != TRUE), .N]
    if (n_out > 0L)
      message("Dropping retained eQTL coloc rows outside cis+cognate scope: ", n_out)
  }
  cb <- cb[status != "ok" | (is_cis == TRUE & cognate == TRUE)]
  cb[, coloc_retained := coloc_reported(status, primary, PP4)]
  cb[]
}
