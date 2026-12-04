#!/usr/bin/env Rscript
# Per-chunk coloc runner of the chains with a fine-mapped GWAS as outcome (protein, MetaBrain
# eQTL and metabolite x disease; protein x metabolite), coloc.susie only. The chain's
# exposure side comes from X_CHAINS (functions_coloc.R); the body is coloc_x_disease.R.
# (One runner per chain until 2026-12-04.)
#
# Usage: Rscript x_disease_02_coloc.R <chain>   (submit_coloc_chain.sh)
# Env:   COLOC_PAIR_ROW_START / _END, COLOC_TODO, COLOC_TMP_DIR (coloc_x_disease.R);
#        COLOC_DIR overrides <COLOC_ROOT>/<chain> (tests)

SCRIPT_DIR <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)[1L]
  if (is.na(fa)) getwd() else dirname(normalizePath(sub("^--file=", "", fa)))
})()
source(file.path(SCRIPT_DIR, "functions_coloc.R"))
source(file.path(SCRIPT_DIR, "coloc_x_disease.R"))

CHAIN <- commandArgs(trailingOnly = TRUE)[1L]
spec  <- x_chain(CHAIN)
ereg_cache <- list()   # exposure loci (clump_lead_snp, chr, pos), per exposure_id
run_coloc_x_disease(list(
  coloc_dir = Sys.getenv("COLOC_DIR", file.path(COLOC_ROOT, CHAIN)),
  pair_ok   = if (is.null(spec$pair_ok)) function(pair) pair[!is.na(exposure_id) & !is.na(outcome_id)]
              else spec$pair_ok,
  exposure_loci = function(p) {
    id <- p$exposure_id
    if (is.null(ereg_cache[[id]]))
      ereg_cache[[id]] <<- finemap_loci(spec$e_fm(p), cis_only = spec$e_cis_only)
    ereg_cache[[id]]
  },
  exposure_rds   = function(p, lead) spec$e_rds(p, lead),
  id_cols        = if (is.null(spec$id_cols)) function(p) list(exposure_id = p$exposure_id) else spec$id_cols,
  progress_every = spec$progress_every
))
