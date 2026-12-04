#!/usr/bin/env Rscript
# Collect the coloc chunks of one "x disease"-body chain into its SQLite ledger and export the
# flat result tsv downstream reads, with the component flags (primary) and any extra
# columns of the chain (X_CHAINS in functions_coloc.R; the work is in collect_chunked.R).
# (One collector per chain until 2026-12-04.)
#
# Usage: Rscript x_disease_03_collect.R <chain>   (submit_coloc_chain.sh)
# Env:   COLOC_DIR overrides <COLOC_ROOT>/<chain> (tests); KEEP_CHUNKS, ALLOW_PARTIAL
#        (collect_chunked.R)
SCRIPT_DIR <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)[1L]
  if (is.na(fa)) getwd() else dirname(normalizePath(sub("^--file=", "", fa)))
})()
source(file.path(SCRIPT_DIR, "functions_db.R"))
source(file.path(SCRIPT_DIR, "collect_chunked.R"))
source(file.path(SCRIPT_DIR, "functions_coloc.R"))   # X_CHAINS, add_component_flags

CHAIN <- commandArgs(trailingOnly = TRUE)[1L]
spec  <- x_chain(CHAIN)
t0 <- proc.time()[[3L]]
collect_chunked(
  coloc_dir = Sys.getenv("COLOC_DIR", file.path(COLOC_ROOT, CHAIN)),
  db_table  = paste0("coloc_", CHAIN),
  key_cols  = spec$keys,
  annotate  = function(all, pair) {
    osrc <- unique(pair[, .(outcome_id, outcome_source)])
    if (anyDuplicated(osrc$outcome_id)) stop("an outcome_id with two outcome_source values")
    o_src <- osrc$outcome_source[match(all$outcome_id, osrc$outcome_id)]
    if (anyNA(o_src)) stop(sum(is.na(o_src)), " result rows with an outcome missing from the pair list")
    e_rds <- spec$e_rds(all, lead_or_na(all$lead_snp))
    e_fm  <- spec$e_fm(all)
    add_component_flags(all, e_rds = e_rds, e_fm = e_fm,
      o_rds = disease_susie_path(o_src, all$outcome_id, lead_or_na(all$o_lead)),
      o_fm  = disease_finemap_path(o_src, all$outcome_id),
      e_cis_only = spec$e_cis_only)
    if (!is.null(spec$annotate)) spec$annotate(all, e_rds, e_fm)
  }
)
