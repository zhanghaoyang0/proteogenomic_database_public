#!/usr/bin/env Rscript
# Generate protein -> disease MR pairs.
# Exposure: bf2 proteins with >= 1 cis clump lead (instruments = clump cis-pQTL).
# Outcome:  FinnGen + Other (disease GWAS) with >= 1 clump lead.
# Trait sets: functions_pair.R. Output: mr_pair.csv.gz (full pair list) and
# mr_pair_todo.csv.gz (pairs not yet in the ledger).

library(data.table)

SCRIPT_DIR <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)[1L]
  if (is.na(fa)) getwd() else dirname(normalizePath(sub("^--file=", "", fa)))
})()
source(file.path(SCRIPT_DIR, "functions_db.R"))
source(file.path(SCRIPT_DIR, "functions_pair.R"))
source(file.path(SCRIPT_DIR, "..", "lib", "mhc.R"))

INFO_DIR    <- path.expand("./info")
MR_DIR      <- file.path(MR_ROOT, "protein2disease")
MR_INFO_DIR <- file.path(MR_DIR, "info")
TMP_DIR     <- file.path(MR_DIR, "tmp_chunks")
DB_FILE     <- file.path(MR_DIR, "mr.db")
dir.create(MR_INFO_DIR, showWarnings = FALSE, recursive = TRUE)
t0 <- proc.time()[[3L]]

ti <- fread(file.path(INFO_DIR, "trait_info.csv"))
expo <- bf2_protein_traits(ti)
outc <- disease_traits(ti)
msg("exposures: ", nrow(expo), " | outcomes: ", nrow(outc))
pair <- cross_pairs(expo, outc, "protein2disease")

out_pair <- file.path(MR_INFO_DIR, "mr_pair.csv.gz")
fwrite_gz(pair, out_pair)
msg("wrote ", nrow(pair), " rows -> ", out_pair)
write_pair_todo(pair, DB_FILE, TMP_DIR, MR_INFO_DIR)
msg("done in ", round(proc.time()[[3L]] - t0, 1), "s")
