#!/usr/bin/env Rscript
# Generate the MR pairs of one arm: every exposure x every outcome of its trait sets.
#   protein2disease     bf2 proteins with >= 1 cis clump lead (instruments = clump cis-pQTL)
#                       x FinnGen + Other disease GWAS with >= 1 clump lead
#   metabolite2disease  bf2 CSF metabolites with >= 1 clump lead outside the MHC (a metabolite
#                       has no cis gene, so every such lead is an instrument; 02_extract_iv.R)
#                       x the same disease outcomes
#   protein2metabolite  the protein exposures x the metabolites above as outcomes (both BF2,
#                       same participants: one-sample MR, so read the estimates with the
#                       instruments' F; cis-pQTLs are strong)
# Trait sets: functions_pair.R. Output: mr_pair.csv.gz (full pair list) and
# mr_pair_todo.csv.gz (pairs not yet in the ledger), in <MR_ROOT>/<arm>/info/.
# Usage: MR_ARM=<arm> Rscript 01_pair.R   (as 02b, 03 and 04; submit_mr_chunks.sh sets it)

library(data.table)

SCRIPT_DIR <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)[1L]
  if (is.na(fa)) getwd() else dirname(normalizePath(sub("^--file=", "", fa)))
})()
source(file.path(SCRIPT_DIR, "functions_db.R"))
source(file.path(SCRIPT_DIR, "functions_pair.R"))
source(file.path(SCRIPT_DIR, "..", "lib", "mhc.R"))

ARM <- Sys.getenv("MR_ARM", "")
if (!ARM %in% MR_ARMS)
  stop("set MR_ARM to one of ", paste(MR_ARMS, collapse = ", "), ", not '", ARM, "'", call. = FALSE)

INFO_DIR    <- path.expand("./info")
MR_DIR      <- file.path(MR_ROOT, ARM)
MR_INFO_DIR <- file.path(MR_DIR, "info")
TMP_DIR     <- file.path(MR_DIR, "tmp_chunks")
DB_FILE     <- file.path(MR_DIR, "mr.db")
dir.create(MR_INFO_DIR, showWarnings = FALSE, recursive = TRUE)
t0 <- proc.time()[[3L]]

ti <- fread(file.path(INFO_DIR, "trait_info.csv"))
proteins    <- function() bf2_protein_traits(ti)
metabolites <- function() bf2_metabolite_traits(INFO_DIR)
expo <- switch(ARM, protein2disease = , protein2metabolite = proteins(), metabolite2disease = metabolites())
outc <- switch(ARM, protein2disease = , metabolite2disease = disease_traits(ti), protein2metabolite = metabolites())
msg(ARM, ": exposures: ", nrow(expo), " | outcomes: ", nrow(outc))
pair <- cross_pairs(expo, outc, ARM)

out_pair <- file.path(MR_INFO_DIR, "mr_pair.csv.gz")
fwrite_gz(pair, out_pair)
msg("wrote ", nrow(pair), " rows -> ", out_pair)
write_pair_todo(pair, DB_FILE, TMP_DIR, MR_INFO_DIR)
msg("done in ", round(proc.time()[[3L]] - t0, 1), "s")
