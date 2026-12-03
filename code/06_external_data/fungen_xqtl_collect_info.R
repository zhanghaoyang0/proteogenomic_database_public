#!/usr/bin/env Rscript
# Merge the per-tissue info tables fungen_xqtl_clean.R writes (array-safe) into the two
# files downstream reads, as singlebrain_collect_info.R does:
#   info/fungen_xqtl/trait_lowest_p.csv   (prep_eqtl_cis_loci.R bpq)
#   info/fungen_xqtl/egene_audit.csv.gz   (every tested gene x protein entry, kept or not)
# Run after all array tasks of fungen_xqtl_clean.sbatch have finished.
suppressPackageStartupMessages(library(data.table))
project_root <- "."
info <- file.path(project_root, "info/fungen_xqtl")
tis  <- fread(file.path(info, "datasets.csv"))$tissue

read_one <- function(sub, suffix) rbindlist(lapply(tis, function(t) {
  f <- file.path(info, sub, paste0(t, suffix))
  if (!file.exists(f)) stop("Missing ", f, " -- has every clean task finished?")
  fread(f)
}), use.names = TRUE)

tl <- read_one("trait_lowest_p", ".csv")
setorder(tl, REGION, GENE, CHR)
fwrite(tl, file.path(info, "trait_lowest_p.csv"))
au <- read_one("egene_audit", "_all_tested.csv")
setcolorder(au, c("REGION", "GENE", "target"))
fwrite(au, file.path(info, "egene_audit.csv.gz"))
message(sprintf("trait_lowest_p.csv: %d rows, %d tissues | egene_audit.csv.gz: %d rows, %d kept",
                nrow(tl), uniqueN(tl$REGION), nrow(au), au[kept == TRUE, .N]))
