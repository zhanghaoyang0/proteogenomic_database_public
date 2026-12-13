# Shared helpers for matching BioFINDER sample ids and transforming values the way the
# GWAS did. One copy for every R script; do not redefine these locally.
# Source from the repo root:   source("code/lib/ids.R")
# Id shapes (sid, IID, WGS id): code/process_pheno/docs/ids.md.

norm_id <- function(x) sub("\\.0$", "", trimws(as.character(x)))

norm_iid <- function(x) {
  x <- sub("^0+", "", trimws(as.character(x)))
  ifelse(x == "", "0", x)
}

int <- function(x) {
  r <- rank(x, na.last = "keep", ties.method = "average")
  qnorm((r - 0.5) / sum(!is.na(x)))
}
