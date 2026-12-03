# Shared helpers for matching BioFINDER sample ids and transforming values the way the
# GWAS did. One copy for every R script; do not redefine these locally.
# Source from the repo root:   source("code/lib/ids.R")
# Id shapes (sid, IID, WGS id): code/process_pheno/docs/ids.md.

# sid and other ids: character, whitespace trimmed, then a trailing ".0" left by a
# numeric export removed. NA stays NA.
norm_id <- function(x) sub("\\.0$", "", trimws(as.character(x)))

# IID: some files write 0NNNNNNN, others NNNNNNN, so leading zeros are dropped
# (an all-zero id becomes "0"). NA stays NA.
norm_iid <- function(x) {
  x <- sub("^0+", "", trimws(as.character(x)))
  ifelse(x == "", "0", x)
}

# Rank-based inverse normal transform, as plink2 --pheno-quantile-normalize applied it
# to every protein and phenotype: ties averaged, NA kept and left out of n.
int <- function(x) {
  r <- rank(x, na.last = "keep", ties.method = "average")
  qnorm((r - 0.5) / sum(!is.na(x)))
}
