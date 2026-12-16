# Read BioFINDER phenotype columns from the domain exports, merged into one table.
# R copy of code/02_protein_qc/utils/bf_pheno.py: same exports, same order, same join; change both
# together. Reads individual-level data. Needs the data.table package (not attached).
#
#   source("code/lib/bf_pheno.R")   # from the repo root
#   d <- bf_read_pheno(c("age", "gender_baseline_variable"), as_str = TRUE)
#   ct <- grep("^aparc_ct_avg_[a-z]+_(L|R)$", bf_pheno_columns(), value = TRUE)
#
# Each column is read from the export that holds it (column indexes in info/bf_pheno/),
# the first in BF_PHENO_EXPORTS when several do; the exports are outer-joined on
# Study x sid x Visit (Visit as a number), never on uid, which the exports write
# differently. Rows without Study, sid or Visit, and one of each pair of exact copies,
# are left out; any other repeated key stops.

BF_PHENO_RAW <- file.path(path.expand(Sys.getenv("SECURE_DATA", "~/db/secure_data")), "bf/pheno/raw")
BF_PHENO_INDEX <- Sys.getenv("BF_PHENO_INDEX", "")
.bf_pheno_index_dir <- function() {
  if (nzchar(BF_PHENO_INDEX)) return(BF_PHENO_INDEX)
  d <- normalizePath(getwd())
  repeat {
    if (dir.exists(file.path(d, "info/bf_pheno"))) return(file.path(d, "info/bf_pheno"))
    up <- dirname(d)
    if (up == d) stop("no info/bf_pheno in ", getwd(), " or its parents; set BF_PHENO_INDEX")
    d <- up
  }
}

BF_PHENO_EXPORTS <- c(
  clinical        = "haoyang__20261123_235629_clinical",
  CSF             = "haoyang__20261123_142606_CSF",
  blood           = "haoyang__20261124_141655_blood",
  imaging_ratings = "haoyang__20261207_102938_imaging_ratings",
  amyloidPET      = "haoyang__20261209_173511_amyloidPET",
  tauPET          = "haoyang__20261214_145504_tauPET",
  MRI             = "haoyang__20261028_143851_MRI"
)
BF_PHENO_KEY <- c("Study", "sid", "Visit")

bf_pheno_export_dir <- function(domain) file.path(BF_PHENO_RAW, BF_PHENO_EXPORTS[[domain]])

.bf_pheno_data_file <- function(d) {
  hits <- Sys.glob(file.path(d, "*_x.csv"))
  if (!length(hits)) hits <- grep("variable_descriptions", Sys.glob(file.path(d, "*.csv")), value = TRUE, invert = TRUE)
  if (length(hits) != 1) stop("expected one data csv in ", d, ", got ", length(hits))
  hits
}

.bf_pheno_owners <- function() {
  own <- character()
  for (dm in names(BF_PHENO_EXPORTS)) {
    tsv <- file.path(.bf_pheno_index_dir(), paste0(BF_PHENO_EXPORTS[[dm]], "_columns.tsv"))
    if (!file.exists(tsv)) stop("no column index ", tsv, " (run from the repo root; code/process_pheno/00_index_export.py)")
    cols <- data.table::fread(tsv, sep = "\t", select = "column", colClasses = "character")$column
    new <- setdiff(cols, names(own))
    own[new] <- dm
  }
  own
}

bf_pheno_columns <- function() names(.bf_pheno_owners())

bf_read_pheno <- function(columns, as_str = FALSE) {
  key <- BF_PHENO_KEY
  columns <- unique(setdiff(columns, key))
  if (!length(columns)) stop("bf_read_pheno called with no columns")
  own <- .bf_pheno_owners()
  miss <- setdiff(columns, names(own))
  if (length(miss)) stop(length(miss), " columns in no current export: ", paste(head(miss, 20), collapse = ", "))

  message("bf_read_pheno: ", length(columns), " columns from ", BF_PHENO_RAW)
  out <- NULL
  for (dm in names(BF_PHENO_EXPORTS)) {
    cols <- columns[own[columns] == dm]
    if (!length(cols)) next
    path <- .bf_pheno_data_file(bf_pheno_export_dir(dm))
    txt <- if (isTRUE(as_str)) cols else if (is.character(as_str)) intersect(cols, as_str) else character()
    cc <- list(character = c(key, txt))
    d <- data.table::fread(path, select = c(key, cols), colClasses = cc, na.strings = c("", "NA"), showProgress = FALSE)
    for (j in txt) {
      v <- trimws(d[[j]]); v[v %in% c("", "nan", "NA")] <- NA
      data.table::set(d, j = j, value = v)
    }
    d[, Study := trimws(Study)]
    d[, sid := trimws(sid)]
    vis <- suppressWarnings(as.numeric(d$Visit))
    if (any(is.na(vis) & !is.na(d$Visit) & trimws(d$Visit) != "")) stop(dm, ": a Visit that is not a number")
    d[, Visit := vis]
    n0 <- nrow(d)
    d <- d[!is.na(Study) & !is.na(sid) & !is.na(Visit)]
    n_nokey <- n0 - nrow(d)
    d <- unique(d)
    n_copy <- n0 - n_nokey - nrow(d)
    if (anyDuplicated(d, by = key)) stop(dm, ": rows share a Study x sid x Visit with different values")
    message(sprintf("  %s: %d columns, %d rows (%d without Study/sid/Visit, %d exact copies left out)",
                    dm, length(cols), nrow(d), n_nokey, n_copy))
    out <- if (is.null(out)) d else merge(out, d, by = key, all = TRUE)
  }
  if (anyDuplicated(out, by = key)) stop("bf_read_pheno: repeated Study x sid x Visit after the merge")
  message("bf_read_pheno: ", nrow(out), " rows")
  out[, c(key, columns), with = FALSE]
}
