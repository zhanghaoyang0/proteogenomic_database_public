#!/usr/bin/env Rscript

# Owns the FinnGen endpoint -> disease class map: each endpoint takes the ICD-10 chapter
# of its own inclusion codes (not FinnGen's endpoint categories, which mix chapters with
# endpoint groups).
#
# Rule, per endpoint of the three R12 manifests, from the FinnGen DF12 endpoint
# definitions:
# - inclusion codes: HD_ICD_10, COD_ICD_10, OUTPAT_ICD, KELA_REIMB_ICD (ICD-10) and
#   CANC_TOPO (cancer register, ICD-O-3 topography: C codes, chapter II); INCLUDE is
#   resolved recursively; *_EXCL, CONDITIONS, ICD-8/9, ATC and operation codes ignored;
# - a code's chapter = its first three characters (WHO ranges; D00-D49 II, D50-D89 III,
#   H00-H59 VII, H60-H95 VIII);
# - one chapter -> that chapter's class; more than one -> "Multiple chapters" (no
#   majority rule); none -> "No ICD-10 code" (operation, drug-purchase or
#   questionnaire endpoints);
# - an _EXALLC / _EXMORE endpoint changes only the controls: it takes the codes of its
#   base endpoint.
# Endpoints absent from DF12 must be listed in NOT_IN_DF12 (-> "No ICD-10 code"); any
# other absent endpoint stops the run, so a new release cannot fall through silently.
#
#   OUT: info/finngen_endpoint_class.csv  (fg_phenotype, class, icd10_chapters, df12_name)
#        read by code/06_external_data/collect_trait_info.R for trait_info's
#        `category` and `icd10_chapters`.
#
# Usage:  Rscript code/06_external_data/finngen_reclass.R

suppressPackageStartupMessages({ library(data.table); library(readxl) })

args_all   <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", args_all[grep("^--file=", args_all)])
script_dir <- dirname(normalizePath(script_file))
repo_root  <- normalizePath(file.path(script_dir, "..", ".."))
setwd(repo_root)

FIN_INFO  <- path.expand("~/db/shared_data/gwas/finngen/info")
MANIFESTS <- file.path(FIN_INFO, c(
  "finngen_R12_manifest.tsv",
  "FinnGen_R12_MVP_UKBB_manifest.tsv",
  "finngen_R12_meta_analysis_mapping_with_definitions.tsv"
))
DF12 <- file.path(FIN_INFO, "FINNGEN_ENDPOINTS_DF12_Final_2023-05-17_public.xlsx")
OUT_CSV <- "info/finngen_endpoint_class.csv"
ICD_COLS <- c("HD_ICD_10", "COD_ICD_10", "OUTPAT_ICD", "KELA_REIMB_ICD", "CANC_TOPO")
NOT_IN_DF12 <- c("BMI_IRN", "CURRENT_SMOKER", "EVER_SMOKER", "HEIGHT_IRN",
                 "O15_POSTPART_HEAMORRH_ALLW", "WEIGHT_IRN")

for (f in c(MANIFESTS, DF12)) if (!file.exists(f)) stop("missing input: ", f)
d <- as.data.table(read_excel(DF12, col_types = "text"))[!is.na(NAME) & !startsWith(NAME, "#")]
if (anyDuplicated(d$NAME)) stop("DF12 repeats an endpoint NAME")

CH <- data.table(
  chapter = c("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII",
              "XIV", "XV", "XVI", "XVII", "XVIII", "XIX", "XX", "XXI", "XXII"),
  class = c("Infectious", "Neoplasms", "Blood & immune", "Endocrine & metabolic", "Psychiatric",
            "Neurological", "Eye", "Ear", "Circulatory", "Respiratory", "Digestive", "Skin",
            "Musculoskeletal", "Genitourinary", "Pregnancy", "Perinatal", "Congenital", "Symptoms",
            "Injury", "External causes", "Health status/contact", "Special purposes"))
U3 <- as.vector(outer(LETTERS, sprintf("%02d", 0:99), paste0))
chap3 <- function(code) {
  l <- substr(code, 1, 1); n <- as.integer(substr(code, 2, 3))
  fcase(l %in% c("A", "B"), "I", l == "C", "II", l == "D" & n <= 49, "II", l == "D", "III",
        l == "E", "IV", l == "F", "V", l == "G", "VI", l == "H" & n <= 59, "VII", l == "H", "VIII",
        l == "I", "IX", l == "J", "X", l == "K", "XI", l == "L", "XII", l == "M", "XIII",
        l == "N", "XIV", l == "O", "XV", l == "P", "XVI", l == "Q", "XVII", l == "R", "XVIII",
        l %in% c("S", "T"), "XIX", l %in% c("V", "W", "X", "Y"), "XX", l == "Z", "XXI",
        l == "U", "XXII")
}
U3_CH <- setNames(chap3(U3), U3)

tokens <- function(alt) regmatches(alt, gregexpr("\\[[^]]*\\]|.", alt))[[1]]
alt_codes <- function(alt) {
  tk <- tokens(sub("&.*$", "", sub("^%", "", alt)))
  bad <- tk[!grepl("^(\\[[0-9A-Z|-]+\\]|[0-9A-Z.])$", tk)]
  if (length(bad)) stop("unexpected token in DF12 pattern '", alt, "': ", paste(bad, collapse = " "))
  out <- U3[grepl(paste0("^", paste(head(tk, 3), collapse = "")), U3)]
  if (!length(out)) stop("DF12 pattern matches no ICD-10 code: ", alt)
  out
}
ALT <- new.env()
SKIPPED <- character()
codes_of <- function(pat) {
  if (is.na(pat)) return(character())
  alts <- setdiff(trimws(unlist(strsplit(pat, "\\|(?![^\\[]*\\])", perl = TRUE))), c("", "ANY", "$!$"))
  SKIPPED <<- union(SKIPPED, alts[grepl("^[0-9]", alts)])
  alts <- alts[!grepl("^[0-9]", alts)]
  unique(unlist(lapply(alts, function(a) {
    if (is.null(ALT[[a]])) ALT[[a]] <- alt_codes(a)
    ALT[[a]]
  })))
}

MEMO <- new.env()
resolve <- function(name, path = character()) {
  if (name %in% path) stop("DF12 INCLUDE cycle: ", paste(c(path, name), collapse = " -> "))
  if (!is.null(MEMO[[name]])) return(MEMO[[name]])
  i <- match(name, d$NAME)
  if (is.na(i)) stop("DF12 INCLUDE names an endpoint it does not define: ", name)
  r <- d[i]
  own <- unlist(lapply(ICD_COLS, function(c) codes_of(r[[c]])))
  inc <- if (is.na(r$INCLUDE)) character() else trimws(strsplit(r$INCLUDE, "|", fixed = TRUE)[[1]])
  inc <- sub("^K\\.", "", inc)
  MEMO[[name]] <- unique(c(own, unlist(lapply(inc, resolve, path = c(path, name)))))
  MEMO[[name]]
}

ph <- unique(unlist(lapply(MANIFESTS, function(p) {
  m <- fread(p, quote = "", showProgress = FALSE)
  k <- names(m)[tolower(names(m)) %in% c("phenocode", "fg_phenotype")]
  if (length(k) != 1L) stop(basename(p), ": no phenocode / fg_phenotype column")
  trimws(as.character(m[[k]]))
})))
ph <- ph[!is.na(ph) & nzchar(ph)]
e <- data.table(fg_phenotype = ph)
e[, df12_name := fifelse(fg_phenotype %in% d$NAME, fg_phenotype, sub("_(EXALLC|EXMORE)$", "", fg_phenotype))]
e[!df12_name %in% d$NAME, df12_name := NA_character_]
drift <- e[is.na(df12_name) & !fg_phenotype %in% NOT_IN_DF12, fg_phenotype]
if (length(drift)) stop(length(drift), " manifest endpoint(s) have no DF12 definition and are not in ",
                        "NOT_IN_DF12: ", paste(head(drift, 10), collapse = ", "),
                        " -- check the DF release, or list them in code/06_external_data/finngen_reclass.R")
stale <- setdiff(NOT_IN_DF12, e[is.na(df12_name), fg_phenotype])
if (length(stale)) message("note: NOT_IN_DF12 entries now defined or not in the manifests: ",
                           paste(stale, collapse = ", "))

e[, icd10_chapters := vapply(df12_name, function(n) {
  if (is.na(n)) return("")
  ch <- unique(U3_CH[resolve(n)])
  paste(CH$chapter[CH$chapter %in% ch], collapse = ";")
}, "")]
e[, class := fcase(icd10_chapters == "", "No ICD-10 code",
                   grepl(";", icd10_chapters, fixed = TRUE), "Multiple chapters",
                   default = CH$class[match(icd10_chapters, CH$chapter)])]
if (anyNA(e$class)) stop("an endpoint got no class")
setorder(e, fg_phenotype)
e <- e[, .(fg_phenotype, class, icd10_chapters, df12_name)]

tmp_csv <- paste0(OUT_CSV, ".tmp")
fwrite(e, tmp_csv)
if (!file.rename(tmp_csv, OUT_CSV)) stop("could not move ", tmp_csv, " to ", OUT_CSV)
message("wrote ", nrow(e), " endpoints -> ", OUT_CSV, " (", e[!is.na(df12_name), .N], " in DF12, ",
        e[is.na(df12_name), .N], " listed as not in DF12)")
if (length(SKIPPED)) message("digit-led (non-ICD-10) alternatives skipped: ", paste(sort(SKIPPED), collapse = " "))
print(e[, .N, by = class][order(-N)])
