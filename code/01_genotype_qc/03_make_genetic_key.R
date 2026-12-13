# Build BF1/BF2 genetic sample ID mapping: sid -> FID, IID
# Output:
#   ~/db/secure_data/bf/pheno/clean/bf1_sid_iid.csv
#   ~/db/secure_data/bf/pheno/clean/bf2_sid_iid.csv
#   ~/db/secure_data/bf/pheno/clean/bf{1,2}_iid_no_pheno.txt, bf{1,2}_iid_flagged.txt
#     (flagged: from ~/db/secure_data/bf/docs/error_sample_bf{1,2}.txt, one per cohort)
#     (IIDs that 06_qc_harmonize_1kg.sh drops in its key filter)
# Usage: Rscript 03_make_genetic_key.R
#
# A row is kept only if its IID is a sample in the RAW array delivery (before
# imputation): that is what "has array genotype" means. The sample xlsx also
# carries placeholders in the IID column for samples without usable genotypes
# (BF1: "QC FAIL" on 134 sids); written through, they made one fake
# "IID" shared by many sids. Dropped rows are counted, and placeholder strings
# (any IID value shared by several sids) are printed -- they are not sample ids.
#
# The kept IIDs must also be the ids of the imputed pfiles that downstream
# joins against (01_vcf_import renames via the genetic key); the overlap is
# checked and a low one stops the script rather than writing a key no
# pipeline can use.

library(data.table)
library(readxl)

genome_dir <- path.expand(Sys.getenv("BF_ROOT", "~/db/secure_data/bf"))
pheno_clean_dir <- file.path(genome_dir, "pheno/clean")
dir.create(pheno_clean_dir, showWarnings = FALSE, recursive = TRUE)
MIN_IMPUTED_OVERLAP <- 0.9

clean_key_id <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL", "<NA>")] <- NA_character_
  x
}

pick_first <- function(nm, rx) {
  hit <- grep(rx, nm, value = TRUE, ignore.case = TRUE)[1]
  if (is.na(hit)) stop("xlsx: no column matching ", rx)
  hit
}

zstrip <- function(x) sub("^0+(?=.)", "", x, perl = TRUE)

skey <- function(x) sub("^MLDSMIX", "MLDSMI", toupper(gsub("[-_[:space:]]", "", x)))

pheno_main <- file.path(genome_dir, "pheno/raw/haoyang__20260227_112046_PET/haoyang__20260227_112046_x.csv")
pheno_ids <- file.path(genome_dir, "pheno/clean/haoyang__20260227_112046_PET_ids.csv")
for (f in c(pheno_main, pheno_ids)) if (!file.exists(f)) stop("missing ", f)
if (file.mtime(pheno_main) > file.mtime(pheno_ids)) {
  stop(pheno_ids, " is older than the PET export -- rerun code/01_genotype_qc/02_extract_sample_ids.py")
}
SAMPLE_ID_COLS <- c("OBARCODE", "blood_sample_id")
pet <- fread(pheno_ids, select = c("sid", "aid", SAMPLE_ID_COLS), colClasses = "character")
if (!all(c("sid", "aid", SAMPLE_ID_COLS) %in% names(pet))) {
  stop("id table lacks: ", paste(setdiff(c("sid", "aid", SAMPLE_ID_COLS), names(pet)), collapse = ", "))
}
for (j in names(pet)) set(pet, j = j, value = clean_key_id(pet[[j]]))
pheno_sids <- unique(na.omit(pet$sid))
pheno_ambiguous <- unique(skey(pheno_sids)[duplicated(skey(pheno_sids))])
pheno_sid <- setNames(pheno_sids, skey(pheno_sids))[!duplicated(skey(pheno_sids))]
message("phenotype table: ", length(pheno_sids), " sids (", length(pheno_ambiguous), " ambiguous skeys)")

sample_alias <- unique(rbindlist(lapply(SAMPLE_ID_COLS, function(j)
  pet[!is.na(get(j)) & !is.na(sid), .(skey = skey(get(j)), sid, col = j)])), by = c("skey", "sid", "col"))
alias_ambiguous <- sample_alias[, .(n = uniqueN(sid)), by = skey][n > 1, skey]
alias_first <- sample_alias[!duplicated(skey)]
alias_sid <- setNames(alias_first$sid, alias_first$skey)
alias_col <- setNames(alias_first$col, alias_first$skey)
message("phenotype table sample ids: ", length(alias_sid), " (", length(alias_ambiguous),
        " on more than one sid)")
sid_aid <- unique(pet[!is.na(sid) & !is.na(aid), .(sid, aid)])
rm(pet)

id_shape <- function(x) gsub("[A-Za-z]", "A", gsub("[0-9]", "#", x))

read_iids <- function(path) {
  if (!file.exists(path)) stop("missing ", path)
  if (grepl("\\.fam$", path)) {
    iid <- fread(path, header = FALSE, select = 2, colClasses = "character")[[1]]
  } else {
    d <- fread(path, colClasses = "character")
    col <- intersect(c("IID", "#IID"), names(d))[1]
    if (is.na(col)) stop("no IID or #IID column in ", path)
    iid <- d[[col]]
  }
  unique(clean_key_id(iid))
}

build_key <- function(label, xlsx, sid_rx, raw_samples, imputed_psam, out, flagged = NULL) {
  message("Processing ", label, "...")
  genotyped <- read_iids(raw_samples)
  message("  samples in raw array delivery: ", length(genotyped))
  geno_z <- zstrip(genotyped)

  raw <- as.data.table(read_excel(xlsx, col_types = "text", .name_repair = "unique_quiet"))
  iid_cols <- grep("^IID", names(raw), value = TRUE)
  fid_cols <- grep("^FID", names(raw), value = TRUE)
  if (!length(iid_cols)) stop(label, ": xlsx has no IID column")
  hits <- sapply(iid_cols, function(j) sum(zstrip(clean_key_id(raw[[j]])) %in% geno_z))
  k <- which.max(hits)
  message("  genotyped IIDs per xlsx IID column: ",
          paste(sprintf("%s %d", iid_cols, hits), collapse = ", "), " -> using ", iid_cols[k])
  if (length(fid_cols) != length(iid_cols)) stop(label, ": ", length(fid_cols), " FID vs ",
                                                 length(iid_cols), " IID columns")
  cols <- c(fid_cols[k], iid_cols[k], pick_first(names(raw), sid_rx))
  raw <- raw[, ..cols]
  setnames(raw, c("FID", "IID", "sid"))
  for (j in names(raw)) set(raw, j = j, value = clean_key_id(raw[[j]]))
  raw <- raw[!is.na(IID) & !is.na(sid)]
  message("  xlsx rows with sid and IID: ", nrow(raw))

  shared <- raw[, .(n_sid = uniqueN(sid)), by = IID][n_sid > 1 & !(zstrip(IID) %in% geno_z)]
  if (nrow(shared)) {
    message("  placeholder IID values (several sids, not in raw delivery; printed as-is):")
    for (i in seq_len(nrow(shared))) message(sprintf("    %-20s on %d sids", shared$IID[i], shared$n_sid[i]))
  }
  key <- raw[zstrip(IID) %in% geno_z]
  if (!nrow(key)) stop(label, ": no xlsx IID is in ", raw_samples, " -- id format mismatch; not writing ", out)
  message("  dropped, IID not in raw delivery: ", nrow(raw) - nrow(key),
          " (of which placeholders: ", sum(raw$IID %in% shared$IID), ")")

  k_xlsx <- skey(key$sid)
  hit <- k_xlsx %in% names(pheno_sid)
  if (any(hit & k_xlsx %in% pheno_ambiguous)) {
    stop(label, ": ", sum(hit & k_xlsx %in% pheno_ambiguous),
         " sids match several phenotype-table spellings")
  }
  respelled <- hit & key$sid != pheno_sid[k_xlsx]
  key[hit, sid := pheno_sid[k_xlsx[hit]]]
  message("  sids in phenotype table: ", sum(hit), " / ", nrow(key),
          " (respelled to its spelling: ", sum(respelled), "; not in it: ", sum(!hit), ")")

  via <- !hit & k_xlsx %in% names(alias_sid)
  if (any(via & k_xlsx %in% alias_ambiguous)) {
    stop(label, ": ", sum(via & k_xlsx %in% alias_ambiguous),
         " key sids are a sample id of more than one phenotype-table sid")
  }
  if (any(via)) {
    by_col <- table(alias_col[k_xlsx[via]])
    message("  resolved through a sample id to the person's sid: ", sum(via), " (",
            paste(sprintf("%s %d", names(by_col), by_col), collapse = ", "), ")")
    key[via, sid := alias_sid[k_xlsx[via]]]
  }
  left <- !hit & !via
  if (any(left)) {
    sh <- sort(table(id_shape(key$sid[left])), decreasing = TRUE)
    message("  still not in the phenotype table: ", sum(left), " -- shapes: ",
            paste(sprintf("%s %d", names(sh), sh), collapse = ", "))
  }
  no_pheno_iid <- unique(key$IID[left])

  key <- unique(key, by = c("sid", "IID"))
  if (anyDuplicated(key$sid)) stop(label, ": ", sum(duplicated(key$sid)), " sids map to more than one IID",
                                   if (any(via)) " -- possibly a person genotyped twice, found by the sample-id lookup" else "")
  if (anyDuplicated(zstrip(key$IID))) stop(label, ": ", sum(duplicated(zstrip(key$IID))), " IIDs map to more than one sid")

  imputed <- read_iids(imputed_psam)
  in_imp <- zstrip(key$IID) %in% zstrip(imputed)
  overlap <- mean(in_imp)
  message(sprintf("  kept IIDs also in imputed psam: %d / %d (%.1f%%)",
                  sum(in_imp), nrow(key), 100 * overlap))
  if (overlap < MIN_IMPUTED_OVERLAP) {
    stop(label, ": only ", round(100 * overlap, 1), "% of kept IIDs are in ", imputed_psam,
         " -- raw and imputed IIDs are not the same id space; not writing ", out)
  }

  flagged_iid <- character(0)
  if (!is.null(flagged)) {
    if (!file.exists(flagged)) stop("missing ", flagged)
    fs <- clean_key_id(readLines(flagged, warn = FALSE))
    fs <- fs[!is.na(fs) & !startsWith(fs, "#")]
    if (!length(fs)) stop(flagged, ": no sids")
    unknown <- !(skey(fs) %in% names(pheno_sid))
    if (any(unknown)) stop(flagged, ": ", sum(unknown), " sids not in the phenotype table -- shapes: ",
                           paste(unique(id_shape(fs[unknown])), collapse = ", "))
    fs <- unique(unname(pheno_sid[skey(fs)]))
    person <- unique(c(fs, sid_aid[aid %in% sid_aid[sid %in% fs, aid], sid]))
    direct <- key$sid %in% fs
    linked <- key$sid %in% person & !direct
    flagged_iid <- unique(key$IID[direct | linked])
    message("  flagged sids: ", length(fs), "; genotyped IIDs: ", length(flagged_iid),
            " (own sid ", sum(direct), ", through aid ", sum(linked), ")")
  }

  no_pheno_out <- sub("_sid_iid\\.csv$", "_iid_no_pheno.txt", out)
  writeLines(no_pheno_iid, no_pheno_out)
  message("  IIDs without a phenotype-table sid: ", length(no_pheno_iid), " -> ", no_pheno_out)
  flagged_out <- sub("_sid_iid\\.csv$", "_iid_flagged.txt", out)
  writeLines(flagged_iid, flagged_out)
  message("  flagged IIDs: ", length(flagged_iid), " -> ", flagged_out)
  fwrite(key[, .(sid, FID, IID)], out)
  message("  ", label, " key rows: ", nrow(key), " -> ", out)
  invisible(key)
}

build_key("BF1",
          xlsx         = file.path(genome_dir, "array/bf1/raw/Biofinder_Main_GWAS_DATA.xlsx"),
          sid_rx       = "Clinical_ID|^sid",
          raw_samples  = file.path(genome_dir, "array/bf1/raw/BioFINDER1RAWDATA/GSP_2018-054-biofinder.fam"),
          imputed_psam = file.path(genome_dir, "array/bf1/for_impute/bf1_hg19.psam"),
          out          = file.path(pheno_clean_dir, "bf1_sid_iid.csv"),
          flagged      = file.path(genome_dir, "docs/error_sample_bf1.txt"))

build_key("BF2",
          xlsx         = file.path(genome_dir, "array/bf2/raw/GWAS_Full_Data_BF-2.xlsx"),
          sid_rx       = "^sid",
          raw_samples  = file.path(genome_dir, "array/bf2/raw/UB-2844_240229_PLINK_PCF_PLUS/1_BF-2_Genetic_Data.fam"),
          imputed_psam = file.path(genome_dir, "array/bf2/imputed_qc/bf2_hg19_minimalqc.psam"),
          out          = file.path(pheno_clean_dir, "bf2_sid_iid.csv"),
          flagged      = file.path(genome_dir, "docs/error_sample_bf2.txt"))

message("\n✓ Complete: bf1_sid_iid.csv and bf2_sid_iid.csv generated")
