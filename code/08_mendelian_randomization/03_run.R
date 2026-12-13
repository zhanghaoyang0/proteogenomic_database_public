#!/usr/bin/env Rscript

# Per-chunk MR runner: rows [MR_PAIR_ROW_START, MR_PAIR_ROW_END] of mr_pair_todo.csv.gz.
# IVs: read from info/mr_iv.tsv.gz, written once per run by 02_extract_iv.R.
# Methods (n_iv >=2): IVW + Egger + Weighted median + Weighted mode + Q + Egger intercept.
# Methods (n_iv ==1): Wald ratio.
# Every pair: Steiger directionality (steiger_test(), functions_mr.R) on the same IVs.
# Storage: 1 row per pair -> tmp_chunks/chunk_{start}_{end}.tsv;
#          n_iv == 1: SNP info inlined in TSV (lead_snp/EA/NEA/EAF/beta_e/se_e/p_e/
#                     beta_o/se_o/p_o/N_o); no RDS written.
#          n_iv >= 2: nothing per SNP; the IVs are in mr_iv.tsv.gz and the outcome
#                     side in its clean file.

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

source(path.expand("code/lib/common.R"))   # GWAS_BASE, msg
source(path.expand("code/08_mendelian_randomization/functions_mr.R"))   # harmonize, steiger_test, run_mr, validate_mr
# MR_ARM names the arm (MR_ARMS in ../lib/common.R); submit_mr_chunks.sh exports it.
ARM <- Sys.getenv("MR_ARM", "")
if (!ARM %in% MR_ARMS)
  stop("set MR_ARM to one of ", paste(MR_ARMS, collapse = ", "), ", not '", ARM, "'", call. = FALSE)
MR_DIR      <- file.path(MR_ROOT, ARM)
TMP_DIR     <- file.path(MR_DIR, "tmp_chunks")
PAIR_FILE   <- file.path(MR_DIR, "info", "mr_pair_todo.csv.gz")
IV_FILE     <- file.path(MR_DIR, "info", "mr_iv.tsv.gz")

dir.create(TMP_DIR, showWarnings = FALSE, recursive = TRUE)

ROW_START <- as.integer(Sys.getenv("MR_PAIR_ROW_START", "1"))
ROW_END   <- as.integer(Sys.getenv("MR_PAIR_ROW_END",   "0"))
if (ROW_END < ROW_START) ROW_END <- ROW_START

t0  <- proc.time()[[3L]]

pair <- fread(PAIR_FILE)[ROW_START:ROW_END]
pair <- pair[!is.na(exposure_id) & !is.na(outcome_id)]
if (!"exposure_N" %in% names(pair) || anyNA(pair$exposure_N))
  stop("exposure_N missing in ", PAIR_FILE, " (Steiger needs it); rerun 02")
msg("rows ", ROW_START, "-", ROW_END, " -> ", nrow(pair), " pairs")

# The IV table must come from this todo list: an exposure it does not list was not
# extracted (an older table, or 02b not run), which is not the same as "no IV".
if (!file.exists(IV_FILE) || file.mtime(IV_FILE) < file.mtime(PAIR_FILE))
  stop(IV_FILE, " is missing or older than ", PAIR_FILE, " -- run 02_extract_iv.R")
iv_all <- fread(IV_FILE, colClasses = c(SNP = "character", EA_e = "character", NEA_e = "character"),
              na.strings = c("", "NA"))   # fwrite writes the no-IV row's NA SNP as ""
missing_expo <- setdiff(pair$exposure_id, iv_all$exposure_id)
if (length(missing_expo)) stop(length(missing_expo), " exposures not in ", IV_FILE,
                               ", e.g. ", missing_expo[1])
iv_all <- split(iv_all[!is.na(SNP)], by = "exposure_id", keep.by = FALSE)

# The outcome type is the arm's suffix: disease (FinnGen/Other) or metabolite (BF2 CSF).
OUT_TYPE <- sub("^[a-z]+2", "", ARM)
outcome_path <- function(src, id) {
  sub <- if (OUT_TYPE == "metabolite") "bf2/clean/metabolite" else if (src == "Other") "other/clean" else "finngen/clean"
  file.path(GWAS_BASE, sub, paste0(id, ".tsv.gz"))
}

oc_cache_id  <- ""
oc_cache_dat <- NULL
load_outcome <- function(id, src) {
  if (id == oc_cache_id) return(oc_cache_dat)
  p <- outcome_path(src, id)
  # Every outcome in the pair list was selected from an existing clean file, so a
  # missing one is a broken input, not a result. It used to become a "no_outcome"
  # row that the ledger then recorded as done. Fail the chunk instead.
  if (!file.exists(p)) stop("outcome file not found: ", p, call. = FALSE)
  d <- fread(p)
  oc_cache_id  <<- id
  oc_cache_dat <<- d
  d
}

# run_mr() and validate_mr() live in functions_mr.R (shared with 06_replicate_bf1.R).

stub <- function(p, status, n_ivs = NA_integer_) {
  data.table(exposure_id = p$exposure_id, outcome_id = p$outcome_id,
             n_ivs = n_ivs, status = status)
}

results <- vector("list", nrow(pair))
for (i in seq_len(nrow(pair))) {
  p <- pair[i]
  iv <- iv_all[[p$exposure_id]]
  if (is.null(iv) || !nrow(iv)) { results[[i]] <- stub(p, "no_iv"); next }
  oc <- load_outcome(p$outcome_id, p$outcome_source)
  if (!any(iv$SNP %in% oc$SNP))   { results[[i]] <- stub(p, "no_overlap"); next }
  hm <- harmonize(iv, oc)
  if (is.null(hm) || !nrow(hm))   { results[[i]] <- stub(p, "harmo_fail"); next }
  mr_res <- run_mr(hm)
  mr_res$exposure_id <- p$exposure_id
  mr_res$outcome_id  <- p$outcome_id
  mr_res$n_ivs       <- nrow(hm)
  mr_res             <- c(mr_res, steiger_test(hm, p$exposure_N))
  mr_res$status      <- validate_mr(mr_res)
  results[[i]] <- as.data.table(mr_res)
  if (i %% 200L == 0L) msg("done ", i, "/", nrow(pair))
}

dt <- rbindlist(results, fill = TRUE)
setcolorder(dt, c("exposure_id", "outcome_id", "status", "n_ivs"))
# The job id makes the name unique: row indices name different pairs once a retry's todo
# has dropped finished pairs, and a retry overwrote the only copy of a finished chunk
# (code review 2026-12-05 POST-03).
job_id <- Sys.getenv("SLURM_JOB_ID", paste0("pid", Sys.getpid()))
chunk_file <- file.path(TMP_DIR, sprintf("chunk_%s_%07d_%07d.tsv", job_id, ROW_START, ROW_END))
# Written under another name and renamed: 02 and 04 take any chunk_*.tsv as finished.
fwrite(dt, paste0(chunk_file, ".part"), sep = "\t")
if (!file.rename(paste0(chunk_file, ".part"), chunk_file)) stop("could not write ", chunk_file)
msg("wrote ", nrow(dt), " rows -> ", chunk_file)
