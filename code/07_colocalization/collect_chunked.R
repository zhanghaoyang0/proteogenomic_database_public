#!/usr/bin/env Rscript
# Shared body of x_disease_03_collect.R, the collector of the X_CHAINS (protein, mb and
# metabolite x disease; protein x metabolite). The chains differ only in a directory, a
# table name, the key columns and the annotate() call (X_CHAINS in functions_coloc.R). protein_x_eqtl_03_collect.R is NOT one of
# these -- the eQTL chains stage into staging/ + data/ rather than tmp_chunks/, so they keep their own
# collector.
#
# Source: tmp_chunks/chunk_*.tsv, this run's output, one file per job (removed
# after import). Nothing is seeded from an older result/*.tsv: on an empty ledger that
# would re-import whatever old table was there.
#
# Import is an upsert on `key_cols`, so re-running a subset of pairs replaces
# exactly their rows. Chunks are deleted only AFTER they are in the ledger, never
# while they are still the sole record.
#
# annotate: optional function(all, pair) run on the exported rows just before the
# write -- the chain's add_component_flags() call, which needs the pair list for
# outcome_source.
collect_chunked <- function(coloc_dir, db_table, key_cols, annotate = NULL) {
  COLOC_DIR <- path.expand(coloc_dir)
  TMP_DIR   <- file.path(COLOC_DIR, "tmp_chunks")
  DB_FILE   <- file.path(COLOC_DIR, "coloc.db")
  PAIR_FILE <- file.path(COLOC_DIR, "info", "coloc_pair.csv")
  RESULT    <- file.path(COLOC_DIR, "result", paste0(db_table, ".tsv"))
  KEEP_CHUNKS <- nzchar(Sys.getenv("KEEP_CHUNKS", ""))
  dir.create(dirname(RESULT), showWarnings = FALSE, recursive = TRUE)

  pair_key <- function(d)
    do.call(paste, c(lapply(key_cols, function(k) as.character(d[[k]])), sep = KEY_SEP))

  chunks <- list.files(TMP_DIR, pattern = "^chunk_.*\\.tsv$", full.names = TRUE)
  if (length(chunks)) {
    chunks <- chunks[order(file.mtime(chunks))]
    all <- rbindlist(lapply(seq_along(chunks), function(i) fread(chunks[i])[, .src := i]), fill = TRUE)
    msg("chunks: ", length(chunks), " file(s), ", nrow(all), " rows")
    all[, .pk := pair_key(all)]
    all <- all[all[, .I[.src == max(.src)], by = .pk]$V1]
    all[, c(".src", ".pk") := NULL]
    msg("after keeping the newest chunk per pair: ", nrow(all))
    db_upsert(DB_FILE, db_table, all, key_cols)
    msg("imported chunks -> ", DB_FILE)
  } else {
    msg("no chunk files in ", TMP_DIR)
  }

  if (!file.exists(PAIR_FILE)) stop("missing pair list: ", PAIR_FILE)
  pair  <- fread(PAIR_FILE)
  pairs <- unique(pair_key(pair))
  all <- db_read_all(DB_FILE, db_table)
  if (is.null(all) || !nrow(all)) stop("ledger is empty: ", DB_FILE)
  all[, .pk := pair_key(all)]
  n_stale <- uniqueN(all[!.pk %in% pairs, .pk])
  if (n_stale) msg("ledger pairs not in the current pair list (not exported): ", n_stale)
  all <- all[.pk %in% pairs]
  got_n <- uniqueN(all$.pk)
  all[, .pk := NULL]
  msg("ledger: ", nrow(all), " rows | coverage: ", round(100 * got_n / length(pairs), 2),
      "% (", got_n, "/", length(pairs), ")")
  if (got_n < length(pairs) && !nzchar(Sys.getenv("ALLOW_PARTIAL", "")))
    stop(length(pairs) - got_n, " pair(s) not computed -- run them, or set ALLOW_PARTIAL=1")

  cat("\nstatus breakdown:\n"); print(all[, .N, by = status][order(-N)])

  if (!is.null(annotate)) annotate(all, pair)
  if ("computed_at" %in% names(all)) all[, computed_at := NULL]
  fwrite(all, RESULT, sep = "\t")
  msg("wrote -> ", RESULT)

  if (length(chunks) && !KEEP_CHUNKS) {
    unlink(chunks)
    msg("removed ", length(chunks), " chunk file(s) (set KEEP_CHUNKS=1 to keep)")
  }
  invisible(RESULT)
}
