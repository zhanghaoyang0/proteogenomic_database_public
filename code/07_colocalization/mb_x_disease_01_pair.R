#!/usr/bin/env Rscript

# Generate coloc pairs (MetaBrain eQTL x disease) — the coloc.susie replacement for
# the legacy coloc.abf mb_x_disease. Same regional pre-filter style as
# protein_x_disease_01_pair.R, with the exposure side = MetaBrain (tissue, ENSG)
# cis windows instead of protein cis windows.
#   Keep (mb gene, disease) pairs where a disease clump lead SNP (p<5e-8) falls in
#   the MetaBrain gene cis window (gene +/- 1 Mb, from the manifest start/end).
# FinnGen and Other outcomes, as in protein_x_disease. Output:
#   info/mb_x_disease/coloc_pair.csv  and  coloc_pair_todo.csv

SCRIPT_DIR <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)[1L]
  if (is.na(fa)) getwd() else dirname(normalizePath(sub("^--file=", "", fa)))
})()
source(file.path(SCRIPT_DIR, "functions_db.R"))
source(file.path(SCRIPT_DIR, "functions_coloc.R"))
source(path.expand("code/lib/gwas_functions.R"))

MB_INFO   <- path.expand("./info/metabrain/trait_lowest_p.csv")
COLOC_DIR <- file.path(COLOC_ROOT, "mb_x_disease")
INFO_DIR  <- file.path(COLOC_DIR, "info")
TMP_DIR   <- file.path(COLOC_DIR, "tmp_chunks")
DB_FILE   <- file.path(COLOC_DIR, "coloc.db")
DB_TABLE  <- "coloc_mb_x_disease"
KEY_COLS  <- c("tissue", "ENSG", "outcome_id")
CLUMP_DIRS <- list(
  "FinnGen meta-analysis" = file.path(GWAS_BASE, "finngen/clump", CLUMP_SUBDIR),
  "Other"                 = file.path(GWAS_BASE, "other/clump", CLUMP_SUBDIR)
)
assert_clump_dirs(CLUMP_DIRS)
dir.create(INFO_DIR, showWarnings = FALSE, recursive = TRUE)

t0 <- proc.time()[[3L]]

mb <- fread(MB_INFO)
setnames(mb, c("REGION", "ENSG_id"), c("tissue", "ENSG"))
mb <- mb[!is.na(start) & !is.na(end) & !is.na(CHR)]
mb[, CHR := as.integer(CHR)]
mb <- mb[lowest_p < P_EGENE_DEFAULT]
setorder(mb, tissue, GENE, lowest_p)
mb <- unique(mb, by = c("tissue", "GENE"))
mb_win <- unique(mb[, .(tissue, ENSG, GENE, e_chr = CHR, cis_start = start, cis_end = end)])
msg("MetaBrain cis windows: ", nrow(mb_win), " (tissue,ENSG)")
cog <- cognate_ensg(coloc_protein_list()$exposure_id)
mb_win <- mb_win[sub("\\..*$", "", ENSG) %in% cog]
msg("... restricted to genes encoding a BF2 protein: ", nrow(mb_win), " (tissue,ENSG)")

disease_snps <- read_disease_leads(CLUMP_DIRS)
msg("Disease clump lead SNPs: ", nrow(disease_snps), " across ", uniqueN(disease_snps$outcome_id), " outcomes")

hits <- merge(mb_win, disease_snps, by.x = "e_chr", by.y = "CHR", allow.cartesian = TRUE)
hits <- hits[BP >= cis_start & BP <= cis_end]
stopifnot(!anyNA(hits$SNP))
pair <- hits[, .(o_leads = paste(sort(unique(SNP)), collapse = ";")),
             by = .(tissue, ENSG, GENE, outcome_id, outcome_source)]
pair[, exposure_source := "metabrain"]
msg("Pairs passing regional filter: ", nrow(pair))

MB_FINEMAP_DIR <- file.path(GWAS_BASE, "metabrain/finemapping")
mb_fm_files <- list.files(MB_FINEMAP_DIR, "\\.finemapped\\.tsv\\.gz$", full.names = TRUE)
has_finemap_row <- vapply(mb_fm_files, function(f) {
  nrow(tryCatch(fread(f, nrows = 1L, showProgress = FALSE),
                error = function(e) stop("cannot read ", f, ": ", conditionMessage(e)))) > 0L
}, logical(1L))
mb_te_with_fit <- sub("\\.finemapped\\.tsv\\.gz$", "", basename(mb_fm_files[has_finemap_row]))
pair[, te := paste0(tissue, "_", ENSG)]
n_pre <- nrow(pair)
pair <- pair[te %in% mb_te_with_fit]
pair[, te := NULL]
msg("kept ", nrow(pair), "/", n_pre, " pairs whose current mb fine-map has rows")

msg("pairs by outcome source: ", paste(pair[, .N, by = outcome_source][, paste(outcome_source, N)], collapse = ", "))

setorder(pair, outcome_id, tissue, ENSG)
out_pair <- file.path(INFO_DIR, "coloc_pair.csv")
fwrite(pair, out_pair)
msg("Final coloc pairs: ", nrow(pair), " -> ", out_pair)

pair[, input_mtime := pmax(as.numeric(file.mtime(eqtl_finemap_path("metabrain", tissue, ENSG))),
                           as.numeric(file.mtime(disease_finemap_path(outcome_source, outcome_id))),
                           na.rm = TRUE)]
write_coloc_todo(pair, DB_FILE, DB_TABLE, KEY_COLS, TMP_DIR, INFO_DIR)
