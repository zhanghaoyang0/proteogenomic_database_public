#!/usr/bin/env Rscript
# Clean ADSP FunGen xQTL brain pQTL sumstats (NIAGADS NG00184.v1) into the standard schema,
# one brain cohort per run (mirrors singlebrain_clean.R).
# Output: clean/{tissue}/{ENSG}.tsv.gz, cols CHR POS SNP EA NEA EA_FREQ BETA SE P N (hg19).
#
# FunGen xQTL specifics:
#  - input: the cohort's pQTL "all" bed.gz files (bed3plus17), unpacked from the release
#    tar by fungen_xqtl_clean.sbatch into FX_IN_DIR (node-local)
#  - hg38 -> lifted to hg19 (same chain file as the other eQTL clean scripts)
#  - SNP = dbSNP rsID from QC_info; rows without one are dropped (coloc aligns by rsID)
#  - effect allele = alt (beta_non_ref, beta_se_non_ref, non_ref_af); EA_FREQ is shipped
#  - N per row = num_samples in target_info
#  - several protein entries ("target", e.g. isoforms) can share one gene: per gene the
#    entry with the smallest P is kept, so one gene = one trait as in the eQTL resources;
#    the choice is in the audit table
#  - eGenes = shared min(P) < P_EGENE_DEFAULT rule (see gwas_functions.R)
#
# Tissue chosen by CLI arg or SLURM_ARRAY_TASK_ID (1-based row of info/fungen_xqtl/datasets.csv).
library(data.table)
library(GenomicRanges)
library(rtracklayer)

project_root <- "."
setwd(project_root)
source(file.path(project_root, "code/lib/gwas_functions.R"))

path_fx    <- path.expand("~/db/shared_data/gwas/fungen_xqtl")
path_clean <- file.path(path_fx, "clean")
dir.create(path_clean, recursive = TRUE, showWarnings = FALSE)
path_info_repo <- file.path(project_root, "info", "fungen_xqtl")
path_summary   <- file.path(path_info_repo, "trait_lowest_p")   # per tissue, array-safe
path_audit     <- file.path(path_info_repo, "egene_audit")      # per gene x entry min P + kept flag
dir.create(path_summary, recursive = TRUE, showWarnings = FALSE)
dir.create(path_audit, recursive = TRUE, showWarnings = FALSE)
path_tmp <- file.path(project_root, "tmp/gwas")                  # entry lists (gitignored)
dir.create(path_tmp, recursive = TRUE, showWarnings = FALSE)

manifest <- fread(file.path(path_info_repo, "datasets.csv"))
P_EGENE <- P_EGENE_DEFAULT
CORES   <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))

# --- select tissue -----------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
slurm_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", "")
if (length(args) >= 1 && nzchar(args[1])) {
  row <- manifest[tissue == args[1]]
} else if (nzchar(slurm_id)) {
  row <- manifest[as.integer(slurm_id)]
} else {
  stop("Provide a tissue as arg, or run under SLURM_ARRAY_TASK_ID")
}
if (nrow(row) != 1) stop("Could not resolve a single tissue from args/array id")
tis <- row$tissue
cat("Tissue:", tis, "|", row$label, "|", row$platform, "\n")

in_dir <- Sys.getenv("FX_IN_DIR", "")
if (!nzchar(in_dir) || !dir.exists(in_dir)) stop("FX_IN_DIR not set or missing (set by fungen_xqtl_clean.sbatch)")
files <- list.files(in_dir, pattern = paste0("^FunGenADv1\\.", row$cohort, "\\.pQTL\\..*_all\\..*\\.bed\\.gz$"),
                    recursive = TRUE, full.names = TRUE)
if (length(files) != 44) stop("expected 44 'all' files (22 chr x snp/indel) for ", row$cohort, ", found ", length(files))
file_list <- file.path(path_tmp, paste0("fungen_xqtl_files_", tis, ".txt"))
writeLines(files, file_list)
# Each parallel worker writes its own part file: workers sharing one stdout interleave
# lines (pilot 2026-11-21), so the parts are read back after all workers finish.
parts <- file.path(in_dir, "parts")
dir.create(parts, showWarnings = FALSE)
# bash with pipefail: under sh a truncated gzip failed zcat while awk exited 0, so a partial
# part passed as complete; a part is renamed into place only after its worker succeeded
# (code review 2026-12-05 GWAS-03).
run_parts <- function(awk_cmd, tag) {
  unlink(list.files(parts, pattern = paste0("\\.", tag, "(\\.part)?$"), full.names = TRUE))
  cmd <- sprintf("xargs -P %d -I{} bash -c %s < %s", CORES,
                 shQuote(sprintf("set -o pipefail; f=%s/$(basename {}).%s; zcat {} | %s > $f.part && mv $f.part $f",
                                 parts, tag, awk_cmd)), shQuote(file_list))
  if (system(cmd) != 0) stop("worker failed: ", tag)
  out <- list.files(parts, pattern = paste0("\\.", tag, "$"), full.names = TRUE)
  if (length(out) != length(files)) stop(tag, ": ", length(out), " part files for ", length(files), " inputs")
  out
}

# --- pass 1: min P per gene x entry over all files (parallel per file) --------
awk1 <- paste0("!/^#/ { k = $10 \"\\t\" $11; p = $5 + 0; n[k]++; ",
               "if (!(k in m) || p < m[k]) m[k] = p } ",
               "END { for (k in m) print k, m[k], n[k] }")
cat("Pass 1: min P per gene x entry ...\n")
p1 <- run_parts(sprintf("awk -F'\\t' -v OFS='\\t' %s", shQuote(awk1)), "p1")
e <- rbindlist(lapply(p1[file.size(p1) > 0], fread, header = FALSE, sep = "\t",
                      col.names = c("GENE", "target", "lowest_p", "n_rows")))
if (nrow(e) == 0) stop("pass 1 returned nothing for ", tis)
e <- e[, .(lowest_p = min(lowest_p), n_rows = sum(n_rows)), by = .(GENE, target)]

# one entry per gene (smallest P); audit over ALL entries, written before any filtering
setorder(e, GENE, lowest_p)
e[, n_entries := .N, by = GENE]
e[, chosen := seq_len(.N) == 1L, by = GENE]
e[, kept := chosen & lowest_p < P_EGENE]
e[, REGION := tis]
fwrite(e, file.path(path_audit, paste0(tis, "_all_tested.csv")))
keep <- e[kept == TRUE]
cat(sprintf("Genes tested: %d (%d entries) | eGenes kept: %d (P_EGENE = %g)\n",
            uniqueN(e$GENE), nrow(e), nrow(keep), P_EGENE))
if (nrow(keep) == 0) stop("No eGene for ", tis, " (unexpected)")
file_keep <- file.path(path_tmp, paste0("fungen_xqtl_keep_", tis, ".txt"))
writeLines(paste(keep$GENE, keep$target, sep = "\t"), file_keep)

# --- pass 2: all rows of the kept entries, needed fields only ----------------
awk2 <- paste0("NR == FNR { g[$1 \"\\t\" $2] = 1; next } ",
               "/^#/ { next } ",
               "(($10 \"\\t\" $11) in g) { rs = \"\"; n = \"\"; ",
               "if (match($18, /dbSNP_rsid=rs[0-9]+/)) rs = substr($18, RSTART + 11, RLENGTH - 11); ",
               "if (match($20, /num_samples=[0-9]+/)) n = substr($20, RSTART + 12, RLENGTH - 12); ",
               "print $10, $1, $3, rs, $8, $7, $16, $13, $14, $5, n }")
cat("Pass 2: rows of", nrow(keep), "eGenes ...\n")
p2 <- run_parts(sprintf("awk -F'\\t' -v OFS='\\t' %s %s -", shQuote(awk2), shQuote(file_keep)), "p2")
df <- rbindlist(lapply(p2[file.size(p2) > 0], fread, header = FALSE, sep = "\t", colClasses = "character",
            col.names = c("GENE", "CHR", "POS", "SNP", "EA", "NEA", "EA_FREQ", "BETA", "SE", "P", "N")))
if (nrow(df) == 0) stop("pass 2 returned no rows for ", tis)
cat("Rows after gene filter:", nrow(df), "\n")

df[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", CHR))), POS = as.integer(POS),
          EA_FREQ = as.numeric(EA_FREQ), BETA = as.numeric(BETA), SE = as.numeric(SE),
          P = as.numeric(P), N = as.integer(N))]
n_in <- nrow(df)
df <- df[!is.na(CHR) & !is.na(POS) & SNP != "" & !is.na(BETA) & !is.na(SE) & !is.na(P) & !is.na(N)]
cat(sprintf("Dropped %d rows without rsID or a parseable field\n", n_in - nrow(df)))
n_bad_se <- df[!is.finite(SE) | SE <= 0, .N]
if (n_bad_se > 0) {
  warning("Dropping ", n_bad_se, " rows with SE <= 0")
  df <- df[is.finite(SE) & SE > 0]
}
if (nrow(df) == 0) stop("No parseable autosomal rows for ", tis)
df[, `:=`(REGION = tis, ENSG_id = GENE)]

# --- liftover hg38 -> hg19 ---------------------------------------------------
chain_hg38_to_hg19 <- load_chain_hg38_to_hg19()
df <- lift_to_hg19(df, chain_hg38_to_hg19)
if (nrow(df) == 0) stop("Nothing lifted to hg19 for ", tis)

# Per-(gene, chr) lowest P and hg19 range, the manifest prep_eqtl_cis_loci.R reads
trait_summary <- df[, .(lowest_p = min(P, na.rm = TRUE), start = min(POS), end = max(POS),
                        ENSG_id = .SD[which.min(P), ENSG_id]), by = .(REGION, GENE, CHR)]
setorder(trait_summary, GENE, CHR)
fwrite(trait_summary, file.path(path_summary, paste0(tis, ".csv")))

# --- per-gene harmonize + write (reference split by chromosome, as singlebrain) ---
tis_dir <- file.path(path_clean, tis)
dir.create(tis_dir, recursive = TRUE, showWarnings = FALSE)
freq <- fread(path.expand("~/db/shared_data/ref_geno/1kg_v3/EUR.afreq"))
setnames(freq, c("#CHROM", "ID", "ALT_FREQS"), c("CHR", "SNP", "ALT_FREQ"), skip_absent = TRUE)
freq[, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]
freq_by_chr <- split(freq, freq$CHR)

setorder(df, GENE)
for (gene in unique(df$GENE)) {
  file_out <- file.path(tis_dir, paste0(gene, ".tsv.gz"))
  if (file.exists(file_out)) next
  df_gene <- df[GENE == gene, .(CHR, POS, SNP, EA, NEA, EA_FREQ, BETA, SE, P, N)]
  if (uniqueN(df_gene$CHR) != 1) df_gene <- df_gene[CHR == df_gene[which.min(P), CHR]]
  fs <- freq_by_chr[[as.character(df_gene$CHR[1])]]
  if (is.null(fs)) next
  rng <- range(df_gene$POS)
  freq_sub <- fs[POS >= rng[1] & POS <= rng[2]]
  if (nrow(freq_sub) == 0) next
  df_gene <- round_gwas_clean(harmonize_to_1kg(df_gene, freq_sub, impute_frq = FALSE))
  if (nrow(df_gene) == 0) next
  write_atomic(df_gene, file_out)
}

# --- fail-loud: assert outputs exist -----------------------------------------
produced <- list.files(tis_dir, pattern = "^ENSG.*\\.tsv\\.gz$")
if (length(produced) == 0) stop("No clean files written for ", tis)
message(sprintf("FunGen xQTL clean done: %s | eGenes=%d, gene files=%d", tis, nrow(keep), length(produced)))
