#!/usr/bin/env Rscript
# Clean SingleBrain single-nucleus cis-eQTL sumstats into the standard schema,
# one cell type per run (mirrors gtex_clean.R).
# Output: clean/{cell_type}/{ENSG}.tsv.gz, cols CHR POS SNP EA NEA EA_FREQ BETA SE P N (hg19).
#
# SingleBrain specifics:
#  - hg38 -> lifted to hg19 (same chain file as metabrain_clean.R / gtex_clean.R)
#  - variant_id is already an rsID -> SNP maps directly
#  - no allele frequency column -> imputed from 1kg EUR (harmonize impute_frq = TRUE)
#  - no per-SNP N -> constant n_donors from info/singlebrain/datasets.csv
#  - eGenes = shared min(Fixed_P) < P_EGENE_DEFAULT rule (see gwas_functions.R)
#  - BETA/SE/P come from the FIXED-effect meta (fixed_beta/fixed_sd/Fixed_P): the
#    random-effect meta reports only Z and P, and coloc/SuSiE need beta + se.
#
# Cell type chosen by CLI arg or SLURM_ARRAY_TASK_ID (1-based row of datasets.csv).
library(data.table)
library(GenomicRanges)
library(rtracklayer)

project_root <- "."
setwd(project_root)
source(file.path(project_root, "code/lib/gwas_functions.R"))

path_sb    <- path.expand("~/db/shared_data/gwas/singlebrain")
path_raw   <- file.path(path_sb, "raw")
path_clean <- file.path(path_sb, "clean")
dir.create(path_clean, recursive = TRUE, showWarnings = FALSE)
path_info_repo <- file.path(project_root, "info", "singlebrain")
path_summary   <- file.path(path_info_repo, "trait_lowest_p")
dir.create(path_summary, recursive = TRUE, showWarnings = FALSE)
path_audit     <- file.path(path_info_repo, "egene_audit")
dir.create(path_audit, recursive = TRUE, showWarnings = FALSE)
path_tmp <- file.path(project_root, "tmp/gwas")
dir.create(path_tmp, recursive = TRUE, showWarnings = FALSE)

manifest <- fread(file.path(path_info_repo, "datasets.csv"))

P_EGENE <- P_EGENE_DEFAULT

args <- commandArgs(trailingOnly = TRUE)
slurm_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", "")
if (length(args) >= 1 && nzchar(args[1])) {
  row <- manifest[cell_type == args[1]]
} else if (nzchar(slurm_id)) {
  row <- manifest[as.integer(slurm_id)]
} else {
  stop("Provide a cell_type as arg, or run under SLURM_ARRAY_TASK_ID")
}
if (nrow(row) != 1) stop("Could not resolve a single cell type from args/array id")
ct <- row$cell_type
n_donors <- as.integer(row$n_donors)
cat("Cell type:", ct, "|", row$label, "| n_donors:", n_donors, "\n")

file_top  <- file.path(path_raw, paste0(ct, "_eqtl_top_assoc.tsv.gz"))
file_full <- file.path(path_raw, paste0(ct, "_eqtl_full_assoc.tsv.gz"))
for (f in c(file_top, file_full)) if (!file.exists(f)) stop("Missing sumstats file: ", f)

freq <- fread(path.expand("~/db/shared_data/ref_geno/1kg_v3/EUR.afreq"))
chain_hg38_to_hg19 <- load_chain_hg38_to_hg19()

top <- fread(file_top, select = c("feature", "Fixed_P", "Random_P", "qval"))
cand <- top[qval < 0.05 | Random_P < 1e-3 | Fixed_P < 1e-3, unique(feature)]
cat(sprintf("Features tested: %d | candidates streamed: %d\n", nrow(top), length(cand)))
if (length(cand) == 0) stop("No candidate gene for ", ct, " (unexpected)")

fwrite(top, file.path(path_audit, paste0(ct, "_all_tested.csv")))

file_cand <- file.path(path_tmp, paste0("singlebrain_cand_", ct, ".txt"))
writeLines(cand, file_cand)

awk_prog <- paste0(
  "NR==FNR { g[$1]=1; next } ",
  "FNR==1 { for (i=1; i<=NF; i++) h[$i]=i; ",
  "print \"feature\",\"SNP\",\"CHR\",\"POS\",\"ref\",\"alt\",\"EA\",\"BETA\",\"SE\",\"P\"; next } ",
  "($h[\"feature\"] in g) && ($h[\"fixed_sd\"]+0) > 0 { ",
  "print $h[\"feature\"],$h[\"variant_id\"],$h[\"chr\"],$h[\"pos\"],",
  "$h[\"ref\"],$h[\"alt\"],$h[\"Allele\"],$h[\"fixed_beta\"],$h[\"fixed_sd\"],$h[\"Fixed_P\"] }")
cmd <- sprintf("gzip -cd %s | awk -F'\t' -v OFS='\t' %s %s -",
               shQuote(file_full), shQuote(awk_prog), shQuote(file_cand))
cat("Streaming full_assoc for", length(cand), "eGenes ...\n")
df <- fread(cmd = cmd, showProgress = FALSE)
if (nrow(df) == 0) stop("awk prefilter returned no rows for ", ct,
                        " -- check column names in ", file_full)
cat("Rows after gene prefilter:", nrow(df), "\n")

df[, `:=`(
  CHR  = suppressWarnings(as.integer(sub("^chr", "", CHR))),
  POS  = as.integer(POS),
  BETA = as.numeric(BETA),
  SE   = as.numeric(SE),
  P    = as.numeric(P),
  GENE = sub("\\..*$", "", feature),
  N    = n_donors
)]
df[, NEA := fifelse(EA == alt, ref, fifelse(EA == ref, alt, NA_character_))]
df[, ENSG_id := GENE]
df <- df[!is.na(CHR) & !is.na(POS) & !is.na(SNP) & SNP != "" &
         !is.na(EA) & !is.na(NEA) & !is.na(BETA) & !is.na(SE) & !is.na(P)]
n_bad_se <- df[!is.finite(SE) | SE <= 0, .N]
if (n_bad_se > 0) {
  warning("Dropping ", n_bad_se, " rows with SE <= 0 that the awk filter should have removed")
  df <- df[is.finite(SE) & SE > 0]
}
if (nrow(df) == 0) stop("No parseable autosomal rows for ", ct)

df[, REGION := ct]
gene_minp <- df[, .(lowest_p = min(P, na.rm = TRUE)), by = .(REGION, GENE)]
gene_minp[, kept := lowest_p < P_EGENE]
setorder(gene_minp, lowest_p)
fwrite(gene_minp, file.path(path_audit, paste0(ct, "_streamed.csv")))
genes_to_save <- gene_minp[kept == TRUE, GENE]
cat(sprintf("eGenes kept: %d of %d (P_EGENE = %g; dropped %d)\n",
            length(genes_to_save), nrow(gene_minp), P_EGENE,
            nrow(gene_minp) - length(genes_to_save)))
if (length(genes_to_save) == 0) stop("No signal gene for ", ct, " (unexpected)")
df <- df[GENE %in% genes_to_save]

df <- lift_to_hg19(df, chain_hg38_to_hg19)
if (nrow(df) == 0) stop("Nothing lifted to hg19 for ", ct)

trait_summary <- df[, .(
  lowest_p = min(P, na.rm = TRUE),
  start = min(POS), end = max(POS),
  ENSG_id = .SD[which.min(P), ENSG_id]
), by = .(REGION, GENE, CHR)]
setorder(trait_summary, GENE, CHR)
fwrite(trait_summary, file.path(path_summary, paste0(ct, ".csv")))

ct_dir <- file.path(path_clean, ct)
dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)

setnames(freq, c("#CHROM", "ID", "ALT_FREQS"), c("CHR", "SNP", "ALT_FREQ"), skip_absent = TRUE)
freq[, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]
freq_by_chr <- split(freq, freq$CHR)

setorder(df, GENE)
for (gene in unique(df$GENE)) {
  file_out <- file.path(ct_dir, paste0(gene, ".tsv.gz"))
  if (file.exists(file_out)) next
  df_gene <- df[GENE == gene, .(CHR, POS, SNP, EA, NEA, BETA, SE, P, N)]
  fs <- freq_by_chr[[as.character(df_gene$CHR[1])]]
  if (is.null(fs)) next
  rng <- range(df_gene$POS)
  freq_sub <- fs[POS >= rng[1] & POS <= rng[2]]
  if (nrow(freq_sub) == 0) next
  df_gene <- round_gwas_clean(harmonize_to_1kg(df_gene, freq_sub, impute_frq = TRUE))
  if (nrow(df_gene) == 0) next
  write_atomic(df_gene, file_out)
}

produced <- list.files(ct_dir, pattern = "^ENSG.*\\.tsv\\.gz$")
if (length(produced) == 0) stop("No clean files written for ", ct)
message(sprintf("SingleBrain clean done: %s | signal genes=%d, gene files=%d",
                ct, length(genes_to_save), length(produced)))
