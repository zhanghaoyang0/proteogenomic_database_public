#!/usr/bin/env Rscript
# Cross-fluid effects of each trans-pQTL hotspot's representative variant on every protein
# assayed in both fluids, significant or not (exploratory; 14b draws them). The question:
# does a hotspot act on many proteins in CSF only, in plasma only, in both, or oppositely?
#
# - Hotspots and representative variants are 01b's (is_hotspot, lead_snp), unchanged.
# - Proteins: the 00 allowlist (one assay per protein per fluid), proteins in both fluids.
#   A protein whose cis window holds the variant is dropped: that effect is cis, not trans.
# - Effects: BF2 GWAS summary statistics, each fluid's own GWAS sample (not paired), on the
#   INT scale, harmonized to one effect allele per variant.
#
# Usage (repo root): sbatch code/09_statistical_analysis/14a_trans_hotspot_effects.sbatch
#   PGD_OUT_DIR=tmp/proteogenomic_database writes there instead of output/ (test runs).

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/common.R")   # GWAS_BASE

IN_DIR  <- "output"
OUT_DIR <- Sys.getenv("PGD_OUT_DIR", IN_DIR)
SUMS    <- file.path(GWAS_BASE, "bf2/clean/protein")
ANNOT   <- "info/bf_protein/assay_annot.csv"
NC      <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
OUT     <- file.path(OUT_DIR, "14a_trans_hotspot_effects.csv.gz")

for (f in c(file.path(IN_DIR, c("01b_hotspot_loci.csv", "00_kept_assays.csv")), ANNOT))
  if (!file.exists(f)) stop("missing input: ", f)
if (!dir.exists(SUMS)) stop("missing summary statistics directory: ", SUMS)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- hotspots ---------------------------------------------------------------------
hs <- fread(file.path(IN_DIR, "01b_hotspot_loci.csv"))[is_hotspot == TRUE, .(
  regulator, lead_snp, chr, pos = lead_pos, hotspot_fluid, n_csf, n_plasma,
  target_genes_csf, target_genes_plasma)]
if (nrow(hs) == 0) stop("no hotspots in 01b_hotspot_loci.csv")
if (anyDuplicated(hs[, .(chr, pos)])) stop("two hotspots share a representative position")
message("hotspots: ", nrow(hs), " (", paste(hs$regulator, collapse = ", "), ")")

# ---- proteins assayed in both fluids --------------------------------------------------
kept <- fread(file.path(IN_DIR, "00_kept_assays.csv"))[cohort == "bf2" & fluid %in% c("CSF", "Plasma")]
both <- intersect(kept[fluid == "CSF", ensembl_gene_id], kept[fluid == "Plasma", ensembl_gene_id])
pr <- kept[ensembl_gene_id %in% both, .(ensembl_gene_id, gene, fluid, protein_assay)]
if (pr[, .N, by = .(ensembl_gene_id, fluid)][, any(N != 1)]) stop("more than one assay per protein and fluid")

annot <- unique(fread(ANNOT)[cohort == "bf2", .(protein_assay, gene_chr, cis_start, cis_end)])
if (anyDuplicated(annot$protein_assay)) stop("assay_annot.csv: more than one cis window per bf2 assay")
n0 <- nrow(pr)
pr <- merge(pr, annot, by = "protein_assay", all.x = TRUE)
if (nrow(pr) != n0) stop("cis-window merge changed the row count")
if (pr[, anyNA(cis_start)]) stop("no cis window for: ", paste(pr[is.na(cis_start), protein_assay], collapse = ", "))
message("proteins assayed in both fluids: ", length(both))

# ---- look up the representative variants in every summary-statistics file ------------
keyfile <- tempfile(fileext = ".txt")
writeLines(hs[, paste(chr, pos, sep = "\t")], keyfile)
COLS <- c("CHR", "POS", "SNP", "EA", "NEA", "EA_FREQ", "BETA", "SE", "P", "N")
read_one <- function(assay) {
  f <- file.path(SUMS, sprintf("bf2__%s.tsv.gz", assay))
  if (!file.exists(f)) stop("missing summary statistics: ", f)
  # pipefail, so a truncated gzip fails here instead of returning the rows read so far
  sh <- sprintf("set -o pipefail; zcat %s | awk -F'\\t' 'NR==FNR {k[$0]; next} FNR==1 || (($1 FS $2) in k)' %s -",
                shQuote(f), shQuote(keyfile))
  d <- fread(cmd = paste("bash -c", shQuote(sh)), sep = "\t", colClasses = list(character = c("SNP", "EA", "NEA")))
  if (!identical(names(d), COLS)) stop("unexpected columns in ", f, ": ", paste(names(d), collapse = ","))
  d[, protein_assay := assay]
}
assays <- unique(pr$protein_assay)
res <- parallel::mclapply(assays, function(a) tryCatch(read_one(a), error = function(e) conditionMessage(e)),
                          mc.cores = NC)
bad <- !vapply(res, is.data.table, TRUE)
if (any(bad)) stop("lookup failed for ", sum(bad), " assays; first: ", res[bad][[1]])
ss <- rbindlist(res)
message("assay files read: ", length(assays), "; rows: ", nrow(ss))

# one variant id per position (a multi-allelic site would need the allele to choose)
ids <- unique(ss[, .(CHR, POS, SNP)])
if (anyDuplicated(ids[, .(CHR, POS)])) stop("more than one variant at a hotspot position: ",
  paste(ids[duplicated(ids[, .(CHR, POS)]) | duplicated(ids[, .(CHR, POS)], fromLast = TRUE), SNP], collapse = ", "))
miss <- CJ(protein_assay = assays, k = hs[, paste(chr, pos)])[!ss[, .(protein_assay, k = paste(CHR, POS))], on = .(protein_assay, k)]
if (nrow(miss) > 0) stop(nrow(miss), " assay x hotspot pairs absent from the summary statistics; first: ",
                         miss$protein_assay[1], " at ", miss$k[1])

# harmonize to the effect allele most files use for that variant
ref <- ss[, .N, by = .(CHR, POS, EA, NEA)][order(-N)][, .SD[1], by = .(CHR, POS)][, .(CHR, POS, ea = EA, nea = NEA)]
ss <- merge(ss, ref, by = c("CHR", "POS"))
flip <- ss$EA == ss$nea & ss$NEA == ss$ea
if (any(!(flip | (ss$EA == ss$ea & ss$NEA == ss$nea)))) stop("alleles differ between files at a hotspot variant")
ss[flip, `:=`(BETA = -BETA, EA_FREQ = 1 - EA_FREQ)]
message("rows flipped to the common effect allele: ", sum(flip))

# ---- one row per hotspot x protein ----------------------------------------------------
ss <- merge(ss[, .(chr = CHR, pos = POS, snp_id = SNP, ea, nea, protein_assay, beta = BETA, se = SE,
                   p = P, gwas_n = N, eaf = EA_FREQ)],
            pr[, .(protein_assay, ensembl_gene_id, gene, fluid, gene_chr, cis_start, cis_end)], by = "protein_assay")
is_cis <- ss[, gene_chr == chr & pos >= cis_start & pos <= cis_end]
cis_prot <- unique(ss[is_cis, .(chr, pos, ensembl_gene_id)])
message("proteins dropped as cis to a hotspot variant: ",
        if (any(is_cis)) paste(unique(ss[is_cis, paste0(gene, " (", chr, ":", pos, ")")]), collapse = ", ") else "none")
ss <- ss[!cis_prot, on = .(chr, pos, ensembl_gene_id)]

w <- dcast(ss, chr + pos + snp_id + ea + nea + ensembl_gene_id ~ fluid,
           value.var = c("gene", "protein_assay", "beta", "se", "p", "gwas_n", "eaf"))
setnames(w, tolower(names(w)))
w[, gene := gene_csf][, c("gene_csf", "gene_plasma") := NULL]
n1 <- nrow(w)
w <- merge(hs, w, by = c("chr", "pos"))
if (nrow(w) != n1) stop("hotspot merge changed the row count")
in_list <- function(g, lst) unname(mapply(function(x, l) x %in% strsplit(l, ";", fixed = TRUE)[[1]], g, lst))
w[, `:=`(target_csf = in_list(gene, target_genes_csf), target_plasma = in_list(gene, target_genes_plasma))]
w[, c("target_genes_csf", "target_genes_plasma") := NULL]
setcolorder(w, c("regulator", "lead_snp", "snp_id", "chr", "pos", "ea", "nea", "hotspot_fluid", "n_csf", "n_plasma",
                 "ensembl_gene_id", "gene", "target_csf", "target_plasma"))
setorder(w, regulator, gene)
if (w[, anyNA(beta_csf) || anyNA(beta_plasma)]) stop("missing effect after the reshape")

fwrite(w, OUT)
if (!file.exists(OUT)) stop("not written: ", OUT)
print(w[, .(proteins = .N, targets_csf = sum(target_csf), targets_plasma = sum(target_plasma)), by = regulator])
message("Saved: ", OUT, " (", nrow(w), " hotspot x protein rows)")
