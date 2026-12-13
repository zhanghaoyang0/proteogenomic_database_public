#!/usr/bin/env Rscript
# Stage cis-eQTL loci for fine-mapping, restricted to COGNATE genes of tested proteins
# (cis pQTL-eQTL coloc: a protein's cis-pQTL vs the eQTL of its OWN gene). For each
# (tissue, ENSG) where ENSG encodes a tested protein, write a 1-lead .clumped
# (lead = top cis-eQTL SNP = min-P row of the clean file) so 01_finemapping.R can
# fine-map it over lead +-500kb -> susie_rds for coloc.susie (aligned by rsid).
#
# Serves the resources below, which share the cognate scope:
#   gtex       GTEx multi-tissue eQTL
#   sb         SingleBrain single-nucleus eQTL ("tissue" is a cell type)
#   metabrain  MetaBrain bulk brain eQTL
#   bpq        FunGen xQTL brain pQTL ("tissue" is cohort_region)
#
# Usage: prep_eqtl_cis_loci.R <gtex|sb|metabrain|bpq> <manifest_out>

suppressPackageStartupMessages({ library(data.table); library(parallel) })

args     <- commandArgs(trailingOnly = TRUE)
CHAIN    <- args[1]
MANIFEST <- args[2]

source(path.expand("code/lib/common.R"))
if (is.na(MANIFEST)) stop("usage: prep_eqtl_cis_loci.R <gtex|sb|metabrain|bpq> <manifest_out>")
COLOC    <- eqtl_chain(if (CHAIN == "metabrain") "mb" else CHAIN)
RESOURCE <- EQTL_RESOURCE[[COLOC]]
QTL_MANIFEST <- path.expand(sprintf("./info/%s/trait_lowest_p.csv", RESOURCE))
QTL_CLEAN <- file.path(GWAS_BASE, RESOURCE, "clean")
STAGE_DIR <- file.path(GWAS_BASE, RESOURCE, "finemapping/cis_clumped")
CORES     <- as.integer(Sys.getenv("PREP_CORES", "8"))
if (!file.exists(QTL_MANIFEST)) stop("missing input: ", QTL_MANIFEST)
source(path.expand("code/lib/gwas_functions.R"))
dir.create(STAGE_DIR, recursive = TRUE, showWarnings = FALSE)

prot <- coloc_protein_list()
cog  <- cognate_ensg(prot$exposure_id)
cat("tested proteins:", uniqueN(prot$exposure_id), "| cognate ENSGs:", length(cog), "\n")

gx <- fread(QTL_MANIFEST)
setnames(gx, c("REGION", "ENSG_id"), c("tissue", "ENSG"))
cand <- gx[GENE %in% cog]
setorder(cand, tissue, GENE, lowest_p)
cand <- unique(cand, by = c("tissue", "GENE"))
n_cand <- nrow(cand)
cand <- cand[lowest_p < P_EGENE_DEFAULT]
cat("eGene filter P <", P_EGENE_DEFAULT, ":", nrow(cand), "of", n_cand, "loci kept\n")
cat("candidate", RESOURCE, "(tissue,ENSG) cognate loci:", nrow(cand), "/", nrow(gx),
    "(deduplicated to one row per tissue+gene)\n")

qtl_path <- function(t, e) file.path(QTL_CLEAN, t, paste0(e, ".tsv.gz"))
res <- mclapply(seq_len(nrow(cand)), function(j) {
  t <- cand$tissue[j]; e <- cand$ENSG[j]
  cf <- qtl_path(t, e); if (!file.exists(cf)) return("")
  d  <- fread(cf, select = c("CHR", "POS", "SNP", "P"))
  if (!nrow(d)) return("")
  lead <- d[which.min(P)]
  out  <- file.path(STAGE_DIR, paste0(t, "_", e, ".clumped"))
  write_if_changed(data.table(CHR = lead$CHR, SNP = lead$SNP, BP = lead$POS, P = lead$P), out)
  out
}, mc.cores = CORES)
bad <- which(!vapply(res, function(x) is.character(x) && length(x) == 1L, logical(1)))
if (length(bad)) stop(length(bad), " candidates failed, e.g. ", cand$tissue[bad[1]], " ", cand$ENSG[bad[1]],
                      ": ", if (inherits(res[[bad[1]]], "try-error")) as.character(res[[bad[1]]]) else "no result")
man <- unlist(res); man <- man[nzchar(man)]
cat("candidates without a clean file:", sum(!file.exists(qtl_path(cand$tissue, cand$ENSG))), "/", nrow(cand), "\n")
if (nrow(cand) > 0 && !length(man)) stop("0 of ", nrow(cand), " candidates staged; check ", QTL_CLEAN)
writeLines(man, MANIFEST)
cat("staged", length(man), RESOURCE, "cognate loci ->", MANIFEST, "\n")
