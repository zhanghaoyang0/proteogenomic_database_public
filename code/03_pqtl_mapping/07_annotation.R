#!/usr/bin/env Rscript
# Annotate GWAS signals with VEP consequence info.
# Signal set = clump lead SNPs UNION finemap credible-set (CS) SNPs.
#
# Role columns (per SNP, per trait):
#   is_clump_lead  TRUE if the SNP is a clumped lead SNP for the trait.
#   is_cs_lead     TRUE if the SNP is the top-PIP lead of its credible set.
#   cs_id / pip    credible-set id and PIP (NA when not in any CS).
#   => a "cs_member" is any row with cs_id present and is_cs_lead == FALSE.
#
# Section 1: parse clumped files -> per-trait summary + clump lead sets.
# Section 2: build unified SNP table (clump leads U finemap CS SNPs) -> VCF for VEP.
# Section 3: VEP (07_annotation_vep.sh), run between Section 2 and 4.
# Section 4: read VEP output, fill is_cis, write final tables.
#
# Env vars:
#   GWAS  = bf1 | bf2 | finngen | other   (default: bf2)
#   TYPE  = protein | olink | pheno | ""  (default: protein; "" = flat clump/finemap dirs)
#
# NOTE: this step now depends on finemap output -> run it AFTER finemapping.
# If finemap files are absent (e.g. pheno), it falls back to clump leads only.

library(data.table)
options(width = 200)

GWAS     <- Sys.getenv("GWAS",  unset = "bf2")
TYPE     <- Sys.getenv("TYPE",  unset = "protein")
source(path.expand("code/lib/common.R"))
wb_info_dir  <- file.path(REPO_ROOT, "info")
BASE_DIR <- GWAS_BASE
PVAL_THR <- "5e-8"

gwas_dir <- file.path(BASE_DIR, GWAS)
type_dir <- if (TYPE == "olink") "protein" else TYPE

if (nchar(type_dir) > 0) {
  clump_base  <- file.path(gwas_dir, "clump", type_dir)
  finemap_dir <- file.path(gwas_dir, "finemapping", type_dir)
  anno_dir    <- file.path(gwas_dir, "annotation", type_dir)
} else {
  clump_base  <- file.path(gwas_dir, "clump")
  finemap_dir <- file.path(gwas_dir, "finemapping")
  anno_dir    <- file.path(gwas_dir, "annotation")
}
clump_out_dir   <- file.path(clump_base, CLUMP_SUBDIR)
clump_input_dir <- file.path(clump_base, sprintf("input_%sPthres", PVAL_THR))
info_dir        <- file.path(gwas_dir, "info")
dir.create(anno_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(info_dir,  recursive = TRUE, showWarnings = FALSE)

out_vcf <- file.path(anno_dir, "leadsnp_for_vep.vcf")
vep_out <- file.path(anno_dir, "leadsnp_vep_anno.txt")

message(sprintf("GWAS=%s  TYPE=%s", GWAS, TYPE))
message("Clump output: ", clump_out_dir)
message("Finemap dir:  ", finemap_dir)
message("Anno dir:     ", anno_dir)

use_protein_info <- (type_dir == "protein")
if (use_protein_info) {
  cis_coords_path <- file.path(wb_info_dir, "bf_protein/ensg/assay_ensg.csv")
  if (!file.exists(cis_coords_path)) stop("Missing ", cis_coords_path)
  cis_tbl <- fread(cis_coords_path)[, .(cohort, protein_assay, gene, gene_chr, gene_start, gene_end)]
}

clumped_files <- list.files(clump_out_dir, pattern = "\\.clumped$", full.names = TRUE)
if (!length(clumped_files)) stop("No .clumped files under ", clump_out_dir)
traits <- sub("\\.clumped$", "", basename(clumped_files))

summary_list <- vector("list", length(clumped_files))
clump_leads  <- vector("list", length(clumped_files))
names(clump_leads) <- traits
for (i in seq_along(clumped_files)) {
  trait <- traits[i]
  clump <- setDT(read.table(clumped_files[i], header = TRUE))
  clump_leads[[trait]] <- clump$SNP
  input_f <- file.path(clump_input_dir, paste0(trait, ".tsv"))
  if (!file.exists(input_f)) stop("clump input missing for ", trait, ": ", input_f)
  n_sig <- nrow(fread(input_f, sep = "\t"))
  summary_list[[i]] <- data.table(trait = trait, n_sig_signal = n_sig, n_lead = nrow(clump))
}
summary <- rbindlist(summary_list)[order(-n_lead)]

if (use_protein_info) {
  setnames(summary, "trait", "protein_assay")
  summary[, `:=`(cohort = sub("__.*$", "", protein_assay),
                 protein_assay_raw = sub("^bf[12]__", "", protein_assay))]
  n_before <- nrow(summary)
  summary <- merge(summary, cis_tbl, by.x = c("cohort", "protein_assay_raw"),
                   by.y = c("cohort", "protein_assay"), all.x = TRUE)
  if (nrow(summary) != n_before) stop("cis_tbl join changed the summary row count")
  summary[, c("cohort", "protein_assay_raw") := NULL]
  message("Proteins with no coords: ", nrow(summary[is.na(gene_chr)]), " / ", nrow(summary))
}

build_trait_snps <- function(trait) {
  leads   <- clump_leads[[trait]]
  fm_file <- file.path(finemap_dir, paste0(trait, ".finemapped.tsv.gz"))

  fm_rows <- NULL
  if (file.exists(fm_file)) {
    fm <- fread(fm_file)
    if (nrow(fm)) {
      fm_rows <- fm[, .(trait,
                        SNP = snp, CHR = as.character(chr), POS = pos,
                        EA = ea, NEA = nea,
                        cs_id = cs_id, cs_purity = cs_purity, pip = pip,
                        is_cis = as.logical(is_cis),
                        is_cs_lead = (snp == lead_snp))]
    }
  }

  have    <- if (!is.null(fm_rows)) unique(fm_rows$SNP) else character(0)
  missing <- setdiff(leads, have)
  extra   <- NULL
  if (length(missing)) {
    input_f <- file.path(clump_input_dir, paste0(trait, ".tsv"))
    if (!file.exists(input_f)) stop("clump input missing for ", trait, ": ", input_f)
    pv    <- fread(input_f, sep = "\t")
    extra <- pv[SNP %in% missing,
                .(trait, SNP, CHR = as.character(CHR), POS, EA, NEA,
                  cs_id = NA_integer_, cs_purity = NA_real_, pip = NA_real_,
                  is_cis = NA, is_cs_lead = FALSE)]
  }

  out <- rbindlist(list(fm_rows, extra), use.names = TRUE, fill = TRUE)
  if (nrow(out)) out[, is_clump_lead := SNP %in% leads]
  out
}

snp_dt <- rbindlist(lapply(traits, build_trait_snps), use.names = TRUE, fill = TRUE)
if (!nrow(snp_dt)) stop("No SNPs to annotate (empty clump + finemap).")
message(sprintf("Unified SNPs: %d rows | clump_lead=%d  cs_lead=%d  cs_member=%d",
                nrow(snp_dt), sum(snp_dt$is_clump_lead),
                sum(snp_dt$is_cs_lead, na.rm = TRUE),
                sum(!is.na(snp_dt$cs_id) & !snp_dt$is_cs_lead)))

vcf_dt <- unique(snp_dt[, .(CHR, POS, SNP, NEA, EA)])
vcf_dt[, chr_num := suppressWarnings(as.integer(CHR))]
vcf_dt[is.na(chr_num), chr_num := ifelse(CHR %in% c("X", "x"), 99L, 98L)]
setorder(vcf_dt, chr_num, POS)
vcf_dt[, chr_num := NULL]

vcf_body  <- vcf_dt[, paste(CHR, POS, SNP, NEA, EA, ".", ".", ".", sep = "\t")]
vcf_lines <- c("##fileformat=VCFv4.2",
               "##source=07_annotation.R",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
               vcf_body)

vcf_unchanged <- file.exists(out_vcf) && identical(readLines(out_vcf, warn = FALSE), vcf_lines)
if (vcf_unchanged) {
  message("VCF unchanged (", nrow(vcf_dt), " variants): ", out_vcf)
} else {
  writeLines(vcf_lines, out_vcf)
  message("Wrote ", nrow(vcf_dt), " unique variants to ", out_vcf)
  if (file.exists(vep_out)) {
    file.remove(vep_out)
    message("Removed stale VEP output (VCF changed): ", vep_out)
  }
}
message("Now run VEP (07_annotation_vep.sh), then re-run this script for Section 4.")

if (!file.exists(vep_out)) {
  if (Sys.getenv("REQUIRE_VEP") == "1") stop("VEP output not found after the VEP step: ", vep_out)
  message("VEP output not found: ", vep_out, " — skipping Section 4.")
  quit(save = "no")
}

lines      <- readLines(vep_out, warn = FALSE)
header     <- sub("^#", "", tail(lines[grepl("^#[^#]", lines)], 1))
data_lines <- lines[!is.na(lines) & !grepl("^#", lines) & nzchar(lines)]
if (!length(header)) stop("Missing VEP header in ", vep_out)
vep_cols <- strsplit(header, "\t", fixed = TRUE)[[1]]
if (length(data_lines)) {
  vep_dt <- fread(text = paste(data_lines, collapse = "\n"),
                  header = FALSE, col.names = vep_cols)
  vep_dt <- unique(vep_dt)
} else {
  vep_dt <- as.data.table(setNames(rep(list(character()), length(vep_cols)), vep_cols))
}

get_extra <- function(x, key) {
  val <- sub(sprintf(".*(?:^|;)%s=([^;]*).*", key), "\\1", x, perl = TRUE)
  val[val == x] <- NA_character_
  val
}
if ("Extra" %in% names(vep_dt) && nrow(vep_dt)) {
  vep_dt[, SYMBOL := get_extra(Extra, "SYMBOL")]
  vep_dt[, NEAREST := get_extra(Extra, "NEAREST")]
}

if (use_protein_info) {
  pq <- fread(file.path(wb_info_dir, "bf_protein/clump_lead_pqtl.csv.gz"),
              select = c("cohort", "protein_assay", "SNP", "is_cis"))
  pq <- pq[, .(trait = paste0(cohort, "__", protein_assay), SNP, is_cis_pq = is_cis)]
  if (anyDuplicated(pq, by = c("trait", "SNP"))) stop("clump_lead_pqtl.csv.gz has duplicate (trait, SNP)")
}
if (use_protein_info && any(is.na(snp_dt$is_cis))) {
  need <- snp_dt[is.na(is_cis), .(trait, SNP)]
  miss <- need[!pq, on = c("trait", "SNP")]
  if (nrow(miss)) stop(nrow(miss), " clump leads are not in clump_lead_pqtl.csv.gz, e.g. ",
                       miss$trait[1], " ", miss$SNP[1], " -- rerun clump/06_collect_pqtl.R")
  snp_dt[pq, on = c("trait", "SNP"), is_cis := fifelse(is.na(is_cis), i.is_cis_pq, is_cis)]
}

sig_counts <- snp_dt[, .(n_cs          = uniqueN(cs_id[!is.na(cs_id)]),
                         n_finemap_snp = uniqueN(SNP[!is.na(cs_id)])), by = trait]
if (use_protein_info) {
  leads <- unique(snp_dt[is_clump_lead == TRUE, .(trait, SNP)])
  leads <- pq[leads, on = c("trait", "SNP")]
  if (anyNA(leads$is_cis_pq)) stop(sum(is.na(leads$is_cis_pq)), " clump leads have no cis/trans flag in ",
                                   "clump_lead_pqtl.csv.gz -- rerun clump/06_collect_pqtl.R")
  lead_cis <- leads[, .(n_lead_cis = sum(is_cis_pq), n_lead_trans = sum(!is_cis_pq)), by = trait]
  sig_counts <- merge(sig_counts, lead_cis, by = "trait", all = TRUE)
  message("Lead cis: ", sum(lead_cis$n_lead_cis), "  trans: ", sum(lead_cis$n_lead_trans))
}
by_col  <- if (use_protein_info) "protein_assay" else "trait"
summary <- merge(summary, sig_counts, by.x = by_col, by.y = "trait", all.x = TRUE)
cnt_cols <- intersect(c("n_cs", "n_finemap_snp", "n_lead_cis", "n_lead_trans"), names(summary))
summary[, (cnt_cols) := lapply(.SD, function(x) { x[is.na(x)] <- 0L; x }), .SDcols = cnt_cols]

if (use_protein_info) {
  qc_dir <- file.path(gwas_dir, "clean", paste0(type_dir, "_qc"))
  qc_files <- list.files(qc_dir, pattern = "\\.qc\\.tsv$", full.names = TRUE)
  if (!length(qc_files)) {
    message("No per-assay QC files in ", qc_dir,
            " -- summary will carry no lambda_gc/n_variants/n_median columns")
  } else {
    qc_dt <- rbindlist(lapply(qc_files, function(f)
                         fread(f, colClasses = c(trait = "character"))[, trait := sub("\\.qc\\.tsv$", "", basename(f))]),
                       fill = TRUE)[, .(trait, n_variants, n_median, lambda_gc)]
    if (anyDuplicated(qc_dt$trait)) stop("duplicate traits in ", qc_dir)
    summary <- merge(summary, qc_dt, by.x = by_col, by.y = "trait", all.x = TRUE)
    message("Merged QC diagnostics for ", sum(!is.na(summary$lambda_gc)), "/",
            nrow(summary), " traits from ", length(qc_files), " QC files")
  }
} else if (type_dir == "pheno") {
  h2_file <- file.path(wb_info_dir, "h2", sprintf("%s_h2_%s.tsv", GWAS, type_dir))
  if (!file.exists(h2_file)) stop("No LDSC h2 table at ", h2_file,
                                  " -- finish 05_ldsc_h2.sh before annotation")
  h2_dt <- fread(h2_file, colClasses = c(trait = "character"))
  if (anyDuplicated(h2_dt$trait)) stop("Duplicate traits in ", h2_file)
  missing_h2 <- setdiff(traits, h2_dt$trait)
  if (length(missing_h2))
    stop(length(missing_h2), " annotated traits are missing from ", h2_file,
         ", e.g. ", missing_h2[1], " -- finish and recollect 05_ldsc_h2.sh")
  clean_trait_dir <- file.path(gwas_dir, "clean", type_dir)
  clean_files <- file.path(clean_trait_dir, paste0(traits, ".tsv.gz"))
  if (any(!file.exists(clean_files)))
    stop(sum(!file.exists(clean_files)), " clean GWAS files are missing for annotation traits")
  if (any(file.mtime(clean_files) > file.mtime(h2_file)))
    stop(sum(file.mtime(clean_files) > file.mtime(h2_file)),
         " clean GWAS files are newer than ", h2_file,
         " -- rerun LDSC before annotation")
  h2_dt <- h2_dt[, .(trait, lambda_gc, h2, h2_se)]
  summary <- merge(summary, h2_dt, by.x = by_col, by.y = "trait", all.x = TRUE)
} else {
  message("No LDSC h2 for ", GWAS, " -- summary will carry no h2 columns")
}

fwrite(summary, file.path(anno_dir, "summary.tsv"), sep = "\t")
message("Wrote summary.tsv (", nrow(summary), " traits)")

vep_dt_uniq <- unique(vep_dt, by = "Uploaded_variation")
message("VEP rows: ", nrow(vep_dt), " -> unique SNPs: ", nrow(vep_dt_uniq))
snp_anno <- cbind(snp_dt, vep_dt_uniq[match(snp_dt$SNP, vep_dt_uniq$Uploaded_variation),
                                      !"Uploaded_variation"])
stopifnot(nrow(snp_anno) == nrow(snp_dt))
setDT(snp_anno)
n_unannot <- uniqueN(snp_anno[is.na(Location), SNP])
if (n_unannot) stop(n_unannot, " variants have no VEP row; delete ", vep_out, " and rerun VEP")

clean_dir <- if (nchar(type_dir) > 0) file.path(gwas_dir, "clean", type_dir) else file.path(gwas_dir, "clean")
want_by_trait <- split(snp_anno$SNP, snp_anno$trait)
trait_maf <- function(tr) {
  f <- file.path(clean_dir, paste0(tr, ".tsv.gz"))
  if (!file.exists(f)) stop("clean sumstats missing for ", tr, ": ", f)
  d <- fread(f, select = c("SNP", "EA_FREQ"), nThread = 1L)
  d <- d[SNP %chin% want_by_trait[[tr]]]
  if (anyDuplicated(d$SNP)) stop("duplicate SNP ids in ", f)
  d[, .(trait = tr, SNP, MAF = pmin(EA_FREQ, 1 - EA_FREQ))]
}
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
maf_parts <- parallel::mclapply(names(want_by_trait), trait_maf, mc.cores = n_cores)
bad <- which(vapply(maf_parts, function(x) !is.data.table(x), logical(1L)))
if (length(bad)) stop("MAF read failed for ", names(want_by_trait)[bad[1L]], ": ", maf_parts[[bad[1L]]])
maf_dt <- rbindlist(maf_parts)
n_before <- nrow(snp_anno)
snp_anno[maf_dt, on = c("trait", "SNP"), MAF := i.MAF]
stopifnot(nrow(snp_anno) == n_before)
n_absent <- nrow(snp_anno[!maf_dt, on = c("trait", "SNP")])
if (n_absent) stop(n_absent, " (trait, SNP) rows not found in their clean sumstats")
message(sprintf("MAF: %d rows from %d clean files; %d with EA_FREQ missing in the sumstats",
                nrow(snp_anno), length(want_by_trait), sum(is.na(snp_anno$MAF))))

fwrite(snp_anno, file.path(anno_dir, "variant_annotation.tsv.gz"), sep = "\t", na = "NA", compress = "gzip")
message("Wrote variant_annotation.tsv.gz (", nrow(snp_anno), " rows)")
file.remove(c(out_vcf, vep_out))
message("Deleted temporary VEP files.")
message("07_annotation.R Section 4 done.")
