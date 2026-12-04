# Lead-variant dosages from a plink2 pfile, for the local (individual-level) scripts of more
# than one project (each project's lib/local_data.R sources this and passes its pfile and
# work dir). Needs data.table; plink2 on PATH. Reads and writes under ~/db/secure_data only.
#
#   source("code/lib/dosages.R")   # from the repo root
#   d <- signal_dosages(sig, "name", pfile = PFILE, work_dir = WORK_DIR, max_missing = 0.01)

source("code/lib/ids.R")  # norm_iid

# Dosage of a counted allele per SNP, keyed by normalized IID, one column per SNP.
# `snps` is data.table(snp, ea) with one row per SNP; a caller that needs another
# allele for the same SNP flips it (2 - dosage). Files go to work_dir, never the repo.
# max_missing: the share of SNPs allowed to be absent from the export (the pfile was
# re-imputed after the GWAS, so a lead can be gone); they are listed and left out of
# the returned table. Above it, or at the default 0, a missing SNP stops the run.
export_dosages <- function(snps, name, pfile, work_dir, max_missing = 0) {
  plink2 <- Sys.which("plink2")
  if (plink2 == "") stop("plink2 not on PATH")
  if (anyDuplicated(snps$snp)) stop("export_dosages: one counted allele per SNP")
  if (!file.exists(paste0(pfile, ".pgen"))) stop("missing input: ", pfile, ".pgen")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  prefix <- file.path(work_dir, name)
  writeLines(snps$snp, paste0(prefix, ".snps"))
  fwrite(snps[, .(snp, ea)], paste0(prefix, ".allele"), sep = "\t", col.names = FALSE)
  rc <- system2(plink2, c("--pfile", pfile, "--extract", paste0(prefix, ".snps"),
                          "--export", "A", "--export-allele", paste0(prefix, ".allele"),
                          "--out", prefix), stdout = FALSE, stderr = FALSE)
  if (rc != 0 || !file.exists(paste0(prefix, ".raw")))
    stop("plink2 dosage export failed; see ", prefix, ".log")
  raw <- fread(paste0(prefix, ".raw"), colClasses = list(character = "IID"))
  want <- paste0(snps$snp, "_", snps$ea)
  miss <- setdiff(want, names(raw))
  if (length(miss) > max_missing * length(want))
    stop(length(miss), " SNPs missing from the dosage export (absent from the pfile or ",
         "counted allele differs), e.g. ", miss[1])
  if (length(miss)) message(sprintf("dosages: %d of %d SNPs missing from the export, left out: %s",
                                    length(miss), length(want), paste(miss, collapse = ", ")))
  keep <- want %in% names(raw)
  dose <- raw[, c("IID", want[keep]), with = FALSE]
  setnames(dose, want[keep], snps$snp[keep])
  dose[, IID := norm_iid(IID)]
  dose
}

# Lead dosages for a signal table (one row per signal, columns snp and ea): one counted
# allele per SNP, flip = TRUE where a signal's ea is the other allele (use 2 - dosage).
# Signals whose lead is missing from the export are dropped (export_dosages lists them).
# Returns list(sig, dose).
signal_dosages <- function(sig, name, pfile, work_dir, max_missing) {
  snps <- unique(sig[, .(snp, ea)], by = "snp")
  dose <- export_dosages(snps, name, pfile = pfile, work_dir = work_dir, max_missing = max_missing)
  sig <- sig[snp %in% names(dose)]
  sig[snps, flip := ea != i.ea, on = "snp"]
  list(sig = sig, dose = dose)
}
