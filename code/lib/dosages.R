# Lead-variant dosages from a plink2 pfile, for the local (individual-level) scripts of more
# than one project (each project's lib/local_data.R sources this and passes its pfile and
# work dir). Needs data.table; plink2 on PATH. Reads and writes under ~/db/secure_data only.
#
#   source("code/lib/dosages.R")   # from the repo root
#   d <- signal_dosages(sig, "name", pfile = PFILE, work_dir = WORK_DIR, max_missing = 0.01)

source("code/lib/ids.R")  # norm_iid

# The pfile ID of each requested SNP, named by the SNP. The pfile names most variants by
# rsID but some by position (chr:pos:ref:alt; 564,207 of 7.69M variants in the BF2 GWAS of
# the 2026-12-05 rebuild, 211k of them A/T or C/G), while the GWAS clean step names every
# variant it can by rsID, so such a lead was "missing from the export" (handoff r060: two
# BF2 C/G leads). When `snps` carries chr and pos, an rsID that is not a pfile ID is looked
# up at its position: the one variant there with `ea` as an allele.
pfile_ids <- function(snps, pfile) {
  ids <- setNames(snps$snp, snps$snp)
  if (!all(c("chr", "pos") %in% names(snps))) return(ids)
  pvar <- paste0(pfile, ".pvar")
  if (!file.exists(pvar)) stop("missing input: ", pvar)
  pv <- fread(pvar, skip = "#CHROM", select = 1:5, col.names = c("chr", "pos", "id", "ref", "alt"),
              colClasses = list(character = c(1L, 3L, 4L, 5L)), showProgress = FALSE)
  absent <- snps[!snp %in% pv$id, .(snp, ea, chr = sub("^chr", "", as.character(chr)),
                                    pos = as.integer(pos))]
  if (!nrow(absent)) return(ids)
  pv[, chr := sub("^chr", "", chr)]
  hit <- pv[absent, on = c("chr", "pos"), nomatch = NULL,
            .(snp = i.snp, id = x.id, ok = i.ea == x.ref | i.ea == x.alt)][ok == TRUE]
  hit <- hit[, if (.N == 1L) .(id = id), by = snp]   # one candidate only
  if (nrow(hit)) {
    ids[hit$snp] <- hit$id
    message(sprintf("dosages: %d of %d SNPs found by position, not by rsID: %s", nrow(hit),
                    nrow(snps), paste(hit$snp, hit$id, sep = " = ", collapse = ", ")))
  }
  ids
}

# Dosage of a counted allele per SNP, keyed by normalized IID, one column per SNP.
# `snps` is data.table(snp, ea[, chr, pos]) with one row per SNP (chr and pos let
# pfile_ids() find a lead the pfile names by position); a caller that needs another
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
  ids <- unname(pfile_ids(snps, pfile)[snps$snp])
  writeLines(ids, paste0(prefix, ".snps"))
  fwrite(data.table(ids, snps$ea), paste0(prefix, ".allele"), sep = "\t", col.names = FALSE)
  rc <- system2(plink2, c("--pfile", pfile, "--extract", paste0(prefix, ".snps"),
                          "--export", "A", "--export-allele", paste0(prefix, ".allele"),
                          "--out", prefix), stdout = FALSE, stderr = FALSE)
  if (rc != 0 || !file.exists(paste0(prefix, ".raw")))
    stop("plink2 dosage export failed; see ", prefix, ".log")
  raw <- fread(paste0(prefix, ".raw"), colClasses = list(character = "IID"))
  want <- paste0(ids, "_", snps$ea)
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

# Lead dosages for a signal table (one row per signal, columns snp and ea, and chr and pos
# where the table has them): one counted
# allele per SNP, flip = TRUE where a signal's ea is the other allele (use 2 - dosage).
# Signals whose lead is missing from the export are dropped (export_dosages lists them).
# Returns list(sig, dose).
signal_dosages <- function(sig, name, pfile, work_dir, max_missing) {
  snps <- unique(sig[, intersect(c("snp", "ea", "chr", "pos"), names(sig)), with = FALSE], by = "snp")
  dose <- export_dosages(snps, name, pfile = pfile, work_dir = work_dir, max_missing = max_missing)
  sig <- sig[snp %in% names(dose)]
  sig[snps, flip := ea != i.ea, on = "snp"]
  list(sig = sig, dose = dose)
}
