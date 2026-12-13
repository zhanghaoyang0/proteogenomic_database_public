# Lead-variant dosages from a plink2 pfile, for the local (individual-level) scripts of more
# than one project (each project's lib/local_data.R sources this and passes its pfile and
# work dir). Needs data.table; plink2 on PATH. Reads and writes under ~/db/secure_data only.
#
#   source("code/lib/dosages.R")   # from the repo root
#   d <- signal_dosages(sig, "name", pfile = PFILE, work_dir = WORK_DIR, max_missing = 0.01)

source("code/lib/ids.R")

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
  hit <- hit[, if (.N == 1L) .(id = id), by = snp]
  if (nrow(hit)) {
    ids[hit$snp] <- hit$id
    message(sprintf("dosages: %d of %d SNPs found by position, not by rsID: %s", nrow(hit),
                    nrow(snps), paste(hit$snp, hit$id, sep = " = ", collapse = ", ")))
  }
  ids
}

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

signal_dosages <- function(sig, name, pfile, work_dir, max_missing) {
  snps <- unique(sig[, intersect(c("snp", "ea", "chr", "pos"), names(sig)), with = FALSE], by = "snp")
  dose <- export_dosages(snps, name, pfile = pfile, work_dir = work_dir, max_missing = max_missing)
  sig <- sig[snp %in% names(dose)]
  sig[snps, flip := ea != i.ea, on = "snp"]
  list(sig = sig, dose = dose)
}
