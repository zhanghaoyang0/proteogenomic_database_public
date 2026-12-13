# Trait sets of the MR arms, crossed by 01_pair.R. One builder per set, so a set used
# as the exposure of one arm and the outcome of another (BF2 metabolites: exposure of
# metabolite2disease, outcome of protein2metabolite) is the same set in both.
#
# Each returns one row per trait with columns source, id, name, category, n_lead_snp, N;
# as_side() prefixes them with exposure_ / outcome_ for the pair table.
# Needs functions_db.R (GWAS_BASE, CLUMP_SUBDIR, clump_has_lead, msg) and ../lib/mhc.R.

PAIR_COLS <- c("source", "id", "name", "category", "n_lead_snp", "N")

as_side <- function(d, side) setnames(copy(d), PAIR_COLS, paste0(side, "_", PAIR_COLS))[]

# BF2 proteins with >= 1 cis clump lead outside the MHC (cis = the assay's gene +/- 500 kb,
# code/lib/cis_windows.R); a protein whose gene lies in the MHC is not a trait here.
bf2_protein_traits <- function(ti) {
  clump_dir <- file.path(GWAS_BASE, "bf2/clump/protein", CLUMP_SUBDIR)
  assert_clump_dirs(clump_dir)
  source(file.path(REPO_ROOT, "code/lib/cis_windows.R"))
  cis_win <- read_cis_windows(REPO_ROOT)
  cis_win <- cis_win[!mhc_cis_window(chr, cis_start, cis_end)]
  files <- list.files(clump_dir, pattern = "\\.clumped$", full.names = TRUE)
  ids   <- sub("\\.clumped$", "", basename(files))
  keep <- vapply(seq_along(files), function(j) {
    if (file.size(files[j]) == 0) return(FALSE)
    cl <- tryCatch(fread(files[j], select = c("CHR", "BP")),
                   error = function(e) stop("cannot read ", files[j], ": ", conditionMessage(e)))
    if (!nrow(cl)) return(FALSE)
    pa <- sub("^bf[12]__", "", ids[j])
    any(!mhc_variant(cl$CHR, cl$BP) & in_cis_window(rep(pa, nrow(cl)), cl$CHR, cl$BP, cis_win))
  }, logical(1L))
  msg("protein with >= 1 cis clump lead (bf2): ", sum(keep))
  is_bf_protein <- ti$source %in% c("BioFINDER1", "BioFINDER2") &
                   ti$category %in% c("Protein CSF", "Protein plasma")
  ti[is_bf_protein & trait_id %in% ids[keep],
     .(source, id = trait_id, name = trait_name, category, n_lead_snp, N)]
}

# BF2 CSF metabolites with >= 1 clump lead outside the MHC (a metabolite has no cis gene,
# so every such lead is an instrument). Name from metabolite_annot.csv, N = median N of
# the clean GWAS (clean/metabolite_qc).
bf2_metabolite_traits <- function(info_dir) {
  clump_dir <- file.path(GWAS_BASE, "bf2/clump/metabolite", CLUMP_SUBDIR)
  assert_clump_dirs(clump_dir)
  files <- list.files(clump_dir, pattern = "\\.clumped$", full.names = TRUE)
  lead <- rbindlist(lapply(files, function(f) {
    if (file.size(f) == 0) return(NULL)
    # Stop on a read error: dropping the metabolite would make the collect delete its results.
    cl <- tryCatch(fread(f, select = c("CHR", "BP")),
                   error = function(e) stop("cannot read ", f, ": ", conditionMessage(e)))
    if (!nrow(cl)) return(NULL)
    data.table(id = sub("\\.clumped$", "", basename(f)),
               n_lead = nrow(cl), n_iv = sum(!mhc_variant(cl$CHR, cl$BP)))
  }))
  lead <- lead[n_iv > 0]
  msg("metabolites with >= 1 lead outside the MHC (bf2): ", nrow(lead))

  annot <- fread(file.path(info_dir, "bf_metabolite/metabolite_annot.csv"),
                 select = c("phe_col", "CHEMICAL_NAME"))
  annot[, id := paste0("bf2__", phe_col)]
  qc_dir <- file.path(GWAS_BASE, "bf2/clean/metabolite_qc")
  qc <- rbindlist(lapply(file.path(qc_dir, paste0(lead$id, ".qc.tsv")), function(f) {
    if (!file.exists(f)) stop("no clean QC row: ", f)
    cf <- file.path(GWAS_BASE, "bf2/clean/metabolite", sub("\\.qc\\.tsv$", ".tsv.gz", basename(f)))
    if (!file.exists(cf) || file.mtime(f) < file.mtime(cf)) stop("QC older than its clean file: ", f)
    fread(f, select = c("trait", "n_median"))
  }))
  qc[, id := paste0("bf2__", trait)]

  n0 <- nrow(lead)
  d <- merge(lead, annot[, .(id, CHEMICAL_NAME)], by = "id")
  d <- merge(d, qc[, .(id, n_median)], by = "id")
  if (nrow(d) != n0) stop(n0 - nrow(d), " metabolites lack an annotation or QC row")
  d[, .(source = "BioFINDER2", id, name = CHEMICAL_NAME, category = "Metabolite CSF",
        n_lead_snp = n_lead, N = n_median)]
}

# FinnGen + Other disease GWAS with >= 1 clump lead.
disease_traits <- function(ti) {
  fg <- file.path(GWAS_BASE, "finngen/clump", CLUMP_SUBDIR)
  ot <- file.path(GWAS_BASE, "other/clump", CLUMP_SUBDIR)
  assert_clump_dirs(fg, ot)
  sig_ids <- c(clump_has_lead(fg), clump_has_lead(ot))
  msg("diseases with >= 1 sig SNP (clump lead): ", length(sig_ids))
  ti[source %in% c("FinnGen meta-analysis", "Other") & trait_id %in% sig_ids,
     .(source, id = trait_id, name = trait_name, category, n_lead_snp, N)]
}

# Cross-join exposures x outcomes into the pair table, sorted by outcome so chunks share
# outcome reads (03_run.R caches one outcome at a time).
cross_pairs <- function(expo, outc, direction) {
  e <- as_side(expo, "exposure"); o <- as_side(outc, "outcome")
  e[, k := 1L]; o[, k := 1L]
  pair <- merge(e, o, by = "k", allow.cartesian = TRUE)[, k := NULL]
  pair[, mr_direction := direction]
  setorder(pair, outcome_id, exposure_id)
  setcolorder(pair, c("mr_direction",
                      grep("^exposure_", names(pair), value = TRUE),
                      grep("^outcome_",  names(pair), value = TRUE)))
  if (anyDuplicated(pair[, .(exposure_id, outcome_id)])) stop("duplicate (exposure_id, outcome_id) pairs")
  msg("total pairs: ", nrow(pair))
  pair
}
