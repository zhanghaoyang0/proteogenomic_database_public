#!/usr/bin/env Rscript
# Stage disease clump leads (FinnGen, or `other` with COHORT=other) for fine-mapping:
# every lead, genome-wide (since 2026-12-03). Until then only the leads inside a bf2
# protein cis window (+- FM_WINDOW_BP) were staged, which tied the disease fits to the
# protein scope: each new exposure type (the CSF metabolites first) would have needed a
# wider staging and a refit. Going genome-wide added 1,585 FinnGen and 4 `other` leads to
# the 28,374 already staged. The script and the staging dir keep their old names
# (cis_clumped/): renaming the dir would make every trait look new.
# A staged file is rewritten only when its leads change (write_if_changed). That is what
# makes 01_finemapping.sbatch redo a trait, and 01 then fits only the trait's new loci.
# Writes per-trait .clumped to the staging dir + a manifest of traits with >= 1 lead.
# Usage: prep_finngen_cis_loci.R <manifest_out> [finngen|other]

suppressPackageStartupMessages(library(data.table))
source(path.expand("code/lib/common.R"))   # write_if_changed, GWAS_BASE, CLUMP_SUBDIR

args     <- commandArgs(trailingOnly = TRUE)
MANIFEST <- args[1]
COHORT   <- if (length(args) >= 2) args[2] else "finngen"
if (is.na(MANIFEST)) stop("usage: prep_finngen_cis_loci.R <manifest_out> [finngen|other]")
if (!COHORT %in% c("finngen", "other")) stop("cohort must be finngen or other, got: ", COHORT)

CLUMP_DIR <- file.path(GWAS_BASE, COHORT, "clump", CLUMP_SUBDIR)
STAGE_DIR <- file.path(GWAS_BASE, COHORT, "finemapping/cis_clumped")
dir.create(STAGE_DIR, recursive = TRUE, showWarnings = FALSE)

files <- list.files(CLUMP_DIR, pattern = "\\.clumped$", full.names = TRUE)
if (!length(files)) stop("no .clumped files in ", CLUMP_DIR)
man <- character(0)
n_written <- 0L
for (f in files) {
  if (file.size(f) == 0) next
  # Stop, not skip: an unreadable file would leave the trait unstaged without a word.
  cl <- tryCatch(fread(f), error = function(e) stop("cannot read ", f, ": ", conditionMessage(e)))
  if (!nrow(cl)) next
  out <- file.path(STAGE_DIR, basename(f))
  before <- if (file.exists(out)) unname(tools::md5sum(out)) else NA_character_
  write_if_changed(cl, out)
  if (!identical(before, unname(tools::md5sum(out)))) n_written <- n_written + 1L
  man <- c(man, out)
}
writeLines(man, MANIFEST)
cat(COHORT, "traits with >= 1 lead:", length(man), "; staged files new or changed:", n_written,
    "-> ", MANIFEST, "\n")
