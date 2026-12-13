#!/usr/bin/env Rscript
# Merge the per-tissue outputs of gtex_clean.R into the two repo-tracked files, as
# singlebrain_collect_info.R does:
#
#   info/gtex/trait_lowest_p.csv   <- what prep_eqtl_cis_loci.R and build_gene_info.R read (hg19)
#   info/gtex/egene_audit.csv.gz   <- every tested gene, for absence claims
#
# The per-tissue pieces (info/gtex/trait_lowest_p/, egene_audit/) stay gitignored. A tissue's
# pieces must describe its current clean directory (same gene set), so a failed array task
# cannot leave an earlier run's pieces in the merge.
# Run after the clean array finishes: Rscript code/06_external_data/gtex_collect_info.R
suppressPackageStartupMessages(library(data.table))

project_root <- "."
info <- file.path(project_root, "info/gtex")
clean <- path.expand("~/db/shared_data/gwas/gtex/clean")
tissues <- fread(file.path(info, "datasets.csv"))$sample_group

read_dir <- function(sub) {
  f <- file.path(info, sub, paste0(tissues, ".csv"))
  if (any(!file.exists(f))) stop(sum(!file.exists(f)), " tissue(s) missing in ", sub, ", e.g. ",
                                 basename(f[!file.exists(f)][1]))
  rbindlist(lapply(f, fread), use.names = TRUE)
}
tl <- read_dir("trait_lowest_p")
au <- read_dir("egene_audit")

for (t in tissues) {
  files <- sub("\\.tsv\\.gz$", "", list.files(file.path(clean, t), pattern = "^ENSG.*\\.tsv\\.gz$"))
  if (!setequal(tl[REGION == t, unique(GENE)], files) || !setequal(au[REGION == t & kept == TRUE, GENE], files))
    stop(t, ": the per-tissue pieces do not match clean/", t, " (", length(files),
         " gene files); rerun its gtex_clean.R task")
}

setorder(tl, REGION, GENE, CHR)
fwrite(tl, file.path(info, "trait_lowest_p.csv"))
setorder(au, REGION, GENE)
fwrite(au, file.path(info, "egene_audit.csv.gz"))
message(sprintf("trait_lowest_p.csv: %d rows, %d tissues | egene_audit.csv.gz: %d rows (%d kept)",
                nrow(tl), uniqueN(tl$REGION), nrow(au), au[kept == TRUE, .N]))
