#!/usr/bin/env Rscript
# Build the two tables, read by the web database, that make a discovery locus the first-class
# object and a credible set its evidence:
#
#   info/bf_protein/signals.tsv.gz        one row per discovery locus (clump lead)
#   info/bf_protein/credible_sets.tsv.gz  one row per credible set, joined to its locus
#
# Why: keyed on cs_id alone, a clump lead whose SuSiE window produced no credible set
# would have no row, no plot and no explanation (1,700 of the 12,290 loci), and the CS
# lead (max PIP) and the clump lead (min P) of one signal would look unrelated.
#
# Inputs (all existing, nothing is recomputed here):
#   info/bf_protein/clump_lead_pqtl.csv.gz  authoritative locus list, one row per
#                                           (cohort, protein_assay, SNP)
#   gwas/bf2/finemapping/protein/<trait>.finemapped.tsv.gz       CS members + PIP
#   info/bf_protein/cs_dedup_map.tsv.gz     cross-window dedup (see 04_dedup_*.R)
#
# TYPE=metabolite (default protein) builds the same two tables under info/bf_metabolite/
# from the metabolite .clumped files: a metabolite has no gene, so is_cis is FALSE and
# gene/ensembl_gene_id are NA.
#
# The clump table is the authority on which loci exist. The identity
#   (loci with >=1 CS) + (loci with none) == (distinct clump leads)
# must hold exactly; we stop() if it does not rather than silently intersecting.

suppressPackageStartupMessages(library(data.table))
source(path.expand("code/lib/common.R"))

TYPE      <- Sys.getenv("TYPE", "protein")
if (!TYPE %in% c("protein", "metabolite")) stop("TYPE must be protein or metabolite, got ", TYPE)
INFO      <- path.expand(file.path("./info", paste0("bf_", TYPE)))
FM_SUB    <- file.path("finemapping", TYPE)
GWAS_ROOT <- path.expand(Sys.getenv("BF_GWAS_ROOT", GWAS_BASE))
WINDOW    <- as.integer(Sys.getenv("BF_FM_WINDOW", FM_WINDOW_BP))
COHORTS   <- "bf2"

CLUMP  <- if (TYPE == "protein") file.path(INFO, "clump_lead_pqtl.csv.gz") else
  file.path(GWAS_ROOT, "bf2", "clump", "metabolite", CLUMP_SUBDIR)
DEDUP  <- file.path(INFO, "cs_dedup_map.tsv.gz")
OUT_S  <- file.path(INFO, "signals.tsv.gz")
OUT_CS <- file.path(INFO, "credible_sets.tsv.gz")

assert_file <- function(p) if (!file.exists(p)) stop("Missing input: ", p)
assert_file(CLUMP); assert_file(DEDUP)

read_metabolite_leads <- function(dir) {
  source(file.path(REPO_ROOT, "code/lib/mhc.R"))
  files <- list.files(dir, pattern = "\\.clumped$", full.names = TRUE)
  if (!length(files)) stop("no .clumped files in ", dir)
  d <- rbindlist(lapply(files, function(f) {
    x <- fread(f, select = c("CHR", "SNP", "BP", "P"))
    if (nrow(x)) x[, protein_assay := gsub("^bf2__|\\.clumped$", "", basename(f))]
    x
  }), use.names = TRUE, fill = TRUE)
  d[, `:=`(cohort = "bf2", is_cis = FALSE, in_mhc = mhc_variant(CHR, BP),
           gene = NA_character_, ensembl_gene_id = NA_character_)]
}
cl <- if (TYPE == "protein") fread(CLUMP) else read_metabolite_leads(CLUMP)
need <- c("cohort", "protein_assay", "SNP", "CHR", "BP", "P", "is_cis", "in_mhc",
          "gene", "ensembl_gene_id")
if (!all(need %in% names(cl))) stop("clump_lead_pqtl.csv.gz missing: ",
                                    paste(setdiff(need, names(cl)), collapse = ", "))
sig <- cl[, .(trait = paste0(cohort, "__", protein_assay),
              cohort, assay = protein_assay,
              signal_id = SNP, clump_lead_snp = SNP,
              chr = CHR, pos = BP, pval = P, is_cis = as.logical(is_cis),
              in_mhc = as.logical(in_mhc),
              gene = gene, ensembl_gene_id = ensembl_gene_id)]
if (anyDuplicated(sig[, .(trait, signal_id)]))
  stop("clump table has duplicate (trait, lead) rows")
bad <- sig[!grepl("^[A-Za-z0-9._:-]+$", signal_id)]
if (nrow(bad)) stop(nrow(bad), " clump leads are not filename-safe, e.g. ", bad$signal_id[1])

sig[, `:=`(window_start = pmax(1L, pos - WINDOW), window_end = pos + WINDOW)]

fm_files <- unlist(lapply(COHORTS, function(co)
  list.files(file.path(GWAS_ROOT, co, FM_SUB),
             pattern = "\\.finemapped\\.tsv\\.gz$", full.names = TRUE)))
if (!length(fm_files)) stop("No .finemapped.tsv.gz under ", GWAS_ROOT)
message("reading ", length(fm_files), " finemapped files ...")

fm <- rbindlist(lapply(fm_files, function(f) {
  x <- tryCatch(fread(f, select = c("trait", "clump_lead_snp", "lead_snp",
                                    "cs_id", "cs_purity", "is_cis", "chr", "pos", "snp", "pip")),
                error = function(e) stop("unreadable: ", f, " -- ", conditionMessage(e)))
  if (!nrow(x)) return(NULL)
  x[, .(cs_size = .N,
        top_pip_snp = snp[which.max(pip)],
        top_pip = max(pip),
        lead_snp = lead_snp[1L],
        cs_purity = cs_purity[1L],
        is_cis = as.logical(is_cis[1L]),
        top_chr = chr[which.max(pip)], top_pos = pos[which.max(pip)]),
    by = .(trait, clump_lead_snp, cs_id)]
}), use.names = TRUE)
if (anyNA(fm$is_cis)) stop(sum(is.na(fm$is_cis)), " credible sets have no is_cis")
if (TYPE == "protein") {
  source(file.path(REPO_ROOT, "code/lib/cis_windows.R"))
  fm[, cis_now := in_cis_window(sub("^bf[12]__", "", trait), top_chr, top_pos, read_cis_windows(REPO_ROOT))]
} else fm[, cis_now := FALSE]
stale_cis <- fm[cis_now != is_cis, unique(trait)]
if (length(stale_cis))
  stop(length(stale_cis), " traits were fine-mapped with older cis windows (is_cis differs), e.g. ",
       paste(head(stale_cis, 3), collapse = ", "), " -- refit them with FORCE=1")
fm[, c("top_chr", "top_pos", "cis_now") := NULL]
finemapped_traits <- sub("\\.finemapped\\.tsv\\.gz$", "", basename(fm_files))

status_files <- unlist(lapply(COHORTS, function(co)
  list.files(file.path(GWAS_ROOT, co, FM_SUB),
             pattern = "\\.finemap_status\\.tsv\\.gz$", full.names = TRUE)))
fm_status <- rbindlist(lapply(status_files, function(f) fread(
  f, select = c("trait", "clump_lead_snp", "finemap_status", "detail"))), fill = TRUE)
if (nrow(fm_status) && anyDuplicated(fm_status[, .(trait, clump_lead_snp)]))
  stop("duplicate (trait, clump_lead_snp) rows in fine-mapping status sidecars")
DUP_DETAIL <- "credible set duplicated by another clump window"
if (nrow(fm_status)) fm_status[detail %chin% DUP_DETAIL, finemap_status := "cs_in_other_window"]
status_lookup <- if (nrow(fm_status)) {
  setNames(fm_status$finemap_status,
           paste(fm_status$trait, fm_status$clump_lead_snp, sep = "\r"))
} else setNames(character(), character())

dd <- fread(DEDUP)
need <- c("trait", "signal_group_id", "cs_id", "clump_lead_snp",
          "is_representative", "duplicate_of_cs_id")
if (!all(need %in% names(dd))) stop("cs_dedup_map.tsv.gz missing: ",
                                    paste(setdiff(need, names(dd)), collapse = ", "))
setnames(dd, "clump_lead_snp", "window")

cs <- merge(fm, dd[, .(trait, cs_id, window, dd_lead = lead_snp, signal_group_id,
                       is_representative, duplicate_of_cs_id, max_r2)],
            by = c("trait", "cs_id"), all.x = TRUE)
if (anyNA(cs$signal_group_id))
  stop(sum(is.na(cs$signal_group_id)), " credible sets are absent from ", basename(DEDUP),
       " -- re-run 03_dedup_credible_sets.R")
n_bad <- cs[window != clump_lead_snp | dd_lead != lead_snp, .N]
if (n_bad) stop(n_bad, " credible sets disagree with ", basename(DEDUP),
                " on window or lead SNP -- re-run 03_dedup_credible_sets.R")
cs[, c("window", "dd_lead") := NULL]
setnames(cs, "clump_lead_snp", "signal_id")

roll <- cs[, .(n_cs = .N, n_cs_rep = sum(is_representative %in% TRUE), cs_is_cis = any(is_cis)),
           by = .(trait, signal_id)]
sig <- merge(sig, roll, by = c("trait", "signal_id"), all.x = TRUE)
sig[is.na(n_cs), `:=`(n_cs = 0L, n_cs_rep = 0L)]
sig[n_cs > 0L, is_cis := cs_is_cis]
sig[, cs_is_cis := NULL]
sig[, n_cs_shared := n_cs - n_cs_rep]
sig[, status_key := paste(trait, signal_id, sep = "\r")]
sig[, recorded_status := unname(status_lookup[status_key])]

sig[, finemap_status := fcase(n_cs > 0L, "credible_set",
                              in_mhc, "mhc",
                              trait %in% finemapped_traits, "no_credible_set",
                              default = "not_finemapped")]
sig[n_cs == 0L & !in_mhc & recorded_status %chin%
      c("susie_error", "insufficient_data", "no_credible_set", "cs_in_other_window"),
    finemap_status := recorded_status]
side_traits <- unique(fm_status$trait)
n_new <- sig[n_cs == 0L & !in_mhc & trait %chin% side_traits & is.na(recorded_status), .N]
if (n_new) stop(n_new, " loci are missing from their trait's status sidecar (added after the fit) -- refit those traits")
if (sig[n_cs == 0L & recorded_status == "credible_set", .N])
  stop("status sidecar says credible_set for a locus absent from the fine-mapping table")
sig[, c("status_key", "recorded_status") := NULL]
if (sig[in_mhc & n_cs > 0L, .N]) stop("MHC loci carry credible sets -- fine-mapped before the MHC rule")
fm_cohorts <- unique(sub("__.*", "", finemapped_traits))
must_fm <- if (TYPE == "protein") sig$is_cis %in% TRUE else !sig$in_mhc
miss <- sig[must_fm & cohort %in% fm_cohorts & finemap_status == "not_finemapped", unique(trait)]
if (length(miss)) stop(length(miss), " cis traits have no .finemapped file, e.g. ",
                       paste(head(miss, 3), collapse = ", "), " -- re-run submit_01_finemapping_gwwide.sh")

sig[, is_primary := (n_cs == 0L) | (n_cs_rep > 0L)]

rep_of_group <- unique(cs[is_representative %in% TRUE, .(trait, signal_group_id, rep_signal = signal_id)])
cs <- merge(cs, rep_of_group, by = c("trait", "signal_group_id"), all.x = TRUE)
cs[, shared_with_signal := fifelse(is_representative %in% TRUE | is.na(rep_signal) |
                                     rep_signal == signal_id, "", rep_signal)]
cs[, rep_signal := NULL]

setorder(sig, trait, chr, pos)
sig[, signal_index := seq_len(.N), by = trait]
sig[, locus_plot := paste0(trait, "__", signal_id, "__locus.png")]

setorder(cs, trait, signal_id, cs_id)
cs[, cs_index := seq_len(.N), by = .(trait, signal_id)]
cs[, plot_path := paste0(trait, "__", signal_id, "__cs", cs_id, ".png")]

if (nrow(cs[!paste(trait, signal_id) %in% sig[, paste(trait, signal_id)]]))
  stop("credible sets reference a locus absent from the clump table")
if (sum(sig$n_cs) != nrow(cs))
  stop("sum(n_cs) = ", sum(sig$n_cs), " != nrow(credible_sets) = ", nrow(cs))
if (uniqueN(cs[, paste(trait, cs_id)]) != nrow(cs))
  stop("cs_id is not unique within a trait")
span <- sig[window_start > 1L, unique(window_end - window_start)]
if (length(span) != 1L || span != 2L * WINDOW)
  stop("window width is not 2 x ", WINDOW)

setcolorder(sig, c("trait", "cohort", "assay", "signal_id", "signal_index",
                   "clump_lead_snp", "chr", "pos", "pval", "is_cis", "in_mhc",
                   "gene", "ensembl_gene_id",
                   "window_start", "window_end", "n_cs", "n_cs_rep", "n_cs_shared",
                   "finemap_status", "locus_plot", "is_primary"))
setcolorder(cs, c("trait", "signal_id", "cs_id", "cs_index", "lead_snp", "top_pip_snp",
                  "top_pip", "cs_size", "cs_purity", "is_cis", "shared_with_signal",
                  "signal_group_id", "is_representative", "duplicate_of_cs_id",
                  "max_r2", "plot_path"))

fwrite(sig, OUT_S,  sep = "\t", compress = "gzip")
fwrite(cs,  OUT_CS, sep = "\t", compress = "gzip")

st <- sig[, .N, by = finemap_status][order(-N)]
message(sprintf("signals: %d loci (%d traits) | %s -> %s",
                nrow(sig), uniqueN(sig$trait),
                paste(sprintf("%s %d", st$finemap_status, st$N), collapse = ", "), OUT_S))
message(sprintf("credible sets: %d observed -> %d representative, %d shared -> %s",
                nrow(cs), sum(cs$is_representative %in% TRUE),
                sum(nzchar(cs$shared_with_signal)), OUT_CS))
