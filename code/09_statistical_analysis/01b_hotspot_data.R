#!/usr/bin/env Rscript
# trans-pQTL hotspots (candidate master-regulator loci) for BF2.
# Fine-mapped *trans* credible sets (is_cis == FALSE) are clustered into loci by
# merging signals within 1 Mb; a locus is a hotspot when it acts in trans on >= 5
# distinct target proteins. Each locus lead is annotated with a regulator using a
# 3-tier priority: the gene the lead variant sits in (VEP), else a co-located
# measured protein whose own cis-pQTL colocates, else the nearest gene (VEP).
# VEP genes are reused from the main pipeline's per-SNP annotation
# (code/03_pqtl_mapping -> annotation/protein/variant_annotation.tsv.gz,
# SYMBOL/NEAREST columns); this script does not run VEP itself.
# Outputs:
#   01b_hotspot_loci.csv     - all trans loci (one row per locus)
#   01b_hotspot_summary.csv  - hotspots only (>= 5 proteins), ranked
#   01b_hotspot_replication.csv - BF1 replication of the trans signals in each hotspot
# The hotspot panel drawn from these tables (01_pqtl_architecture.png c) is in
# lib/hotspot_panels.R and is drawn by 01d_plot.R.
# Usage:
#   Rscript code/09_statistical_analysis/01b_hotspot_data.R [loci_csv] [summary_csv]

suppressPackageStartupMessages(library(data.table))

DEFAULT_OUT <- "output"

args <- commandArgs(trailingOnly = TRUE)
loci_csv <- if (length(args) >= 1) args[1] else
  file.path(DEFAULT_OUT, "01b_hotspot_loci.csv")
summary_csv <- if (length(args) >= 2) args[2] else
  file.path(DEFAULT_OUT, "01b_hotspot_summary.csv")

COHORT <- "bf2"
WINDOW <- 1e6
INFO_DIR <- "info/bf_protein"
FINEMAP_CSV <- file.path(INFO_DIR, "finemap_lead_snps.csv")
KEPT_CSV <- file.path(DEFAULT_OUT, "00_kept_assays.csv")
REPL_TSV <- file.path(INFO_DIR, "replication", "bf1_targeted_replication.tsv.gz")
CS_REPL_TSV <- file.path(INFO_DIR, "replication", "cs_replication.tsv.gz")

source("code/09_statistical_analysis/lib/cs_signals.R")
source("code/09_statistical_analysis/lib/common.R")

autosomes <- as.character(1:22)

fm <- fread(FINEMAP_CSV, select = c(
  "cohort", "protein_assay", "ensg", "gene", "chr", "pos", "snp", "cs_id",
  "max_pip", "is_cis"
))
fm <- distinct_signals(fm[cohort == COHORT])
fm[, is_cis := as.logical(is_cis)]
stopifnot(!anyNA(fm$is_cis))

kept <- fread(KEPT_CSV, select = c("cohort", "protein_assay", "fluid"))
fm <- merge(fm, kept, by = c("cohort", "protein_assay"))

fm[, chr := as.character(chr)]
fm <- fm[chr %in% autosomes]
fm[, chr := as.integer(chr)]
stopifnot(nrow(fm) > 0)

trans <- fm[is_cis == FALSE]
stopifnot(nrow(trans) > 0)
setorder(trans, chr, pos)
trans[, new_locus := chr != shift(chr, fill = -1L) |
        (pos - shift(pos, fill = 0L)) > WINDOW]
trans[, locus_id := cumsum(new_locus)]

cis <- fm[is_cis == TRUE]

cis_gene_near <- function(lchr, lpos) {
  g <- cis[chr == lchr & abs(pos - lpos) <= WINDOW, unique(gene)]
  if (length(g)) paste(sort(g), collapse = ";") else ""
}

loci <- trans[, {
  shared <- .SD[, .(n_prot = uniqueN(ensg), pip = max(max_pip), pos = pos[1L]), by = snp]
  setorder(shared, -n_prot, -pip)
  lead <- shared[1L]
  ug <- sort(unique(gene))
  .(
    chr = chr[1],
    start = min(pos),
    end = max(pos),
    span_kb = round((max(pos) - min(pos)) / 1e3, 1),
    n_trans_cs = .N,
    n_trans_cs_csf = sum(fluid == "CSF"),
    n_trans_cs_plasma = sum(fluid == "Plasma"),
    n_proteins = uniqueN(ensg),
    n_csf = uniqueN(ensg[fluid == "CSF"]),
    n_plasma = uniqueN(ensg[fluid == "Plasma"]),
    lead_snp = lead$snp,
    lead_pos = lead$pos,
    lead_n_proteins = lead$n_prot,
    target_genes = paste(ug, collapse = ";"),
    target_genes_csf = paste(sort(unique(gene[fluid == "CSF"])), collapse = ";"),
    target_genes_plasma = paste(sort(unique(gene[fluid == "Plasma"])), collapse = ";")
  )
}, by = locus_id]

loci[, candidate_cis_gene := mapply(cis_gene_near, chr, lead_pos)]
loci[, `:=`(is_hotspot_csf = n_csf >= HOTSPOT_MIN,
            is_hotspot_plasma = n_plasma >= HOTSPOT_MIN)]
loci[, is_hotspot := is_hotspot_csf | is_hotspot_plasma]
loci[, hotspot_fluid := fcase(
  is_hotspot_csf & is_hotspot_plasma, "Both",
  is_hotspot_csf, "CSF",
  is_hotspot_plasma, "Plasma",
  default = "")]
setorder(loci, -n_proteins, chr, start)

ANNO_TSV <- file.path(GWAS_BASE, COHORT,
                      "annotation/protein/variant_annotation.tsv.gz")
if (!file.exists(ANNO_TSV) ||
    !all(c("SNP", "SYMBOL", "NEAREST", "Extra") %in% names(fread(ANNO_TSV, nrows = 0)))) {
  stop("VEP SYMBOL/NEAREST not available (re-run code/03_pqtl_mapping with ",
       "--symbol): ", ANNO_TSV)
}
anno <- unique(fread(ANNO_TSV, select = c("SNP", "SYMBOL", "NEAREST", "Extra"),
                     colClasses = "character"), by = "SNP")
anno[, sym_source := sub(".*SYMBOL_SOURCE=([^;]*).*", "\\1", Extra)]
anno[grepl("^Clone_based", sym_source), SYMBOL := ""]
if (!any(grepl("BIOTYPE=", anno$Extra)))
  stop("VEP output has no BIOTYPE (rerun code/03_pqtl_mapping with --biotype): ", ANNO_TSV)
anno[, biotype := fifelse(grepl("BIOTYPE=", Extra), sub(".*BIOTYPE=([^;]*).*", "\\1", Extra), "")]
message("VEP symbols dropped as pseudogenes: ", anno[SYMBOL != "" & grepl("pseudogene", biotype), .N])
anno[grepl("pseudogene", biotype), SYMBOL := ""]
anno[, c("Extra", "sym_source", "biotype") := NULL]
setnames(anno, c("SNP", "SYMBOL", "NEAREST"),
         c("lead_snp", "vep_symbol", "vep_nearest"))
for (col in c("vep_symbol", "vep_nearest"))
  anno[is.na(get(col)) | get(col) == "NA", (col) := ""]

votes <- merge(trans[, .(locus_id, lead_snp = snp, ensg)], anno[, .(lead_snp, vep_symbol)],
               by = "lead_snp", all.x = TRUE)
votes <- votes[!is.na(vep_symbol) & vep_symbol != "", .(n = uniqueN(ensg)), by = .(locus_id, vep_symbol)]
loci <- merge(loci, anno, by = "lead_snp", all.x = TRUE, sort = FALSE)
for (col in c("vep_symbol", "vep_nearest"))
  loci[is.na(get(col)), (col) := ""]
votes <- merge(votes, loci[, .(locus_id, rep_symbol = vep_symbol)], by = "locus_id")
votes[, is_rep := vep_symbol == rep_symbol]
setorder(votes, locus_id, -n, -is_rep, vep_symbol)
locus_gene <- votes[, .(locus_gene = vep_symbol[1L], locus_gene_n = n[1L]), by = locus_id]
loci <- merge(loci, locus_gene, by = "locus_id", all.x = TRUE)
loci[is.na(locus_gene), `:=`(locus_gene = "", locus_gene_n = 0L)]
setorder(loci, -n_proteins, chr, start)
message("Merged VEP genes from: ", ANNO_TSV)

loci[, regulator_source := fifelse(locus_gene != "", "VEP gene",
                            fifelse(candidate_cis_gene != "", "cis-pQTL", "nearest"))]
loci[, regulator := fifelse(
  locus_gene != "", locus_gene,
  fifelse(candidate_cis_gene != "", tstrsplit(candidate_cis_gene, ";")[[1]],
          vep_nearest))]
hs_votes <- merge(loci[is_hotspot == TRUE, .(locus_id, regulator, lead_snp)],
                  votes[, .(locus_id, gene = vep_symbol, n)], by = "locus_id")[order(locus_id, -n)]
hs_votes[, locus_id := NULL]
loci[, locus_id := NULL]

fwrite(loci, loci_csv)
message("Saved: ", loci_csv, " (", nrow(loci), " trans loci)")

hotspots <- loci[is_hotspot == TRUE]
fwrite(hotspots, summary_csv)
message("Hotspot gene votes (distinct target proteins whose lead sits in the gene; top 3):")
print(hs_votes[, head(.SD, 3), by = .(regulator, lead_snp)])
message("Saved: ", summary_csv, " (", nrow(hotspots), " hotspots)")

cs_rep <- fread(CS_REPL_TSV, select = c("trait", "cs_id", "cs_lead_snp", "is_representative",
                                        "bf1_status"))
repl <- fread(REPL_TSV)
repl[, trait_key := paste(cohort, bf2_assay, sep = "__")]
repl <- merge(repl, unique(cs_rep[, .(trait_key = trait, cs_id, cs_lead_snp)]),
              by = c("trait_key", "cs_id"), all.x = TRUE)
rep_leads <- unique(cs_rep[is_representative == TRUE, .(trait_key = trait, cs_lead_snp)])
rep_leads <- merge(rep_leads, reported_leads()[, .(trait_key = trait, cs_lead_snp)],
                   by = c("trait_key", "cs_lead_snp"))
repl <- merge(repl, rep_leads, by = c("trait_key", "cs_lead_snp"))
status <- unique(cs_rep[, .(trait_key = trait, cs_lead_snp, bf1_status)],
                 by = c("trait_key", "cs_lead_snp"))
repl <- merge(repl, status, by = c("trait_key", "cs_lead_snp"), all.x = TRUE)
if (anyNA(repl$bf1_status)) {
  stop(sum(is.na(repl$bf1_status)), " submitted sentinels have no verdict in ",
       basename(CS_REPL_TSV), " -- rerun code/05_replication/04_credible_set_status.R")
}
repl <- repl[bf1_status %in% c("replicated", "tested, not replicated")]
repl[, replicated := bf1_status == "replicated"]
repl <- repl[is_cis == FALSE]
repl[, fluid_lab := fifelse(fluid == "csf", "CSF", "Plasma")]
hs_long <- rbind(
  loci[is_hotspot_csf == TRUE][, .(lead_snp, chr, start, end, regulator,
                                   fluid = "CSF", n_proteins = n_csf)],
  loci[is_hotspot_plasma == TRUE][, .(lead_snp, chr, start, end, regulator,
                                      fluid = "Plasma", n_proteins = n_plasma)]
)
hs_repl <- hs_long[, {
  h_fluid <- .BY$fluid; h_chr <- chr; h_start <- start; h_end <- end
  s <- repl[fluid_lab == h_fluid & CHR == h_chr & BP >= h_start & BP <= h_end]
  .(n_proteins = n_proteins,
    n_testable = nrow(s),
    n_repl     = sum(s$replicated, na.rm = TRUE))
}, by = .(lead_snp, chr, regulator, fluid)]
hs_repl[, fluid := factor(fluid, levels = c("CSF", "Plasma"))]
hs_repl[, frac_repl := fifelse(n_testable > 0, n_repl / n_testable, NA_real_)]
setorder(hs_repl, fluid, frac_repl, n_testable, na.last = FALSE)
repl_csv <- file.path(dirname(summary_csv), "01b_hotspot_replication.csv")
fwrite(hs_repl[, .(lead_snp, chr, regulator, fluid, n_proteins, n_testable, n_repl,
                   frac_repl)], repl_csv)

stopifnot(file.exists(loci_csv), file.exists(summary_csv), file.exists(repl_csv))
message("01b_hotspot_data.R done: ", nrow(hotspots), " hotspots across ",
        uniqueN(hotspots$chr), " chromosomes")
