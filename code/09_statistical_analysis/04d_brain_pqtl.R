#!/usr/bin/env Rscript
# Brain pQTL effect of each BF2 cis credible set: the same variant on the same protein in
# brain tissue, from the ADSP FunGen xQTL Atlas (NIAGADS NG00184.v1, open access, GRCh38,
# DOI 10.60859/ynsz-mq59): ROSMAP DLPFC and MSBB parahippocampal gyrus (TMT mass
# spectrometry) and Knight ADRC parietal cortex (the files carry SomaScan ids there).
#
# Sentinel rule of the replication analyses (Methods): the highest-PIP variant of the
# credible set that the brain cohort has for that protein, matched on rsID (brain GRCh38,
# ours hg19) and aligned to our effect allele. A brain cohort can measure several entries
# (isoforms) of one gene; the entry is the one fungen_xqtl_clean.R chose for the gene (smallest
# P across its cis window, the entry colocalization uses; info/fungen_xqtl/egene_audit.csv.gz),
# fixed before looking at any of our variants. Brain support = P < 0.05 in any cohort that
# measured the protein, the same rule for every class.
#
# Two passes, as 07c. Pass 1 writes the rsID|gene pairs to tmp/proteogenomic_database/ and
# stops while the extract is missing or older than the pairs; then run
#   sbatch code/09_statistical_analysis/04d_brain_pqtl_extract.sbatch
# and this script again. Outputs:
#   output/04d_brain_pqtl.csv.gz       one row per cis credible set x brain cohort that
#                                      measured its protein (sentinel NA: variant not there)
#   output/04d_brain_pqtl_summary.csv  per paired class of 10a (APOE region excluded): signals
#                                      with the protein measured and the variant found, those
#                                      with brain support, and those also in the direction of
#                                      the discovery fluid
#   output/04d_brain_pqtl_coloc_pairs.csv.gz  the tested coloc rows of the paper's assays (Supplementary Table)
#   output/04d_brain_pqtl_coloc.csv    colocalization with the brain pQTLs (platform chain
#                                      protein_x_bpq, coloc.susie): proteins tested and with
#                                      PP4 > 0.8 in any brain cohort, by fluid and by 03 class
#
# Usage (repo root): Rscript code/09_statistical_analysis/04d_brain_pqtl.R

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/common.R")   # COLOC_PP4

OUT_DIR <- "output"
TMP_DIR <- "tmp/proteogenomic_database"
S1      <- file.path(OUT_DIR, "S1_pqtl_finemapping.csv.gz")
FH      <- file.path(OUT_DIR, "10a_fluid_heterogeneity.csv")
PAIRS   <- file.path(TMP_DIR, "04d_brain_pairs.txt")
HITS    <- file.path(OUT_DIR, "04d_brain_pqtl_hits.tsv.gz")
TESTED  <- file.path(OUT_DIR, "04d_brain_pqtl_tested.tsv.gz")
AUDIT   <- "info/fungen_xqtl/egene_audit.csv.gz"   # brain entry chosen per gene and tissue
DATASETS <- "info/fungen_xqtl/datasets.csv"        # tissue <-> cohort
OUT     <- file.path(OUT_DIR, "04d_brain_pqtl.csv.gz")
SUMM    <- file.path(OUT_DIR, "04d_brain_pqtl_summary.csv")
COLOC   <- path.expand("~/db/shared_data/coloc/protein_x_bpq/result/coloc_protein_x_bpq.tsv")
KEPT    <- file.path(OUT_DIR, "00_kept_assays.csv")
CLS     <- file.path(OUT_DIR, "03_fluid_specificity_protein.csv")
COLOC_OUT <- file.path(OUT_DIR, "04d_brain_pqtl_coloc.csv")
COLOC_ROWS <- file.path(OUT_DIR, "04d_brain_pqtl_coloc_pairs.csv.gz")   # the tested rows, for the supplementary table
PP4_MIN <- COLOC_PP4
P_SUP   <- 0.05

for (f in c(S1, FH, AUDIT, DATASETS)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(TMP_DIR, showWarnings = FALSE, recursive = TRUE)

s1 <- fread(S1, select = c("cs_key", "cohort", "fluid", "gene", "ensembl_gene_id", "is_cis",
                           "snp", "ea", "nea", "beta", "pip", "is_cs_lead"))
stopifnot(all(s1$cohort == "bf2"))
s1 <- s1[is_cis == TRUE]
message(sprintf("cis credible-set members: %d, %d without an rsID (not matchable)",
                nrow(s1), s1[!grepl("^rs[0-9]+$", snp), .N]))

# ---- pass 1: the pairs the extract looks for (rewritten only when they change) ----
pairs <- sort(unique(s1[grepl("^rs[0-9]+$", snp), paste(snp, ensembl_gene_id, sep = "|")]))
old <- if (file.exists(PAIRS)) readLines(PAIRS) else character()
if (!identical(old, pairs)) writeLines(pairs, PAIRS)
if (!file.exists(HITS) || !file.exists(TESTED) || file.mtime(HITS) < file.mtime(PAIRS))
  stop(length(pairs), " pairs in ", PAIRS,
       "; run 04d_brain_pqtl_extract.sbatch (repo root), then this script again")

# ---- pass 2 ----
hits <- fread(HITS, header = FALSE, sep = "\t", colClasses = "character",
              col.names = c("cohort_b", "snp", "ensembl_gene_id", "gene_b", "chr38", "pos38",
                            "ref", "alt", "p_b", "beta_b", "se_b", "af_b", "target"))
hits[, c("p_b", "beta_b", "se_b") := lapply(.SD, as.numeric), .SDcols = c("p_b", "beta_b", "se_b")]
stopifnot(nrow(hits) > 0, !anyNA(hits$p_b), !anyNA(hits$beta_b))
# One entry per gene and cohort, the one chosen when cleaning (not the smallest P here)
ch <- fread(AUDIT)[chosen == TRUE, .(REGION, ensembl_gene_id = GENE, target)]
ch <- merge(ch, fread(DATASETS)[, .(REGION = tissue, cohort_b = cohort)], by = "REGION")
stopifnot(!anyDuplicated(ch[, .(cohort_b, ensembl_gene_id)]))
n0 <- nrow(hits)
hits <- merge(hits, ch[, .(cohort_b, ensembl_gene_id, target)], by = c("cohort_b", "ensembl_gene_id", "target"))
message("brain rows: ", n0, " -> ", nrow(hits), " on the entry chosen per gene")
stopifnot(nrow(hits) > 0, !anyDuplicated(hits[, .(cohort_b, snp, ensembl_gene_id, ref, alt)]))
tested <- unique(fread(TESTED, header = FALSE, sep = "\t", col.names = c("cohort_b", "ensembl_gene_id")))
message("brain proteins measured: ",
        paste(tested[, .N, by = cohort_b][, paste(cohort_b, N)], collapse = ", "))

# every cis set x brain cohort that measured its protein
cs <- unique(s1[, .(cs_key, fluid, gene, ensembl_gene_id)])
stopifnot(!anyDuplicated(cs$cs_key))
cc <- merge(cs, tested, by = "ensembl_gene_id", allow.cartesian = TRUE)

# set members present in brain, aligned to our effect allele; sentinel = highest PIP
m <- merge(s1[, .(cs_key, ensembl_gene_id, snp, ea, nea, beta, pip, is_cs_lead)],
           hits[, .(cohort_b, snp, ensembl_gene_id, ref, alt, p_b, beta_b, se_b)],
           by = c("snp", "ensembl_gene_id"), allow.cartesian = TRUE)
m[, sgn := fcase(ea == alt & nea == ref, 1, ea == ref & nea == alt, -1, default = NA_real_)]
message("member x cohort rows found: ", nrow(m), ", alleles not matching: ", m[is.na(sgn), .N])
m <- m[!is.na(sgn)][order(-pip)][, .SD[1], by = .(cs_key, cohort_b)]

n0 <- nrow(cc)
res <- merge(cc, m[, .(cs_key, cohort_b, sentinel = snp, sentinel_is_lead = is_cs_lead,
                       beta_disc = beta, beta_brain = beta_b * sgn, se_brain = se_b, p_brain = p_b)],
             by = c("cs_key", "cohort_b"), all.x = TRUE)
stopifnot(nrow(res) == n0)
setorder(res, cs_key, cohort_b)
fwrite(res, OUT)
message(sprintf("%s: %d set x cohort rows, sentinel found in %d (%d of them the set's lead)",
                OUT, nrow(res), res[!is.na(sentinel), .N], res[sentinel_is_lead == TRUE, .N]))

# ---- summary by paired class (10a; APOE region excluded as in the paper) ----
fh <- fread(FH)[is_cis == TRUE & apoe_region == FALSE]
stopifnot(all(fh$cs_key %in% cs$cs_key))
fh[, pclass := fcase(class == "shared", "shared",
                     class == "effect-specific", "divergent",
                     class %in% c("attenuated", "detection-limited"), "concordant",
                     class == "unresolved", "undetermined")]
stopifnot(!anyNA(fh$pclass))
fh[, group := fifelse(pclass == "shared", "shared", paste(disc_fluid, pclass))]

# one value per signal: the cohort with the smallest brain P
sg <- res[!is.na(p_brain)][order(p_brain)][, .SD[1], by = cs_key]
sg <- merge(fh[, .(cs_key, group, disc_fluid, pclass)], sg[, .(cs_key, p_brain, beta_brain, beta_disc)],
            by = "cs_key")
sg[, support := p_brain < P_SUP]
sg[, same_dir := support & sign(beta_brain) == sign(beta_disc)]
stopifnot(!anyNA(sg$same_dir))

summ <- rbind(
  sg[, .(n = .N, n_support = sum(support), n_same_dir = sum(same_dir)), by = group],
  sg[pclass != "shared", .(group = paste(disc_fluid, "single-fluid"), n = .N,
                           n_support = sum(support), n_same_dir = sum(same_dir)), by = disc_fluid][, !"disc_fluid"])
setorder(summ, group)
fwrite(summ, SUMM)
print(summ)

# ---- colocalization with the brain pQTLs ----
# Tested = status ok or no_sig_coloc (both sides had a credible set; coloc/README.md);
# colocalized = a primary comparison with PP4 > 0.8 in any brain cohort. Restricted to
# the deduplicated assays of the paper; a protein counts once per fluid.
for (f in c(COLOC, KEPT, CLS)) if (!file.exists(f)) stop("missing input: ", f)
co <- fread(COLOC)
k  <- fread(KEPT)[cohort == "bf2", .(exposure_id = paste0(cohort, "__", protein_assay), fluid, ensembl_gene_id)]
co <- merge(co, k, by = "exposure_id")
tested <- co[status %in% c("ok", "no_sig_coloc")]
k_tag <- fread(KEPT)[cohort == "bf2", .(exposure_id = paste0(cohort, "__", protein_assay), protein_assay, gene)]
rows <- merge(tested, k_tag, by = "exposure_id")
stopifnot(nrow(rows) == nrow(tested))
rows <- rows[, .(fluid, protein_assay, gene, ensembl_gene_id, exposure_id, brain_tissue = tissue, pqtl_cs_id = cs_id,
                 pqtl_lead_snp = lead_snp, brain_lead_snp = o_lead, chr, pos, coloc_status = status,
                 coloc_primary = primary, coloc_pp4 = PP4, coloc_sig = primary %in% TRUE & PP4 > PP4_MIN)]
setorder(rows, -coloc_sig, fluid, gene, brain_tissue)
fwrite(rows, COLOC_ROWS)
pa <- tested[, .(coloc = any(primary %in% TRUE & PP4 > PP4_MIN)), by = .(fluid, ensembl_gene_id)]
cl <- fread(CLS)[class %in% c("shared", "CSF-only", "plasma-only"), .(ensembl_gene_id, class)]
pc <- merge(cl, pa[, .(coloc = any(coloc)), by = ensembl_gene_id], by = "ensembl_gene_id")
cs <- rbind(pa[, .(n = .N, n_coloc = sum(coloc)), by = .(set = fluid)],
            pc[, .(n = .N, n_coloc = sum(coloc)), by = .(set = class)])
fwrite(cs, COLOC_OUT)
print(cs)
message("done: ", SUMM, ", ", COLOC_OUT, ", ", COLOC_ROWS)
