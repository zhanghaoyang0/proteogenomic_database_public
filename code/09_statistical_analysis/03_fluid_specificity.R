#!/usr/bin/env Rscript
# Shared versus fluid-specific genetic regulation, at two levels:
#   1. protein level  - does a protein carry a fine-mapped pQTL in CSF, plasma, both, neither
#   2. credible-set level - does a credible set in one fluid share >=1 variant with any
#      credible set of the same protein in the other fluid
# Then test whether UniProt protein properties distinguish the protein-level classes.
#
# Restricted to the deduped analysed set (00_dedup_assays.R): one highest-N assay per
# protein per fluid, so each protein contributes once per fluid.
#
# Usage: Rscript code/09_statistical_analysis/03_fluid_specificity.R

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "output"
KEPT <- file.path(OUT_DIR, "00_kept_assays.csv")
FEATURES <- file.path(OUT_DIR, "02_uniprot_feature_data.csv.gz")
source("code/09_statistical_analysis/lib/common.R")
FM_DIR <- file.path(GWAS_BASE, "bf2/finemapping/protein")

for (f in c(KEPT, FEATURES)) if (!file.exists(f)) stop("missing input: ", f)
if (!dir.exists(FM_DIR)) stop("missing fine-mapping directory: ", FM_DIR)

source("code/09_statistical_analysis/lib/cs_signals.R")

kept <- fread(KEPT)

cs <- rbindlist(Map(read_finemap_cs, kept$cohort, kept$protein_assay,
                    MoreArgs = list(fm_dir = FM_DIR, select = c("cs_id", "snp", "is_cis"))),
                use.names = TRUE)
if (nrow(cs) == 0) stop("no credible sets read from ", FM_DIR)
check_finemap_cs(cs, kept, FM_DIR)
cs <- cs[, .(cohort, protein_assay, cs_id, snp, is_cis)]
cs_any <- add_cs_signal(cs)[is_representative == TRUE]
cs_any <- merge(cs_any, kept[, .(cohort, protein_assay, fluid, platform, ensembl_gene_id, gene)],
                by = c("cohort", "protein_assay"))
cs_any[, cs_key := paste(fluid, ensembl_gene_id, cs_id, sep = "|")]
cs <- distinct_signals(cs)
cs <- merge(cs, kept[, .(cohort, protein_assay, fluid, platform, ensembl_gene_id, gene)],
            by = c("cohort", "protein_assay"))
cs[, cs_key := paste(fluid, ensembl_gene_id, cs_id, sep = "|")]

n_missing <- kept[!paste(cohort, protein_assay) %in%
                    cs[, unique(paste(cohort, protein_assay))], .N]
message("assays with no credible-set file or no credible set: ", n_missing,
        " of ", nrow(kept))

has <- dcast(kept[, .(ensembl_gene_id, gene, fluid,
                      hit = paste(cohort, protein_assay) %in%
                        cs[, unique(paste(cohort, protein_assay))])],
             ensembl_gene_id + gene ~ fluid, value.var = "hit",
             fun.aggregate = function(x) as.integer(any(x)), fill = NA_integer_)
both <- has[!is.na(CSF) & !is.na(Plasma)]
both[, class := fcase(
  CSF == 1L & Plasma == 1L, "shared",
  CSF == 1L & Plasma == 0L, "CSF-only",
  CSF == 0L & Plasma == 1L, "plasma-only",
  default = "neither"
)]
cis_assay <- cs[as.logical(is_cis) %in% TRUE, unique(paste(cohort, protein_assay))]
cis_has <- kept[paste(cohort, protein_assay) %in% cis_assay, .(n_fl = uniqueN(fluid)),
                by = ensembl_gene_id]
both[, cis_both := ensembl_gene_id %in% cis_has[n_fl == 2, ensembl_gene_id]]
stopifnot(both[cis_both == TRUE, all(class == "shared")])
fwrite(both, file.path(OUT_DIR, "03_fluid_specificity_protein.csv"))

sets <- data.table(
  step = c("assayed_csf", "assayed_plasma", "assayed_both",
           "pqtl_both", "pqtl_csf_only", "pqtl_plasma_only", "pqtl_neither", "cis_both"),
  n = c(has[!is.na(CSF), .N], has[!is.na(Plasma), .N], nrow(both),
        both[class == "shared", .N], both[class == "CSF-only", .N],
        both[class == "plasma-only", .N], both[class == "neither", .N],
        both[cis_both == TRUE, .N])
)
fwrite(sets, file.path(OUT_DIR, "03_analysis_sets.csv"))

cat("\n== protein level (assayed in both fluids: ", nrow(both), ") ==\n", sep = "")
print(both[, .N, by = class][order(-N)])

cs2 <- cs[ensembl_gene_id %in% both$ensembl_gene_id]
cs2_any <- cs_any[ensembl_gene_id %in% both$ensembl_gene_id]
pairs <- merge(
  cs2_any[fluid == "CSF",    .(ensembl_gene_id, snp, csf_key = cs_key)],
  cs2_any[fluid == "Plasma", .(ensembl_gene_id, snp, pl_key = cs_key)],
  by = c("ensembl_gene_id", "snp"), allow.cartesian = TRUE
)
matched <- unique(c(pairs$csf_key, pairs$pl_key))

cs_lvl <- unique(cs2[, .(cs_key, fluid, ensembl_gene_id, gene, cs_id, is_cis)])
cs_lvl[, shared := cs_key %in% matched]
fwrite(cs_lvl, file.path(OUT_DIR, "03_fluid_specificity_credible_sets.csv"))

summ <- cs_lvl[, .(n = .N), by = .(fluid, is_cis, shared)]
summ[, pct_within_fluid_and_type := round(100 * n / sum(n), 1), by = .(fluid, is_cis)]

cat("\n== credible-set level (proteins assayed in both fluids) ==\n")
print(cs_lvl[, .(n_cs = .N, n_shared = sum(shared),
                 pct_shared = round(100 * mean(shared), 1)), by = .(fluid)][order(fluid)])
cat("\nby cis/trans:\n")
print(cs_lvl[, .(n_cs = .N, n_shared = sum(shared),
                 pct_shared = round(100 * mean(shared), 1)),
             by = .(fluid, is_cis)][order(fluid, -is_cis)])

fe <- fread(FEATURES)
FEAT <- setdiff(names(fe), c("fluid", "uniprot_id", "protein_assay", "gene",
                             "platform", "N", "n_cis_cs", "n_trans_cs"))
is_continuous <- function(f) startsWith(f, "log2_")
fe <- unique(fe[, c("gene", FEAT), with = FALSE], by = "gene")
m <- merge(both[class != "neither", .(gene, class)], fe, by = "gene")
m[, class := factor(class, levels = c("shared", "CSF-only", "plasma-only"))]

set.seed(1)
res <- rbindlist(lapply(FEAT, function(f) {
  x <- m[[f]]
  if (uniqueN(x[!is.na(x)]) < 2) return(NULL)
  p <- if (is_continuous(f)) kruskal.test(x ~ m$class)$p.value
       else fisher.test(table(m$class, x), simulate.p.value = TRUE, B = 1e5)$p.value
  st <- m[, .(v = if (is_continuous(f)) median(get(f), na.rm = TRUE)
                  else mean(get(f), na.rm = TRUE)), by = class]
  data.table(feature = f, p = p,
             shared = st[class == "shared", v],
             csf_only = st[class == "CSF-only", v],
             plasma_only = st[class == "plasma-only", v])
}))
res[, p_bonferroni := pmin(1, p * .N)]
res[, significant := p_bonferroni < 0.05]
setorder(res, p)

cat("\n== protein properties vs class (n = ", nrow(m), ") ==\n", sep = "")
print(res, digits = 3)

out_summ <- file.path(OUT_DIR, "03_fluid_specificity_summary.csv")
fwrite(rbindlist(list(credible_set_counts = summ, protein_features = res),
                 idcol = "table", use.names = TRUE, fill = TRUE), out_summ)
message("\nWrote 03_fluid_specificity_{protein,credible_sets,summary}.csv to ", OUT_DIR)
