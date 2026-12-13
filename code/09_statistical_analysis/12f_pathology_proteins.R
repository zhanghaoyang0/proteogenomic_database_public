#!/usr/bin/env Rscript
# Section 12: do proteins whose CSF levels track Aβ and tau pathology differ more between
# fluids in their clinical associations, and in their genetic effects? Uses the A/T-stage
# categories of Pichet Binette et al., Nat Neurosci 2024 (BioFINDER-2 CSF Olink Explore;
# Supplementary Tables 1 and 5):
#   Early  changed from A-T- to A+T- (Aβ stage);  Core  changed at every stage;
#   Late   changed from A+T- to A+T+ (tau stage), up or down.
# Background: the proteins of 12b_protein_summary.csv that the same study measured (its
# Supplementary Table 1), so a protein it could not have selected is not counted as "other".
# Tests (Wilcoxon, two-sided), each category, all categories together and Late (up or down)
# against the other measured proteins: on the genetic effect difference G (12f_tests.csv) and,
# for each of the 8 outcomes separately, on |z| of the clinical association difference
# (12f_outcome_tests.csv, with Late against Early). No average over outcomes (1208-N1).
# Direction (Fig. 6b, 2026-12-12): s = |z_CSF| - |z_plasma| of the joint model (12b), > 0 when CSF
# is the more strongly associated fluid; per outcome, Early, Core, Late (up or down) and Other:
# median s, 95% percentile bootstrap CI (2,000 resamples of proteins), share with s > 0, and
# each group against Other (Wilcoxon, two-sided, uncorrected) -> 12f_outcome_direction.csv.
# Example proteins (Fig. 6c, 1208-N3): among the A/T-stage proteins, one per lead-signal group
# (divergent with the signal detected in CSF, divergent detected in plasma, shared), the one
# with the largest |z| for cognitive decline (mPACC) or progression (AD-CI).
# Writes output/12f_pathology_proteins.csv, 12f_tests.csv, 12f_outcome_tests.csv,
# 12f_outcome_direction.csv, 12f_examples.csv.
# Usage (repo root): Rscript code/09_statistical_analysis/12f_pathology_proteins.R

suppressPackageStartupMessages(library(data.table))
OUT_DIR <- "output"
XLSX <- "ref/pichetbinette_nn_2024_supp/MOESM3.xlsx"   # 41593_2024_1737_MOESM3_ESM.xlsx
if (!file.exists(XLSX)) stop("missing ", XLSX)
rx <- function(sheet, skip) as.data.table(suppressMessages(
  readxl::read_excel(XLSX, sheet, skip = skip, col_names = FALSE)))

st1 <- rx("ST1_Fig2-5", 3)[!is.na(...1)]      # all analysed proteins (first column: gene)
st5 <- rx("ST5_Fig3-4", 4)[!is.na(...1)]      # the 128 differentially abundant proteins
# Matched on the Olink assay, not the gene symbol (2026-11-13): the study used the same
# BioFINDER-2 CSF Olink data, and its "Olink with Panel" ID is our CSF assay without the
# "_o<k>csf" suffix. Symbols missed renamed genes (our CD97, PVRL4, ATPIF1, SPG20 are its
# ADGRE5, NECTIN4, ATP5IF1, SPART).
dap <- unique(st5[, .(olink_id = ...2, category = ...3)])
stopifnot(uniqueN(dap$olink_id) == 128, !anyDuplicated(dap$olink_id),
          setequal(dap$category, c("Early", "Core", "Late - Upregulated", "Late - Downregulated")),
          all(dap$olink_id %in% st1$...2))
dap[, category := c(Early = "Early", Core = "Core", `Late - Upregulated` = "Late, up",
                    `Late - Downregulated` = "Late, down")[category]]

pr <- fread(file.path(OUT_DIR, "12b_protein_summary.csv"))
n0 <- nrow(pr)
csf_id <- unique(fread(file.path(OUT_DIR, "00_kept_assays.csv"))[fluid == "CSF",
  .(ensembl_gene_id, olink_id = sub("_o[0-9]+csf$", "", protein_assay))])
stopifnot(!anyDuplicated(csf_id$ensembl_gene_id))
pr <- merge(pr, csf_id, by = "ensembl_gene_id")
stopifnot(nrow(pr) == n0)
pr <- pr[olink_id %in% st1$...2]
pr <- merge(pr, dap, by = "olink_id", all.x = TRUE)
stopifnot(nrow(pr) == uniqueN(pr$ensembl_gene_id))
pr[is.na(category), category := "Other"]
message(sprintf("%d of %d clinical proteins measured by Pichet Binette et al.; %d in a category",
                nrow(pr), n0, pr[category != "Other", .N]))
GROUPS <- list(`Any category` = c("Early", "Core", "Late, up", "Late, down"), Early = "Early", Core = "Core",
               `Late, up` = "Late, up", `Late, down` = "Late, down", `Late (up or down)` = c("Late, up", "Late, down"))

# ---- genetic effect difference G by group ------------------------------------------------------
oth <- pr[category == "Other"]
tests <- rbindlist(lapply(names(GROUPS), function(g) { x <- pr[category %in% GROUPS[[g]]]
  data.table(group = g, n = nrow(x), n_other = nrow(oth), median_G = median(x$G),
             median_G_other = median(oth$G), p_G = wilcox.test(x$G, oth$G)$p.value) }))
print(tests, digits = 3)

# ---- clinical association difference |z|, per outcome --------------------------------------------
zcols <- grep(": ", names(pr), value = TRUE)
stopifnot(length(zcols) == 8)
zl <- melt(pr[, c("ensembl_gene_id", "category", zcols), with = FALSE], id.vars = c("ensembl_gene_id", "category"),
           variable.name = "key", value.name = "z", variable.factor = FALSE)[!is.na(z)]
zl[, `:=`(analysis = sub(": .*", "", key), outcome = sub("^[^:]*: ", "", key), absz = abs(z))]
ot <- rbindlist(lapply(names(GROUPS), function(g) zl[, {
  a <- absz[category %in% GROUPS[[g]]]; o <- absz[category == "Other"]
  .(group = g, n = length(a), median_absz = median(a), median_absz_other = median(o),
    p_vs_other = wilcox.test(a, o)$p.value)
}, by = .(analysis, outcome)]))
le <- zl[, .(p_late_vs_early = wilcox.test(absz[category %like% "^Late"], absz[category == "Early"])$p.value),
         by = .(analysis, outcome)]
ot <- merge(ot, le, by = c("analysis", "outcome"))
print(ot[, .(analysis, outcome, group, n, median_absz = round(median_absz, 2), p_vs_other = signif(p_vs_other, 2))])

# ---- direction: which fluid carries the association, per outcome -------------------------------
sw <- fread(file.path(OUT_DIR, "12b_protein_direction.csv"))
scols <- grep(": ", names(sw), value = TRUE)
stopifnot(setequal(scols, zcols), !anyDuplicated(sw$ensembl_gene_id))
sl <- melt(sw[, c("ensembl_gene_id", scols), with = FALSE], id.vars = "ensembl_gene_id",
           variable.name = "key", value.name = "s", variable.factor = FALSE)[!is.na(s)]
sl <- merge(sl, pr[, .(ensembl_gene_id, category)], by = "ensembl_gene_id")   # proteins the study measured
stopifnot(sl[, uniqueN(ensembl_gene_id)] == nrow(pr))
sl[, `:=`(analysis = sub(": .*", "", key), outcome = sub("^[^:]*: ", "", key))]
DIR_GROUPS <- c(GROUPS[c("Early", "Core", "Late (up or down)")], list(Other = "Other"))
boot_ci <- function(x, B = 2000) quantile(replicate(B, median(sample(x, replace = TRUE))), c(0.025, 0.975), names = FALSE)
set.seed(20261212)
dr <- rbindlist(lapply(names(DIR_GROUPS), function(g) sl[, {
  a <- s[category %in% DIR_GROUPS[[g]]]; o <- s[category == "Other"]; ci <- boot_ci(a)
  .(group = g, n = length(a), median_s = median(a), lo = ci[1], hi = ci[2], share_csf = mean(a > 0),
    p_vs_other = if (g == "Other") NA_real_ else wilcox.test(a, o)$p.value)
}, by = .(analysis, outcome)]))
stopifnot(nrow(dr) == length(DIR_GROUPS) * length(scols))
print(dr[, .(analysis, outcome, group, n, median_s = round(median_s, 2), lo = round(lo, 2), hi = round(hi, 2),
             p_vs_other = signif(p_vs_other, 2))])

# ---- example proteins ---------------------------------------------------------------------------
ex <- pr[category != "Other"]
ex[, example_group := fcase(class == "effect-specific" & disc_fluid == "CSF", "Divergent, CSF signal",
                            class == "effect-specific" & disc_fluid == "Plasma", "Divergent, plasma signal",
                            class == "shared", "Shared", default = NA_character_)]
ex[, max_absz_clin := pmax(abs(`longitudinal: mPACC`), abs(`progression: AD-CI`), na.rm = TRUE)]
ex <- ex[!is.na(example_group)][order(-max_absz_clin)][, .SD[1], by = example_group]
stopifnot(nrow(ex) == 3)
ka <- fread(file.path(OUT_DIR, "00_kept_assays.csv"))
ka <- dcast(ka[ensembl_gene_id %in% ex$ensembl_gene_id], ensembl_gene_id ~ fluid, value.var = "protein_assay")
ex <- merge(ex, ka[, .(ensembl_gene_id, csf_assay = CSF, plasma_assay = Plasma)], by = "ensembl_gene_id")
stopifnot(nrow(ex) == 3, !anyNA(ex$csf_assay), !anyNA(ex$plasma_assay))
ex <- ex[order(match(example_group, c("Divergent, CSF signal", "Divergent, plasma signal", "Shared")))]
print(ex[, .(example_group, gene, category, G = round(G, 1), max_absz_clin = round(max_absz_clin, 1))])

fwrite(pr[, c("gene", "ensembl_gene_id", "category", "class", "disc_fluid", "G"), with = FALSE],
       file.path(OUT_DIR, "12f_pathology_proteins.csv"))
fwrite(tests, file.path(OUT_DIR, "12f_tests.csv"))
fwrite(ot, file.path(OUT_DIR, "12f_outcome_tests.csv"))
fwrite(dr, file.path(OUT_DIR, "12f_outcome_direction.csv"))
fwrite(ex[, .(example_group, gene, ensembl_gene_id, csf_assay, plasma_assay, category, class, disc_fluid, G, max_absz_clin)],
       file.path(OUT_DIR, "12f_examples.csv"))
for (f in c("12f_pathology_proteins.csv", "12f_tests.csv", "12f_outcome_tests.csv", "12f_outcome_direction.csv",
           "12f_examples.csv"))
  if (!file.exists(file.path(OUT_DIR, f))) stop("not written: ", f)
message("12f done")
