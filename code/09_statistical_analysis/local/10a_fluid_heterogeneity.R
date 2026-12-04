#!/usr/bin/env Rscript
# LOCAL (individual-level data). Paired CSF-plasma genetic effects (docs/pipeline.md, 10a).
# Every distinct signal of a protein assayed in both fluids is tested in CSF and in
# plasma in the same participants, and the difference is tested directly. Both fluids
# share one design matrix X = [G, age, sex, pc1-10, mean_protein of both panels], so
# lm(csf - plasma ~ X) gives beta_csf - beta_plasma exactly, and its SE carries the
# within-person correlation of the two measurements without a mixed model.
#
# Effects are on the INT scale of each fluid (the GWAS phenotype). A difference in
# standardized effect can also come from a difference in non-genetic variance, and
# CSF Explore 3072 vs plasma Explore HT can differ by assay; see docs/pipeline.md.
#
# Sensitivity runs (review 1121-N8; the default run is unchanged):
#   SCALE=npx   NPX (log2) values instead of INT. Extra noise in one fluid then widens
#               that fluid's SE but does not shrink its beta, so a difference is not
#               produced by the two fluids' different non-genetic variance.
#   COHORT=bf1  the same BF2 signals tested in BioFINDER-1, where both fluids were
#               measured on Explore HT (o6csf, o7plasma), so CSF and plasma share one
#               assay version. BF1 covariates and genotypes; IID stands in for sid.
#
# Writes summary statistics only (PILOT=1: 20 signals, to tmp/proteogenomic_database/ instead):
#   output/10a_fluid_heterogeneity.csv                    one row per signal (default)
#   output/10a_fluid_heterogeneity_<cohort>_<scale>.csv   a sensitivity run
#
# Usage (repo root, with the individual-level data; plink2 on PATH):
#   PILOT=1 Rscript code/09_statistical_analysis/local/10a_fluid_heterogeneity.R
#           Rscript code/09_statistical_analysis/local/10a_fluid_heterogeneity.R
#   SCALE=npx COHORT=bf1 Rscript code/09_statistical_analysis/local/10a_fluid_heterogeneity.R

suppressPackageStartupMessages(library(data.table))
for (pkg in c("readxl"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("R package '", pkg, "' is not installed")
source("code/09_statistical_analysis/lib/local_data.R")

PILOT   <- Sys.getenv("PILOT") == "1"
SCALE   <- Sys.getenv("SCALE", "int")
COHORT  <- Sys.getenv("COHORT", "bf2")
if (!SCALE %in% c("int", "npx")) stop("SCALE must be int or npx")
if (!COHORT %in% c("bf2", "bf1")) stop("COHORT must be bf2 or bf1")
DEFAULT <- SCALE == "int" && COHORT == "bf2"
SUFFIX  <- if (DEFAULT) "" else paste0("_", COHORT, "_", SCALE)
SIGN_MIN <- c(bf2 = 0.95, bf1 = 0.85)[[COHORT]]   # non-default runs: discovery-fluid sign vs the BF2 GWAS
message(sprintf("10a: COHORT = %s, SCALE = %s%s", COHORT, SCALE, if (DEFAULT) " (default run)" else ""))
OUT_DIR <- if (PILOT) "tmp/proteogenomic_database" else "output"
PCS     <- paste0("pc", 1:10)
FDR_MAX <- 0.05
N_MIN   <- 100     # paired participants below this: not tested
R_MIN   <- 0.95    # GWAS-beta reproduction the run must reach
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)   # a clean worktree has no tmp/ (r041)

# ---- signals ----------------------------------------------------------------
if (COHORT == "bf2") {
  kept <- fread("output/00_kept_assays.csv")
} else {
  # BF1: Explore HT in both fluids, one assay per gene and fluid (the largest N);
  # multi-gene assays are left out, as their pairing is ambiguous.
  ae <- fread("info/bf_protein/ensg/assay_ensg.csv")[cohort == COHORT & tag %in% c("ExploreHT_o6csf", "ExploreHT_o7plasma") &
                                                    !grepl(",", ensembl_gene_id)]
  ae[, `:=`(fluid = fifelse(tag == "ExploreHT_o6csf", "CSF", "Plasma"), platform = "Olink")]
  setorder(ae, fluid, ensembl_gene_id, -N)
  kept <- unique(ae, by = c("fluid", "ensembl_gene_id"))
}
csf  <- kept[fluid == "CSF", .(ensembl_gene_id, csf_assay = protein_assay, csf_tag = tag,
                               csf_platform = platform)]
pl   <- kept[fluid == "Plasma", .(ensembl_gene_id, plasma_assay = protein_assay, plasma_tag = tag)]
if (anyDuplicated(csf$ensembl_gene_id) || anyDuplicated(pl$ensembl_gene_id))
  stop("assay table is not one assay per protein per fluid")
pairs_assay <- merge(csf, pl, by = "ensembl_gene_id")
message(sprintf("proteins assayed in both fluids (%s): %d", COHORT, nrow(pairs_assay)))

sig <- atlas_signals()[ensembl_gene_id %in% pairs_assay$ensembl_gene_id]
if (COHORT != "bf2") {
  # The signal classes rest on BF2's sharing call, which exists only for proteins assayed
  # in both fluids in BF2; a BF1 pair whose protein BF2 measured in one fluid has none
  # (r037: the run stopped at the guard below).
  k2 <- fread("output/00_kept_assays.csv")
  both_bf2 <- intersect(k2[fluid == "CSF", ensembl_gene_id], k2[fluid == "Plasma", ensembl_gene_id])
  n_before <- nrow(sig)
  sig <- sig[ensembl_gene_id %in% both_bf2]
  message(sprintf("%s: %d signals of proteins assayed in both fluids in both cohorts; %d left out (BF2 measured one fluid)",
                  COHORT, nrow(sig), n_before - nrow(sig)))
}
# A lead SNP called in both fluids for the same protein is one test; it keeps the CSF
# row's effect allele and is labelled discovered in both.
sig[, n_fl := uniqueN(fluid), by = .(ensembl_gene_id, snp)]
setorder(sig, ensembl_gene_id, snp, fluid)
sig <- unique(sig, by = c("ensembl_gene_id", "snp"))
sig[, disc_fluid := fifelse(n_fl == 2, "both", fluid)]
n0 <- nrow(sig)
sig <- merge(sig, pairs_assay, by = "ensembl_gene_id")
if (nrow(sig) != n0) stop("assay pairing changed the signal count")
if (anyNA(sig$shared)) stop("signals of proteins assayed in both fluids without a sharing call")
if (PILOT) sig <- rbind(head(sig[fluid == "CSF"], 10), head(sig[fluid == "Plasma"], 10))
message(sprintf("signals tested: %d (%d CSF, %d plasma, %d in both)%s", nrow(sig),
                sig[disc_fluid == "CSF", .N], sig[disc_fluid == "Plasma", .N],
                sig[disc_fluid == "both", .N], if (PILOT) " [PILOT]" else ""))

# ---- data -------------------------------------------------------------------
# One counted allele per SNP; a SNP that leads two proteins with different effect
# alleles is flipped per signal.
sigdose <- signal_dosages(sig, paste0(if (PILOT) "10a_dosage_pilot" else "10a_dosage", if (COHORT == "bf2") "" else paste0("_", COHORT)),
                          max_missing = if (COHORT == "bf2") 0.005 else 0.02, pfile = PFILE_OF(COHORT),
                          work_dir = WORK_DIR)
sig <- sigdose$sig; dose <- sigdose$dose

cov <- load_covar(COHORT)
miss <- setdiff(PCS, names(cov))
if (length(miss)) stop(COVAR_OF(COHORT), " lacks ", paste(miss, collapse = ", "))
prot_info <- unique(rbind(sig[, .(protein_assay = csf_assay, panel_tag = csf_tag)],
                          sig[, .(protein_assay = plasma_assay, panel_tag = plasma_tag)]))
pv  <- load_proteins(prot_info, cov, COHORT, transform = if (SCALE == "npx") identity else int)
dat <- merge(cov, pv, by = "sid")
n0 <- nrow(dat)
dat <- merge(dat, dose, by = "IID", all.x = TRUE)
if (nrow(dat) != n0) stop("dosage merge changed the row count")
message(sprintf("analysis table: %d participants; %d without dosages", nrow(dat),
                sum(is.na(dat[[names(dose)[2]]]))))

# ---- models -----------------------------------------------------------------

g_row <- function(y, g, X) {
  cf <- summary(lm(y ~ g + X))$coefficients
  if (rownames(cf)[2] != "g") stop("SNP term dropped from the model")
  cf[2, c(1, 2, 4)]
}

fit_one <- function(r) {
  g <- dat[[r$snp]]
  if (r$flip) g <- 2 - g
  yc <- dat[[r$csf_assay]]
  yp <- dat[[r$plasma_assay]]
  covs <- unique(c("age", "sex", PCS, protein_covars(r$csf_tag, cov),
                   protein_covars(r$plasma_tag, cov)))
  X <- cov_matrix(dat, covs)
  # Reproduction check: the discovery fluid on its full GWAS sample, GWAS covariates.
  y_disc <- if (r$fluid == "CSF") yc else yp
  covs_disc <- unique(c("age", "sex", PCS, protein_covars(if (r$fluid == "CSF") r$csf_tag else r$plasma_tag, cov)))
  Xd <- cov_matrix(dat, covs_disc)
  okd <- complete.cases(g, y_disc, Xd)
  b_full <- g_row(y_disc[okd], g[okd], Xd[okd, , drop = FALSE])[1]

  ok <- complete.cases(g, yc, yp, X)
  out <- data.table(n_full_disc = sum(okd), beta_full_disc = b_full, n_paired = sum(ok))
  if (sum(ok) < N_MIN) return(out)
  g <- g[ok]; X <- X[ok, , drop = FALSE]
  c_ <- g_row(yc[ok], g, X)
  p_ <- g_row(yp[ok], g, X)
  d_ <- g_row(yc[ok] - yp[ok], g, X)
  out[, `:=`(eaf = mean(g) / 2,
             beta_csf = c_[1], se_csf = c_[2], p_csf = c_[3],
             beta_plasma = p_[1], se_plasma = p_[2], p_plasma = p_[3],
             delta = d_[1], se_delta = d_[2], p_het = d_[3],
             resid_r = cor(resid(lm(yc[ok] ~ X)), resid(lm(yp[ok] ~ X))))]
  if (abs(out$delta - (out$beta_csf - out$beta_plasma)) > 1e-8)
    stop("delta != beta_csf - beta_plasma for ", r$cs_key, ": design matrices differ")
  out
}

t0 <- Sys.time()
res <- rbindlist(lapply(seq_len(nrow(sig)), function(i) {
  if (i %% 200 == 0) message(sprintf("  %d / %d signals", i, nrow(sig)))
  cbind(sig[i, .(cs_key, gene, ensembl_gene_id, csf_assay, plasma_assay, csf_platform,
                 fluid, disc_fluid, is_cis, shared, apoe_region, snp, chr, pos, ea,
                 beta_gwas = beta)],
        fit_one(sig[i]))
}), fill = TRUE)
message(sprintf("fitted in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- checks -----------------------------------------------------------------
r_rep <- cor(res$beta_full_disc, res$beta_gwas, use = "complete.obs")
sign_rep <- mean(sign(res$beta_full_disc) == sign(res$beta_gwas), na.rm = TRUE)
message(sprintf("GWAS-beta reproduction: r = %.3f, same sign %.1f%% (%d signals)",
                r_rep, 100 * sign_rep, sum(!is.na(res$beta_full_disc))))
# The default run must reproduce the GWAS betas. A sensitivity run is on another scale or
# cohort, so only the sign can be held to: a low agreement means an allele or sample bug.
if (DEFAULT && !(r_rep > R_MIN)) stop("GWAS betas not reproduced (r = ", round(r_rep, 3), " <= ", R_MIN,
                                      "): samples, alleles or transform differ from the GWAS")
if (!DEFAULT && !(sign_rep > SIGN_MIN)) stop("discovery-fluid sign agrees with the BF2 GWAS for only ",
                                             round(100 * sign_rep, 1), "% (< ", 100 * SIGN_MIN, "%)")
message(sprintf("signals with < %d paired participants (not tested): %d",
                N_MIN, res[n_paired < N_MIN, .N]))

# ---- classes ----------------------------------------------------------------
# BH over the signals outside APOE +- 1 Mb only, the set every consumer reads; inside it
# fdr_het stays NA, as fdr_int in 10b (code review 2026-10-30, R11: with the 29 APOE
# signals in the family, VWA1 plasma sat at 0.0501).
res[, fdr_het := NA_real_]
res[apoe_region == FALSE, fdr_het := p.adjust(p_het, "BH")]
# The effect in the fluid where the signal was not discovered, on the discovery
# fluid's direction.
res[, `:=`(
  beta_disc  = fifelse(fluid == "CSF", beta_csf, beta_plasma),
  beta_other = fifelse(fluid == "CSF", beta_plasma, beta_csf),
  se_other   = fifelse(fluid == "CSF", se_plasma, se_csf),
  p_other    = fifelse(fluid == "CSF", p_plasma, p_csf))]
res[, same_dir := sign(beta_other) == sign(beta_disc)]
res[, other_ci_has_0 := abs(beta_other) < qnorm(0.975) * se_other]
# %in% TRUE throughout: an NA comparison must not fall through to a class.
res[, class := fcase(
  apoe_region == TRUE, "APOE region",
  is.na(p_het), "not tested",
  disc_fluid == "both" | shared %in% TRUE, "shared",
  (fdr_het < FDR_MAX) %in% TRUE & (other_ci_has_0 | !same_dir) %in% TRUE, "effect-specific",
  (fdr_het < FDR_MAX) %in% TRUE & same_dir %in% TRUE & !other_ci_has_0 %in% TRUE, "attenuated",
  same_dir %in% TRUE & (p_other < 0.05) %in% TRUE & (fdr_het >= FDR_MAX) %in% TRUE, "detection-limited",
  default = "unresolved")]

# Shared signals can still differ in size between fluids; het_sig splits them.
res[, het_sig := (fdr_het < FDR_MAX) %in% TRUE]
res[apoe_region == TRUE, het_sig := NA]   # not tested, like fdr_het (not "not heterogeneous")
res[, signal := fifelse(is_cis, "cis", "trans")]
print(dcast(res[apoe_region == FALSE], disc_fluid + signal ~ class,
            value.var = "cs_key", fun.aggregate = length))

f_res  <- file.path(OUT_DIR, paste0("10a_fluid_heterogeneity", SUFFIX, ".csv"))
fwrite(res, f_res)
if (!file.exists(f_res)) stop("not written: ", f_res)
message("10a done: ", nrow(res), " signals -> ", f_res)
