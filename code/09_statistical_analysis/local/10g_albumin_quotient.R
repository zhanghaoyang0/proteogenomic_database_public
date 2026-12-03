#!/usr/bin/env Rscript
# LOCAL (individual-level data). Does barrier permeability shape how CSF follows plasma? (review 1121-N3)
# For each protein assayed in both fluids in BioFINDER-2, in participants with the CSF/plasma
# albumin quotient (QAlb):
#   main         CSF ~ plasma + qalb + age + sex
#   sensitivity  the same + mean_protein of both panels (the GWAS covariate; suffix _pm)
# with every variable on the project's INT scale (proteins as in the GWAS, and QAlb too). The
# qalb term asks whether CSF levels rise with permeability at a given plasma level. Passive
# transfer is additive on a log scale, so no plasma x qalb term (dropped 2026-11-29). The panel
# mean is not in the main model: a leakier barrier raises CSF total protein and so likely the
# CSF panel mean, and adjusting for it would remove the QAlb effect shared by all proteins
# (the panel-mean-QAlb correlations are logged). Both fits use the same participants.
# No genotypes: this is about the fluids, not about the pQTLs.
#
# Writes per-protein summary statistics only (PILOT=1: 20 proteins, to tmp/proteogenomic_database/):
#   output/10g_albumin_quotient.csv
#
# Usage (repo root, with the individual-level data):
#   PILOT=1 Rscript code/09_statistical_analysis/local/10g_albumin_quotient.R
#           Rscript code/09_statistical_analysis/local/10g_albumin_quotient.R

suppressPackageStartupMessages(library(data.table))
for (pkg in c("readxl"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("R package '", pkg, "' is not installed")
source("code/09_statistical_analysis/lib/local_data.R")

PILOT   <- Sys.getenv("PILOT") == "1"
OUT_DIR <- if (PILOT) "tmp/proteogenomic_database" else "output"
# BF2 holds QAlb in csf_p_albumin_ratio (2,465 of 2,871 baseline rows, handoff r040);
# CSF_plasma_Albumin_ratio is filled only for BF1 sub-studies.
QALB_COL <- "csf_p_albumin_ratio"
N_MIN   <- 200                           # participants with both fluids and QAlb, below: not fitted
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)   # a clean worktree has no tmp/ (r041)

# ---- QAlb at the BF2 baseline visit ----------------------------------------------
hdr <- names(fread(PET_X, nrows = 0))
if (!QALB_COL %in% hdr) stop(PET_X, " has no column ", QALB_COL)
q <- fread(PET_X, select = c("sid", "Study", "Visit", "excluded", QALB_COL),
           colClasses = list(character = "sid"), showProgress = FALSE)
setnames(q, QALB_COL, "qalb_raw")
q[, sid := norm_id(sid)]
q <- q[Study == "BF2" & !excluded %in% 1 & as.numeric(Visit) == 0]
if (anyDuplicated(q$sid)) stop("several BF2 baseline rows per sid in ", PET_X)
q[, qalb_raw := suppressWarnings(as.numeric(qalb_raw))]
n_nonpos <- q[qalb_raw <= 0, .N]
if (n_nonpos) message(n_nonpos, " QAlb values <= 0 set to NA")
q[qalb_raw <= 0, qalb_raw := NA]
q <- q[!is.na(qalb_raw)]
if (nrow(q) < 500) stop("only ", nrow(q), " BF2 baseline participants with QAlb")
q[, qalb := int(qalb_raw)]   # rank-based INT, as for every protein and phenotype (code/lib/ids.R)
message(sprintf("QAlb: %d BF2 baseline participants, median %.2f (IQR %.2f-%.2f)", nrow(q),
                median(q$qalb_raw), quantile(q$qalb_raw, 0.25), quantile(q$qalb_raw, 0.75)))

# ---- proteins assayed in both fluids (the 10a pairs) --------------------------------
kept <- fread("output/00_kept_assays.csv")
pairs <- merge(kept[fluid == "CSF", .(ensembl_gene_id, gene, csf_assay = protein_assay, csf_tag = tag)],
               kept[fluid == "Plasma", .(ensembl_gene_id, plasma_assay = protein_assay, plasma_tag = tag)],
               by = "ensembl_gene_id")
if (anyDuplicated(pairs$ensembl_gene_id)) stop("00_kept_assays.csv is not one assay per protein per fluid")
if (PILOT) pairs <- head(pairs, 20)
message(sprintf("proteins assayed in both fluids: %d%s", nrow(pairs), if (PILOT) " [PILOT]" else ""))

cov <- load_covar()
prot_info <- unique(rbind(pairs[, .(protein_assay = csf_assay, panel_tag = csf_tag)],
                          pairs[, .(protein_assay = plasma_assay, panel_tag = plasma_tag)]))
pv  <- load_proteins(prot_info, cov)
dat <- merge(merge(cov, pv, by = "sid"), q[, .(sid, qalb)], by = "sid")
message(sprintf("analysis table: %d participants with covariates, proteins and QAlb", nrow(dat)))

# Does the CSF panel mean rise with QAlb? (the reason it is left out of the main model)
for (tg in unique(pairs$csf_tag)) {
  mp <- paste0("mean_protein_", tg)
  if (mp %in% names(dat))
    message(sprintf("cor(%s, QAlb) = %.3f (n = %d)", mp, cor(dat[[mp]], dat$qalb, use = "complete.obs"),
                    dat[!is.na(get(mp)) & !is.na(qalb), .N]))
}

# ---- models -------------------------------------------------------------------------
term <- function(cf, nm) if (nm %in% rownames(cf)) cf[nm, c(1, 2, 4)] else rep(NA_real_, 3)
fit_one <- function(r) {
  yc <- dat[[r$csf_assay]]; yp <- dat[[r$plasma_assay]]; qa <- dat$qalb
  X  <- cov_matrix(dat, c("age", "sex"))
  Xp <- cov_matrix(dat, unique(c(protein_covars(r$csf_tag, cov), protein_covars(r$plasma_tag, cov))))
  ok <- complete.cases(yc, yp, qa, Xp)
  out <- data.table(n = sum(ok))
  if (sum(ok) < N_MIN) return(out)
  yc <- yc[ok]; yp <- yp[ok]; qa <- qa[ok]; X <- X[ok, , drop = FALSE]; Xp <- Xp[ok, , drop = FALSE]
  cf  <- summary(lm(yc ~ yp + qa + X))$coefficients
  cfp <- summary(lm(yc ~ yp + qa + Xp))$coefficients
  b_p <- term(cf, "yp"); b_q <- term(cf, "qa"); b_qp <- term(cfp, "qa")
  if (anyNA(b_q) || anyNA(b_qp)) stop("qalb term dropped for ", r$csf_assay)
  # partial CSF-plasma correlation after age and sex
  rc <- resid(lm(yc ~ X)); rp <- resid(lm(yp ~ X))
  out[, `:=`(b_plasma = b_p[1], b_qalb = b_q[1], se_qalb = b_q[2], p_qalb = b_q[3],
             b_qalb_pm = b_qp[1], se_qalb_pm = b_qp[2], p_qalb_pm = b_qp[3], r_all = cor(rc, rp))]
  out
}

t0 <- Sys.time()
res <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  if (i %% 200 == 0) message(sprintf("  %d / %d proteins", i, nrow(pairs)))
  cbind(pairs[i, .(ensembl_gene_id, gene, csf_assay, plasma_assay)], fit_one(pairs[i]))
}), fill = TRUE)
message(sprintf("fitted in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (res[!is.na(p_qalb), .N] == 0) stop("no protein fitted")
res[!is.na(p_qalb),    fdr_qalb    := p.adjust(p_qalb, "BH")]
res[!is.na(p_qalb_pm), fdr_qalb_pm := p.adjust(p_qalb_pm, "BH")]

message(sprintf("fitted %d of %d proteins (n >= %d); qalb FDR < 0.05: main %d (positive %d), with panel mean %d (positive %d)",
                res[!is.na(p_qalb), .N], nrow(res), N_MIN,
                res[fdr_qalb < 0.05, .N], res[fdr_qalb < 0.05 & b_qalb > 0, .N],
                res[fdr_qalb_pm < 0.05, .N], res[fdr_qalb_pm < 0.05 & b_qalb_pm > 0, .N]))
message(sprintf("median b_qalb: main %.3f, with panel mean %.3f; median partial CSF-plasma r %.3f",
                median(res$b_qalb, na.rm = TRUE), median(res$b_qalb_pm, na.rm = TRUE), median(res$r_all, na.rm = TRUE)))

f_res <- file.path(OUT_DIR, "10g_albumin_quotient.csv")
fwrite(res, f_res)
if (!file.exists(f_res)) stop("not written: ", f_res)
message("10g done: ", nrow(res), " proteins -> ", f_res)
