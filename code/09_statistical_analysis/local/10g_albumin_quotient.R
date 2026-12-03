#!/usr/bin/env Rscript
# LOCAL (Mac). Does barrier permeability shape how CSF follows plasma? (review 1121-N3)
# For each protein assayed in both fluids in BioFINDER-2, in participants with the CSF/plasma
# albumin quotient (QAlb):
#   CSF ~ plasma * qalb + age + sex + mean_protein of both panels
# with every variable on the project's INT scale (proteins as in the GWAS, and QAlb too). The plasma x qalb
# term asks whether CSF tracks plasma more closely when the barrier is more permeable; the
# qalb term whether CSF levels rise with permeability at a given plasma level. The partial
# CSF-plasma correlation is also given below and above the QAlb median.
# No genotypes: this is about the fluids, not about the pQTLs.
#
# Writes per-protein summary statistics only (PILOT=1: 20 proteins, to tmp/proteogenomic_database/):
#   output/10g_albumin_quotient.csv
#
# Usage (repo root, Mac):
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

# ---- models -------------------------------------------------------------------------
term <- function(cf, nm) if (nm %in% rownames(cf)) cf[nm, c(1, 2, 4)] else rep(NA_real_, 3)
fit_one <- function(r) {
  yc <- dat[[r$csf_assay]]; yp <- dat[[r$plasma_assay]]; qa <- dat$qalb
  X <- cov_matrix(dat, unique(c(protein_covars(r$csf_tag, cov), protein_covars(r$plasma_tag, cov))))
  ok <- complete.cases(yc, yp, qa, X)
  out <- data.table(n = sum(ok))
  if (sum(ok) < N_MIN) return(out)
  yc <- yc[ok]; yp <- yp[ok]; qa <- qa[ok]; X <- X[ok, , drop = FALSE]
  cf <- summary(lm(yc ~ yp * qa + X))$coefficients
  b_p <- term(cf, "yp"); b_q <- term(cf, "qa"); b_i <- term(cf, "yp:qa")
  if (anyNA(b_i)) stop("plasma x qalb term dropped for ", r$csf_assay)
  # partial CSF-plasma correlation after the covariates, below and above the QAlb median
  rc <- resid(lm(yc ~ X)); rp <- resid(lm(yp ~ X)); hi <- qa > median(qa)
  out[, `:=`(b_plasma = b_p[1], b_qalb = b_q[1], se_qalb = b_q[2], p_qalb = b_q[3],
             b_int = b_i[1], se_int = b_i[2], p_int = b_i[3],
             r_all = cor(rc, rp), r_low = cor(rc[!hi], rp[!hi]), r_high = cor(rc[hi], rp[hi]))]
  out
}

t0 <- Sys.time()
res <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  if (i %% 200 == 0) message(sprintf("  %d / %d proteins", i, nrow(pairs)))
  cbind(pairs[i, .(ensembl_gene_id, gene, csf_assay, plasma_assay)], fit_one(pairs[i]))
}), fill = TRUE)
message(sprintf("fitted in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (res[!is.na(p_int), .N] == 0) stop("no protein fitted")
res[!is.na(p_qalb), fdr_qalb := p.adjust(p_qalb, "BH")]
res[!is.na(p_int),  fdr_int  := p.adjust(p_int, "BH")]

message(sprintf("fitted %d of %d proteins (n >= %d); FDR < 0.05: qalb %d (positive %d), plasma x qalb %d (positive %d)",
                res[!is.na(p_int), .N], nrow(res), N_MIN,
                res[fdr_qalb < 0.05, .N], res[fdr_qalb < 0.05 & b_qalb > 0, .N],
                res[fdr_int < 0.05, .N], res[fdr_int < 0.05 & b_int > 0, .N]))
message(sprintf("median partial CSF-plasma r: all %.3f, QAlb below median %.3f, above %.3f",
                median(res$r_all, na.rm = TRUE), median(res$r_low, na.rm = TRUE), median(res$r_high, na.rm = TRUE)))

f_res <- file.path(OUT_DIR, "10g_albumin_quotient.csv")
fwrite(res, f_res)
if (!file.exists(f_res)) stop("not written: ", f_res)
message("10g done: ", nrow(res), " proteins -> ", f_res)
