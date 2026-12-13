#!/usr/bin/env Rscript
# LOCAL (individual-level data). GWAS of the global protein level in each fluid and of the
# CSF/plasma albumin quotient (review 1208-N4: is there an upstream mechanism under genetic
# control that shifts a range of proteins, e.g. blood-CSF transport?).
# Every protein GWAS adjusts for its panel's mean protein level, which absorbs a shift shared
# by many proteins, so the per-protein analyses cannot see such a mechanism. These traits test
# that shared component directly. A locus for it would also be where the adjustment can create
# opposite-sign trans associations (adjusting for a heritable covariate; Aschard 2015), which
# the cluster checks against the trans hotspots.
#
# Traits, BF2 baseline, the protein-GWAS samples of bf2_covar.phe:
#   csf_global     mean of the eight Explore 3072 CSF sub-panel means (mean_protein_*_o2csf, the
#                  CSF GWAS covariates), each z-scored first so they weigh equally; all eight required
#   plasma_global  mean_protein_ExploreHT_o7plasma (the plasma GWAS covariate)
#   qalb           csf_p_albumin_ratio, as in 10g
#   plus the eight CSF sub-panel means one by one, for look-up at the leads only.
# plink2 --glm with the settings of code/03_pqtl_mapping/01_gwas_protein.sh: INT of every trait,
# covariates age, sex, pc1-pc10 (no mean protein), MAF 0.01, biallelic SNPs, GRCh37.
# Significant: P < 5e-8 / 3 (three primary traits). Leads: P < 1e-6, distance clumping in 1 Mb.
#
# Writes (PILOT=1: chromosome 22 only, everything to tmp/proteogenomic_database/):
#   ~/db/shared_data/gwas/bf2/raw/global_level/global.<trait>.glm.linear.zst  full summary statistics
#   output/15_global_level_gwas_summary.csv   per trait: N, variants, lambda_gc, min P, loci
#   output/15_global_level_gwas_leads.csv     each lead of a primary trait, looked up in every trait
#   output/15_global_level_manhattan.csv.gz   primary traits, variants with P < 1e-3 (for a figure)
#
# Usage (repo root, with the individual-level data; plink2 and zstd on PATH):
#   PILOT=1 Rscript code/09_statistical_analysis/local/15_global_level_gwas.R
#           Rscript code/09_statistical_analysis/local/15_global_level_gwas.R

suppressPackageStartupMessages(library(data.table))
source("code/09_statistical_analysis/lib/local_data.R")

PILOT      <- Sys.getenv("PILOT") == "1"
THREADS    <- Sys.getenv("THREADS", "6")
OUT_DIR    <- if (PILOT) "tmp/proteogenomic_database" else "output"
GWAS_OUT   <- if (PILOT) file.path(OUT_DIR, "15_pilot_gwas") else
                path.expand("~/db/shared_data/gwas/bf2/raw/global_level")
PHENO      <- file.path(WORK_DIR, "15_global_level.phe")   # individual-level: stays in secure_data
QALB_COL   <- "csf_p_albumin_ratio"
PLASMA_COL <- "mean_protein_ExploreHT_o7plasma"
PRIMARY    <- c("csf_global", "plasma_global", "qalb")
P_SIG      <- 5e-8 / length(PRIMARY)
P_LEAD     <- 1e-6
P_MANH     <- 1e-3
WINDOW     <- 1e6
COVARS     <- c("age", "sex", paste0("pc", 1:10))
for (b in c("plink2", "zstd")) if (Sys.which(b) == "") stop(b, " not on PATH")
for (d in c(OUT_DIR, GWAS_OUT, WORK_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- panel means from the GWAS covariate file -----------------------------------------
hdr <- names(fread(COVAR, nrows = 0))
fid <- intersect(c("#FID", "FID"), hdr)
if (length(fid) != 1 || !"IID" %in% hdr) stop(COVAR, ": expected one FID column and IID")
if (length(setdiff(COVARS, hdr))) stop(COVAR, " lacks ", paste(setdiff(COVARS, hdr), collapse = ", "))
csf_cols <- grep("^mean_protein_.*_o2csf$", hdr, value = TRUE)
if (length(csf_cols) != 8) stop("expected the 8 Explore 3072 CSF sub-panel means, found ", length(csf_cols))
if (!PLASMA_COL %in% hdr) stop(COVAR, " has no ", PLASMA_COL)
cov <- fread(COVAR, select = c(fid, "IID", csf_cols, PLASMA_COL),
             colClasses = list(character = c(fid, "IID")), showProgress = FALSE)
setnames(cov, fid, "FID")
if (anyDuplicated(cov$IID)) stop("duplicate IIDs in ", COVAR)
num <- c(csf_cols, PLASMA_COL)
cov[, (num) := lapply(.SD, function(v) suppressWarnings(as.numeric(v))), .SDcols = num]

m  <- as.matrix(cov[, ..csf_cols])
ok <- complete.cases(m)
if (sum(ok) < 1000) stop("only ", sum(ok), " samples with all 8 CSF sub-panel means")
r  <- cor(m[ok, ])[upper.tri(diag(8))]
message(sprintf("CSF sub-panel means: %d of %d samples have all 8 (any: %d); pairwise r median %.2f, range %.2f-%.2f",
                sum(ok), nrow(cov), sum(rowSums(!is.na(m)) > 0), median(r), min(r), max(r)))
cov[, csf_global := NA_real_]
cov[ok, csf_global := rowMeans(scale(m[ok, ]))]
cov[, plasma_global := get(PLASMA_COL)]

# ---- QAlb at the BF2 baseline visit (as 10g) ------------------------------------------
if (!QALB_COL %in% names(fread(PET_X, nrows = 0))) stop(PET_X, " has no column ", QALB_COL)
q <- fread(PET_X, select = c("sid", "Study", "Visit", "excluded", QALB_COL),
           colClasses = list(character = "sid"), showProgress = FALSE)
setnames(q, QALB_COL, "qalb")
q[, sid := norm_id(sid)]
q <- q[Study == "BF2" & !excluded %in% 1 & as.numeric(Visit) == 0]
if (anyDuplicated(q$sid)) stop("several BF2 baseline rows per sid in ", PET_X)
q[, qalb := suppressWarnings(as.numeric(qalb))]
q <- q[qalb > 0]   # drops NA and non-positive values
map <- fread(SID_IID, colClasses = "character")[, .(sid = norm_id(sid), iid_n = norm_iid(IID))]
if (anyDuplicated(map$sid) || anyDuplicated(map$iid_n)) stop("sid <-> IID map is not 1:1")
q <- merge(q[, .(sid, qalb)], map, by = "sid")
cov[, iid_n := norm_iid(IID)]
if (anyDuplicated(cov$iid_n)) stop("IIDs of ", COVAR, " collide after normalisation")
n0 <- nrow(cov)
cov <- merge(cov, q[, .(iid_n, qalb)], by = "iid_n", all.x = TRUE)
if (nrow(cov) != n0) stop("QAlb join changed the row count: ", n0, " -> ", nrow(cov))
if (sum(!is.na(cov$qalb)) < 1000) stop("only ", sum(!is.na(cov$qalb)), " GWAS samples with QAlb")

for (t in PRIMARY) message(sprintf("%s: %d samples with a value", t, sum(!is.na(cov[[t]]))))
cc <- cor(cov[, ..PRIMARY], use = "pairwise.complete.obs", method = "spearman")
message(sprintf("Spearman r: csf_global-plasma_global %.2f, csf_global-qalb %.2f, plasma_global-qalb %.2f",
                cc[1, 2], cc[1, 3], cc[2, 3]))

# ---- plink2: all traits in one pass --------------------------------------------------
lookup <- sub("^mean_protein_", "", csf_cols)
traits <- c(PRIMARY, lookup)
ph <- cov[, c("FID", "IID", PRIMARY, csf_cols), with = FALSE]
setnames(ph, c("FID", csf_cols), c("#FID", lookup))
# quote = FALSE: fwrite quoted the character FID and IID ("0"), and plink2 then matched no
# sample (Mac pilot, 2026-12-12); the IDs hold no tabs.
fwrite(ph, PHENO, sep = "\t", na = "NA", quote = FALSE)
rm(ph, m)

prefix <- file.path(GWAS_OUT, "global")
args <- c("--pfile", PFILE, "--no-input-missing-phenotype",
          "--pheno", PHENO, "--pheno-name", paste(traits, collapse = ","),
          "--pheno-quantile-normalize",
          "--covar", COVAR, "--covar-name", paste(COVARS, collapse = ","),
          "--covar-variance-standardize",
          "--glm", "zs", "hide-covar", "cols=chrom,pos,omitted,a1freq,nobs,beta,se,p", "omit-ref",
          "--snps-only", "just-acgt", "--maf", "0.01", "--geno", "0.05", "dosage", "--max-alleles", "2",
          "--threads", THREADS, "--memory", "10000", "--out", prefix)
if (PILOT) args <- c(args, "--chr", "22")
rc <- system2("plink2", args, stdout = FALSE)
if (rc != 0) stop("plink2 failed (exit ", rc, "); see ", prefix, ".log")
files <- setNames(paste0(prefix, ".", traits, ".glm.linear.zst"), traits)
bad <- names(files)[!file.exists(files) | file.size(files) == 0]
if (length(bad)) stop("plink2 wrote no output for: ", paste(bad, collapse = ", "))

read_glm <- function(t) {
  d <- fread(cmd = paste("zstd -dc", shQuote(files[[t]])), showProgress = FALSE,
             select = c("#CHROM", "POS", "ID", "A1", "A1_FREQ", "OBS_CT", "BETA", "SE", "P"))
  setnames(d, "#CHROM", "CHROM")
  d <- d[!is.na(P)]
  if (!nrow(d)) stop("no P values in ", files[[t]])
  d
}
clump <- function(d) {   # greedy: the smallest P, then drop everything within WINDOW of it
  d <- d[P < P_LEAD][order(P)]
  out <- d[0]
  while (nrow(d)) {
    top <- d[1]
    out <- rbind(out, top)
    d <- d[!(CHROM == top$CHROM & abs(POS - top$POS) <= WINDOW)]
  }
  out
}

# ---- pass 1, primary traits: leads and Manhattan points -------------------------------
leads <- list(); manh <- list()
for (t in PRIMARY) {
  d <- read_glm(t)
  l <- clump(d)[, .(ID, CHROM, POS, A1, A1_FREQ, lead_p = P)]
  l[, lead_trait := t]   # added with := so a trait without leads still gives a 0-row table
  leads[[t]] <- l
  x <- d[P < P_MANH, .(CHROM, POS, ID, P)]
  x[, trait := t]
  manh[[t]] <- x
}
leads <- rbindlist(leads); manh <- rbindlist(manh)

# ---- pass 2, every trait: summary and look-up at the leads ----------------------------
summ <- list(); look <- list()
for (t in traits) {
  d <- read_glm(t)
  is_primary <- t %in% PRIMARY
  summ[[t]] <- data.table(
    trait = t, role = if (is_primary) "primary" else "look-up",
    n = max(d$OBS_CT), n_variants = nrow(d),
    lambda_gc = qchisq(median(d$P), 1, lower.tail = FALSE) / qchisq(0.5, 1),
    min_p = min(d$P),
    n_loci_sig  = if (is_primary) leads[lead_trait == t & lead_p < P_SIG, .N] else NA_integer_,
    n_loci_lead = if (is_primary) leads[lead_trait == t, .N] else NA_integer_)
  x <- d[ID %in% leads$ID, .(ID, beta = BETA, se = SE, p = P, n = OBS_CT)]
  x[, trait := t]
  look[[t]] <- x
}
summ <- rbindlist(summ); look <- rbindlist(look)
lead_tab <- merge(leads, look, by = "ID", allow.cartesian = TRUE)
if (nrow(lead_tab) != nrow(leads) * length(traits))
  stop("look-up incomplete: ", nrow(lead_tab), " rows for ", nrow(leads), " leads x ", length(traits), " traits")
setorder(lead_tab, lead_trait, CHROM, POS, trait)

fwrite(summ, file.path(OUT_DIR, "15_global_level_gwas_summary.csv"))
fwrite(lead_tab, file.path(OUT_DIR, "15_global_level_gwas_leads.csv"))
fwrite(manh, file.path(OUT_DIR, "15_global_level_manhattan.csv.gz"))
for (f in c("15_global_level_gwas_summary.csv", "15_global_level_gwas_leads.csv", "15_global_level_manhattan.csv.gz"))
  if (!file.exists(file.path(OUT_DIR, f))) stop("not written: ", f)

print(summ, digits = 3)
sig <- lead_tab[lead_trait == trait & p < P_SIG]
message(sprintf("significant loci (P < %.2g): %d", P_SIG, nrow(sig)))
if (nrow(sig)) print(sig[, .(lead_trait, ID, CHROM, POS, A1, A1_FREQ, beta, se, p, n)])
message("15_global_level_gwas: done (", if (PILOT) "PILOT, chr22" else "genome-wide", ")")
