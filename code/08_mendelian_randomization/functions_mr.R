# Per-pair MR helpers shared by 03_run.R and anything that needs the
# same instrument set afterwards (e.g. a Steiger check), so both see the SNPs the MR
# estimate was actually computed on.

suppressPackageStartupMessages(library(data.table))

# iv: one exposure's rows of mr_iv.tsv.gz (SNP, EA_e, NEA_e, BETA_e, SE_e, P_e).
# oc_full: the outcome's clean sumstats. Returns the IVs that survive harmonization,
# outcome beta and EAF aligned to EA_e, or NULL.
harmonize <- function(iv, oc_full) {
  oc <- oc_full[SNP %in% iv$SNP]
  if (!nrow(oc)) return(NULL)
  m <- merge(iv, oc[, .(SNP, EA_o = EA, NEA_o = NEA, EA_FREQ_o = EA_FREQ,
                        BETA_o = BETA, SE_o = SE, P_o = P, N_o = N)],
             by = "SNP")
  # A duplicated SNP on either side would count an instrument twice in IVW and Steiger.
  if (anyDuplicated(m$SNP)) stop("duplicated SNP after harmonizing: ", m$SNP[duplicated(m$SNP)][1])
  if (!nrow(m)) return(NULL)
  palind <- (m$EA_e == "A" & m$NEA_e == "T") | (m$EA_e == "T" & m$NEA_e == "A") |
            (m$EA_e == "C" & m$NEA_e == "G") | (m$EA_e == "G" & m$NEA_e == "C")
  maf <- pmin(m$EA_FREQ_o, 1 - m$EA_FREQ_o)
  m <- m[!(palind & maf > 0.42)]
  if (!nrow(m)) return(NULL)
  flip <- m$EA_o == m$NEA_e & m$NEA_o == m$EA_e
  same <- m$EA_o == m$EA_e & m$NEA_o == m$NEA_e
  m <- m[flip | same]
  if (!nrow(m)) return(NULL)
  flip2 <- m$EA_o == m$NEA_e & m$NEA_o == m$EA_e
  # Align the outcome to EA_e: the beta and the allele frequency (reported as EAF).
  m[flip2, `:=`(BETA_o = -BETA_o, EA_FREQ_o = 1 - EA_FREQ_o)]
  m
}

# Steiger directionality on a harmonized pair (Hemani 2017; the test TwoSampleMR's
# mr_steiger runs). Variance explained per SNP from z and N, r2 = z^2 / (z^2 + N - 2),
# summed over the IVs on each side, then the two correlations compared with Fisher's z.
# z rather than P because the strongest cis-pQTLs have P underflowing to 0. The outcome
# r2 is on the observed scale (total N, no case/control split), as get_r_from_pn gives.
# n_e: exposure GWAS N (one value); the outcome N is the mean of the IVs' N_o, as
# mr_steiger takes it.
steiger_test <- function(hm, n_e) {
  r2 <- function(b, se, n) { z2 <- (b / se)^2; z2 / (z2 + n - 2) }
  n_o  <- mean(hm$N_o)
  r2_e <- sum(r2(hm$BETA_e, hm$SE_e, n_e))
  r2_o <- sum(r2(hm$BETA_o, hm$SE_o, hm$N_o))
  # Summed r2 of 1 or more has no Fisher z (atanh(1) = Inf, above 1 NaN): no test, NA,
  # rather than a P computed from Inf or NaN. None in the 2026-10 run.
  if (!(r2_e < 1 && r2_o < 1))
    return(list(steiger_r2_exposure = r2_e, steiger_r2_outcome = r2_o,
                steiger_correct = NA, steiger_p = NA_real_))
  z <- (atanh(sqrt(r2_e)) - atanh(sqrt(r2_o))) / sqrt(1 / (n_e - 3) + 1 / (n_o - 3))
  list(steiger_r2_exposure = r2_e, steiger_r2_outcome = r2_o,
       steiger_correct = r2_e > r2_o, steiger_p = 2 * stats::pnorm(-abs(z)))
}

# Two-sample MR on a harmonized table (harmonize() above): Wald ratio for one IV, else
# TwoSampleMR IVW + Egger + weighted median/mode + heterogeneity + Egger intercept.
run_mr <- function(hm) {
  dat <- data.frame(
    SNP = hm$SNP,
    beta.exposure = hm$BETA_e, se.exposure = hm$SE_e,
    beta.outcome  = hm$BETA_o, se.outcome  = hm$SE_o,
    effect_allele.exposure = hm$EA_e, other_allele.exposure = hm$NEA_e,
    effect_allele.outcome  = hm$EA_e, other_allele.outcome  = hm$NEA_e,
    pval.exposure = hm$P_e, pval.outcome = hm$P_o,
    id.exposure = "x", id.outcome = "y",
    exposure = "x", outcome = "y",
    mr_keep = TRUE
  )
  g <- function(x, f) if (!is.null(x) && nrow(x) >= 1L) x[[f]][1L] else NA_real_
  out <- list()
  if (nrow(dat) == 1L) {
    # Manual Wald ratio — skip TwoSampleMR overhead (data.frame + dispatch).
    b  <- hm$BETA_o[1L] / hm$BETA_e[1L]
    se <- abs(hm$SE_o[1L] / hm$BETA_e[1L])
    out$ivw_b  <- b
    out$ivw_se <- se
    out$ivw_p  <- if (is.finite(b) && is.finite(se) && se > 0) 2 * pnorm(-abs(b/se)) else NA_real_
    # Inline the single SNP, so the result table carries the whole n_iv == 1 analysis.
    out$lead_snp <- hm$SNP[1L]
    out$EA       <- hm$EA_e[1L]
    out$NEA      <- hm$NEA_e[1L]
    out$EAF      <- hm$EA_FREQ_o[1L]
    out$beta_e   <- hm$BETA_e[1L]; out$se_e <- hm$SE_e[1L]; out$p_e <- hm$P_e[1L]
    out$beta_o   <- hm$BETA_o[1L]; out$se_o <- hm$SE_o[1L]; out$p_o <- hm$P_o[1L]
    out$N_o      <- hm$N_o[1L]
  } else {
    # suppressMessages: mr() prints "Analysing ..." per call, four calls per pair (the
    # MR log dir had grown to 111 MB).
    mr <- function(...) suppressMessages(TwoSampleMR::mr(...))
    m_iv <- tryCatch(mr(dat, method_list = "mr_ivw"),               error = function(e) NULL)
    m_eg <- tryCatch(mr(dat, method_list = "mr_egger_regression"),  error = function(e) NULL)
    # Weighted median and mode bootstrap their SEs; a fixed seed per pair makes a rerun
    # reproduce wm/wmode se and p (unseeded up to the 2026-10-26 run, whose values
    # differ from the run before by a median 0.006 in wm_p).
    set.seed(1L)
    m_wm <- tryCatch(mr(dat, method_list = "mr_weighted_median"),   error = function(e) NULL)
    m_wo <- tryCatch(mr(dat, method_list = "mr_weighted_mode"),     error = function(e) NULL)
    hq   <- tryCatch(mr_heterogeneity(dat, method_list = "mr_ivw"), error = function(e) NULL)
    pl   <- tryCatch(mr_pleiotropy_test(dat),                       error = function(e) NULL)
    out$ivw_b      <- g(m_iv,"b"); out$ivw_se      <- g(m_iv,"se"); out$ivw_p      <- g(m_iv,"pval")
    out$egger_b    <- g(m_eg,"b"); out$egger_se    <- g(m_eg,"se"); out$egger_p    <- g(m_eg,"pval")
    out$wm_b       <- g(m_wm,"b"); out$wm_se       <- g(m_wm,"se"); out$wm_p       <- g(m_wm,"pval")
    out$wmode_b    <- g(m_wo,"b"); out$wmode_se    <- g(m_wo,"se"); out$wmode_p    <- g(m_wo,"pval")
    out$Q          <- g(hq, "Q");  out$Q_pval      <- g(hq, "Q_pval")
    out$egger_intercept    <- g(pl, "egger_intercept")
    out$egger_intercept_p  <- g(pl, "pval")
  }
  out
}

# "ok" only when the primary estimate exists. A failed or degenerate IVW fit (e.g. 2
# IVs with NA se) used to be recorded "ok", so the ledger marked it done and never
# retried it. Sensitivity methods may fail without invalidating the row.
validate_mr <- function(x) {
  if (!all(is.finite(c(x$ivw_b, x$ivw_se, x$ivw_p)))) return("invalid_ivw")
  "ok"
}
