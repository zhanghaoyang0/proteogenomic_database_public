# Per-pair MR helpers shared by 03_run.R and anything that needs the
# same instrument set afterwards (e.g. a Steiger check), so both see the SNPs the MR
# estimate was actually computed on.

suppressPackageStartupMessages(library(data.table))

harmonize <- function(iv, oc_full) {
  oc <- oc_full[SNP %in% iv$SNP]
  if (!nrow(oc)) return(NULL)
  m <- merge(iv, oc[, .(SNP, EA_o = EA, NEA_o = NEA, EA_FREQ_o = EA_FREQ,
                        BETA_o = BETA, SE_o = SE, P_o = P, N_o = N)],
             by = "SNP")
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
  m[flip2, `:=`(BETA_o = -BETA_o, EA_FREQ_o = 1 - EA_FREQ_o)]
  m
}

steiger_test <- function(hm, n_e) {
  r2 <- function(b, se, n) { z2 <- (b / se)^2; z2 / (z2 + n - 2) }
  n_o  <- mean(hm$N_o)
  r2_e <- sum(r2(hm$BETA_e, hm$SE_e, n_e))
  r2_o <- sum(r2(hm$BETA_o, hm$SE_o, hm$N_o))
  if (!(r2_e < 1 && r2_o < 1))
    return(list(steiger_r2_exposure = r2_e, steiger_r2_outcome = r2_o,
                steiger_correct = NA, steiger_p = NA_real_))
  z <- (atanh(sqrt(r2_e)) - atanh(sqrt(r2_o))) / sqrt(1 / (n_e - 3) + 1 / (n_o - 3))
  list(steiger_r2_exposure = r2_e, steiger_r2_outcome = r2_o,
       steiger_correct = r2_e > r2_o, steiger_p = 2 * stats::pnorm(-abs(z)))
}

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
    b  <- hm$BETA_o[1L] / hm$BETA_e[1L]
    se <- abs(hm$SE_o[1L] / hm$BETA_e[1L])
    out$ivw_b  <- b
    out$ivw_se <- se
    out$ivw_p  <- if (is.finite(b) && is.finite(se) && se > 0) 2 * pnorm(-abs(b/se)) else NA_real_
    out$lead_snp <- hm$SNP[1L]
    out$EA       <- hm$EA_e[1L]
    out$NEA      <- hm$NEA_e[1L]
    out$EAF      <- hm$EA_FREQ_o[1L]
    out$beta_e   <- hm$BETA_e[1L]; out$se_e <- hm$SE_e[1L]; out$p_e <- hm$P_e[1L]
    out$beta_o   <- hm$BETA_o[1L]; out$se_o <- hm$SE_o[1L]; out$p_o <- hm$P_o[1L]
    out$N_o      <- hm$N_o[1L]
  } else {
    mr <- function(...) suppressMessages(TwoSampleMR::mr(...))
    m_iv <- tryCatch(mr(dat, method_list = "mr_ivw"),               error = function(e) NULL)
    m_eg <- tryCatch(mr(dat, method_list = "mr_egger_regression"),  error = function(e) NULL)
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

validate_mr <- function(x) {
  if (!all(is.finite(c(x$ivw_b, x$ivw_se, x$ivw_p)))) return("invalid_ivw")
  "ok"
}
