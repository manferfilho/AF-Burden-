## =============================================================================
## c03_heterogeneity_table.R  --  pooled-analysis batch, step 3
##
##
## SPECIFICATION  (registered prediction intervals; Q-profile CI and t(k-1) added,
##          not registered): per 10 pp for A, B, M (old: controls) and A+, B+, M+ (new); reported routes;
##          tau2 by the PM direct root with the Q-profile 95 % CI (Viechtbauer 2007, implemented
##          directly); I2 at tau2 and at the Q-profile bounds; HK scaling factor q (1 at the PM root);
##          95 % prediction interval exp(mu +- t_df sqrt(tau2 + SE_mu^2)) with df = k - 2 (registered
##          convention) and df = k - 1 (labelled sensitivity); metafor cross-checks.
##          Footnote fixed for k = 3: "t with 1 df; reported as registered, not interpreted".
## OUTPUTS  out/c03_console.txt, c03_heterogeneity_per10pp.csv, c03_metafor_crosscheck.txt,
##          c03_controls.csv, c03_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c03", "c03_heterogeneity_table.R")
ctrl <- list()

S1 <- lapply(C_POOLS, c_pool_s1)
het <- do.call(rbind, lapply(C_POOLS, function(p) {
  s <- S1[[p$id]]; b <- 10 * s$b; v <- (10 * s$se)^2; k <- length(b)
  t2 <- k2_pm_tau2(b, v); w <- 1 / (v + t2); mu <- sum(w * b) / sum(w); se_mu <- sqrt(1 / sum(w))
  q  <- sum(w * (b - mu)^2) / (k - 1)
  qp <- k2_qprofile(b, v)
  w0 <- 1 / v; s2 <- (k - 1) * sum(w0) / (sum(w0)^2 - sum(w0^2))       # typical within-study variance
  i2 <- function(t) 100 * t / (t + s2)
  pi_df <- function(df) exp(mu + c(-1, 1) * stats::qt(0.975, df) * sqrt(t2 + se_mu^2))
  data.frame(roster_set = p$set, pool = p$pool, k = k, HR_per_10pp = exp(mu),
             HK_lo = exp(mu - stats::qt(0.975, k - 1) * se_mu * sqrt(q)), HK_hi = exp(mu + stats::qt(0.975, k - 1) * se_mu * sqrt(q)),
             tau2 = t2, tau = sqrt(t2), tau2_QP_lo = qp[["lower"]], tau2_QP_hi = qp[["upper"]],
             I2_at_tau2 = i2(t2), I2_QP_lo = i2(qp[["lower"]]), I2_QP_hi = i2(qp[["upper"]]), q_HK = q,
             PI_t_km2_lo = pi_df(k - 2)[1], PI_t_km2_hi = pi_df(k - 2)[2],
             PI_t_km1_lo = pi_df(k - 1)[1], PI_t_km1_hi = pi_df(k - 1)[2],
             footnote = if (k == 3) "t with 1 df; reported as registered, not interpreted" else "", stringsAsFactors = FALSE)
}))
rownames(het) <- NULL
c_write(het, "c03_heterogeneity_per10pp.csv")
cat("Heterogeneity table, per 10 pp, old and new rosters:\n"); print(het, digits = 5)
ctrl[[1]] <- c_control("c03 heterogeneity", het[het$roster_set == "old", ], "b03_heterogeneity_per10pp.csv", "pool",
                       c("k", "HR_per_10pp", "HK_lo", "HK_hi", "tau2", "tau", "tau2_QP_lo", "tau2_QP_hi", "I2_at_tau2", "I2_QP_lo", "I2_QP_hi",
                         "q_HK", "PI_t_km2_lo", "PI_t_km2_hi", "PI_t_km1_lo", "PI_t_km1_hi", "footnote"))

if (requireNamespace("metafor", quietly = TRUE)) {
  chk <- unlist(lapply(C_POOLS, function(p) {
    s <- S1[[p$id]]; b <- 10 * s$b; v <- (10 * s$se)^2
    t2 <- k2_pm_tau2(b, v)
    m_fix <- metafor::rma(yi = b, vi = v, tau2 = t2, test = "knha")           # fixed at the PM root
    m_pm  <- metafor::rma(yi = b, vi = v, method = "PM")                     # metafor's own PM (default control may stop early: compare tau2)
    m_pm2 <- metafor::rma(yi = b, vi = v, method = "PM", control = list(tol = 1e-14))
    c(sprintf("== pool %s (%s roster, k = %d) ==", p$pool, p$set, length(b)),
      sprintf("PM root tau2 (direct) = %.6g ; metafor rma(method='PM') default control tau2 = %.6g ; control = list(tol = 1e-14) tau2 = %.6g", t2, m_pm$tau2, m_pm2$tau2),
      "predict() at the fixed PM root, test = 'knha' (t on k - 1):",
      utils::capture.output(print(stats::predict(m_fix, transf = exp, digits = 5))),
      "confint() on rma(method = 'PM') - Q-profile CI for tau2 (compare with tau2_QP_lo/hi):",
      utils::capture.output(print(stats::confint(m_pm))), "")
  }))
  c_write(chk, "c03_metafor_crosscheck.txt")
  cat("\n", paste(chk, collapse = "\n"), "\n")
}
cat("\nFixed reading: prediction intervals are reported per 10 pp only, never beside an anchor CI; the k = 3 interval is on one degree of freedom and is reported as registered, not interpreted. Between-study variance is poorly estimated at these k.\n")
c_control_write(ctrl, "c03")
c_end("c03")
