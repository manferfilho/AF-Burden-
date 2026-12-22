## =============================================================================
## c08_onestage_verification.R  --  pooled-analysis batch, step 8
##
##
## LABEL (fixed): "verification/feasibility record, performed after results were known; registered
##          one-stage model abandoned 17-20 May 2026, registration of 24 May not amended" - NEVER "registered
##          Primary-B"; H5 is NOT assessed (the registered model was never fitted; this run is not it).
## SPECIFICATION  Nothing is selected by its result. Run on the OLD rosters (B k = 6, M k = 3: controls) and
##          the NEW rosters (B+ k = 8, M+ k = 4):
##   covariance  the reported routes exactly as the router builds them (declared routes; Greenland-Longnecker
##          where route = 2, which now includes Al-Gibbawi-2021; single-contrast cohorts - Go-Kaiser, and now
##          Luo-2025 - and independence cohorts as before); ONE route only
##   linear one-stage REML (random slope, Psi 1 x 1) by a dense tau2 grid (0 and 10^seq(-9, -1, 20001 points)) then
##          stats::optimize polish; identity check against the two-stage REML pool (reml_tau2_max) on the SAME
##          study covariances; |delta beta| reported whatever it is
##   spline restricted cubic spline, 3 knots at the 10/50/90th percentiles of the assigned coordinates of all
##          rows of the roster's frame (referents included; so the knots MOVE with the new coordinates), 1 non-linear
##          term; Psi 2 x 2 by log-Cholesky, Nelder-Mead multi-start (18 starts, reltol 1e-12, maxit 5000); boundary
##          rule: if the fixed-effect fit has the higher restricted likelihood, the random-effects fit is reported as
##          on the boundary; Wald test of the non-linear term
##   cross-check (optional, guarded)  dosresmeta with the submitted call (type = "cc", covariance = "gl",
##          method = "reml", proc = "1stage"); studies without arm counts (Rosman-2026, Luo-2025) are left out
## OUTPUTS  out/c08_console.txt, c08_one_stage_vs_two_stage.csv, c08_dosresmeta_submitted_call.txt,
##          c08_controls.csv, c08_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c08", "c08_onestage_verification.R")
ctrl <- list()

rcs3 <- function(x, t) {                     # Harrell restricted cubic spline, 3 knots, 1 non-linear term
  pos <- function(z) pmax(z, 0)
  (pos(x - t[1])^3 - pos(x - t[2])^3 * (t[3] - t[1]) / (t[3] - t[2]) +
     pos(x - t[3])^3 * (t[2] - t[1]) / (t[3] - t[2])) / (t[3] - t[1])^2
}
## the reported route's covariance for one study (as stage1_router builds it)
study_cov <- function(g, route) {
  ref <- g[as.numeric(g$dose_reference_indicator) == 1, ][1, ]; nz <- g[as.numeric(g$dose_reference_indicator) != 1, ]
  v <- nz$log_se^2
  if (length(v) == 1L) return(matrix(v, 1, 1))
  if (route != 2L) return(diag(v, nrow = length(v)))
  ty <- if ("dosresmeta_type" %in% names(g)) unique(stats::na.omit(g$dosresmeta_type))[1] else NA
  if (identical(ty, "ir")) return(.stage1_gl_sigma(v, as.numeric(nz$arm_n_events), A0 = as.numeric(ref$arm_n_events), rate = TRUE))
  .stage1_gl_sigma(v, as.numeric(nz$arm_n_events), n = as.numeric(nz$arm_n_total), A0 = as.numeric(ref$arm_n_events), N0 = as.numeric(ref$arm_n_total))
}
build <- function(d, routes, knots) {
  lapply(unique(d$study_id), function(s) {
    g <- d[d$study_id == s, ]; ref <- g[as.numeric(g$dose_reference_indicator) == 1, ][1, ]
    nz <- g[as.numeric(g$dose_reference_indicator) != 1, ]
    x <- nz$burden_value; x0 <- ref$burden_value
    list(study = s, y = nz$log_HR,
         X = cbind(lin = x - x0, nl = rcs3(x, knots) - rcs3(x0, knots)),
         S = study_cov(g, routes[[s]]))
  })
}
fit_lmm <- function(dat, cols, Psi) {
  p <- length(cols); A <- matrix(0, p, p); u <- rep(0, p); ld <- 0; parts <- list()
  for (i in seq_along(dat)) {
    X <- dat[[i]]$X[, cols, drop = FALSE]; V <- X %*% Psi %*% t(X) + dat[[i]]$S
    Vi <- solve(V); A <- A + t(X) %*% Vi %*% X; u <- u + t(X) %*% Vi %*% dat[[i]]$y
    ld <- ld + as.numeric(determinant(V)$modulus); parts[[i]] <- list(X = X, Vi = Vi, y = dat[[i]]$y)
  }
  beta <- solve(A, u); rss <- 0
  for (pt in parts) { r <- pt$y - pt$X %*% beta; rss <- rss + as.numeric(t(r) %*% pt$Vi %*% r) }
  list(beta = as.numeric(beta), vcov = solve(A),
       reml = -0.5 * (ld + as.numeric(determinant(A)$modulus) + rss), ml = -0.5 * (ld + rss))
}
fit_linear <- function(dat) {
  f <- function(t2) fit_lmm(dat, "lin", matrix(t2, 1, 1))$reml
  g <- c(0, 10^seq(-9, -1, length.out = 20001)); t0 <- g[which.max(vapply(g, f, numeric(1)))]
  o <- stats::optimize(function(t2) -f(t2), c(max(0, t0 / 10), t0 * 10 + 1e-12))
  t2 <- if (-o$objective > f(t0)) o$minimum else t0
  c(fit_lmm(dat, "lin", matrix(t2, 1, 1)), list(Psi = matrix(t2, 1, 1)))
}
fit_rcs <- function(dat) {
  negf <- function(th) { L <- matrix(c(exp(th[1]), th[2], 0, exp(th[3])), 2, 2)
    -fit_lmm(dat, c("lin", "nl"), L %*% t(L))$reml }
  starts <- expand.grid(a = log(c(1e-4, 1e-3, 1e-2)), c = c(0, 1e-3), d = log(c(1e-4, 1e-3, 1e-2)))
  best <- NULL; n_ok <- 0L
  for (i in seq_len(nrow(starts))) {
    o <- tryCatch(stats::optim(unlist(starts[i, ]), negf, method = "Nelder-Mead",
                               control = list(maxit = 5000, reltol = 1e-12)), error = function(e) NULL)
    if (!is.null(o)) { n_ok <- n_ok + 1L; if (is.null(best) || o$value < best$value) best <- o }
  }
  if (is.null(best)) return(NULL)
  th <- best$par; L <- matrix(c(exp(th[1]), th[2], 0, exp(th[3])), 2, 2); Psi <- L %*% t(L)
  fe <- fit_lmm(dat, c("lin", "nl"), matrix(0, 2, 2))
  re <- fit_lmm(dat, c("lin", "nl"), Psi)
  if (fe$reml >= re$reml) c(fe, list(Psi = matrix(0, 2, 2), boundary = TRUE, starts_ok = n_ok, conv = best$convergence))
  else c(re, list(Psi = Psi, boundary = FALSE, starts_ok = n_ok, conv = best$convergence))
}
two_stage_reml <- function(dat) {
  s1 <- t(sapply(dat, function(z) k2_gls_slope(z$X[, "lin"], z$y, z$S)))
  t2 <- reml_tau2_max(s1[, "b"], s1[, "se"]^2)
  w <- 1 / (s1[, "se"]^2 + t2); c(beta = sum(w * s1[, "b"]) / sum(w), se = sqrt(1 / sum(w)), tau2 = t2)
}

rows <- list(); dres <- list()
for (set in c("old", "new")) {
  pB <- C_POOLS[[paste0("B_", set)]]; pM <- C_POOLS[[paste0("M_", set)]]
  is_B <- c_read_pool(pB); mort <- c_read_pool(pM)
  knots_is <- stats::quantile(is_B$burden_value, c(0.1, 0.5, 0.9), names = FALSE)
  knots_m  <- stats::quantile(mort$burden_value, c(0.1, 0.5, 0.9), names = FALSE)
  cat(sprintf("[%s roster] knots (rule: 10/50/90th percentiles of all frame rows): stroke %s | mortality %s\n", set,
              paste(round(knots_is, 3), collapse = "/"), paste(round(knots_m, 3), collapse = "/")))
  grid <- list(list(ep = if (set == "old") "stroke/TE Pool B" else "stroke/TE Pool B+", d = is_B, r = ROUTES_IS_C, k = knots_is, a = ANCHOR_IS),
               list(ep = if (set == "old") "mortality" else "mortality (M+)", d = mort, r = ROUTES_MORT_C, k = knots_m, a = ANCHOR_MORT))
  for (G in grid) {
    dat <- build(G$d, G$r, G$k)
    L1 <- fit_linear(dat); T2 <- two_stage_reml(dat); R2 <- fit_rcs(dat)
    z  <- stats::qnorm(0.975)
    rows[[length(rows) + 1]] <- data.frame(
      roster_set = set, endpoint = G$ep, covariance = "reported routes (one route, fixed)",
      onestage_lin_beta = L1$beta, onestage_lin_se = sqrt(L1$vcov[1, 1]), onestage_lin_psi = L1$Psi[1, 1],
      onestage_lin_HR_anchor = exp(L1$beta * G$a), onestage_lin_lo = exp((L1$beta - z * sqrt(L1$vcov[1, 1])) * G$a),
      onestage_lin_hi = exp((L1$beta + z * sqrt(L1$vcov[1, 1])) * G$a),
      twostage_reml_beta = T2[["beta"]], twostage_reml_se = T2[["se"]], twostage_reml_tau2 = T2[["tau2"]],
      abs_diff_beta = abs(L1$beta - T2[["beta"]]),
      identity_within_1e6 = abs(L1$beta - T2[["beta"]]) < 1e-6,
      rcs_beta_lin = if (is.null(R2)) NA else R2$beta[1], rcs_beta_nl = if (is.null(R2)) NA else R2$beta[2],
      rcs_se_nl = if (is.null(R2)) NA else sqrt(R2$vcov[2, 2]),
      p_nonlinear_wald = if (is.null(R2)) NA else 2 * stats::pnorm(-abs(R2$beta[2] / sqrt(R2$vcov[2, 2]))),
      rcs_boundary = if (is.null(R2)) NA else R2$boundary, rcs_starts_ok = if (is.null(R2)) 0L else R2$starts_ok,
      rcs_optim_convergence_code = if (is.null(R2)) NA else R2$conv,
      knots = paste(round(G$k, 3), collapse = "/"), stringsAsFactors = FALSE)
  }
  ## optional cross-check: the submitted qmd-04 call, as run (type = 'cc', GL imposed on every study with counts)
  if (requireNamespace("dosresmeta", quietly = TRUE)) {
    dd <- is_B[!(is_B$study_id %in% c("Rosman-2026", "Luo-2025")), ]        # no usable arm counts
    xc <- tryCatch(dosresmeta::dosresmeta(log_HR ~ burden_value, id = study_id, type = "cc", se = log_se,
                                          cases = arm_n_events, n = arm_n_total, data = dd,
                                          covariance = "gl", method = "reml", proc = "1stage"),
                   error = function(e) conditionMessage(e))
    dres[[set]] <- c(sprintf("== %s roster: submitted-type call (qmd-04 PART B): type = 'cc', covariance = 'gl', method = 'reml', proc = '1stage'; studies without arm counts left out - a documentation run, not a reproduction:", set),
                     utils::capture.output(print(if (is.character(xc)) xc else summary(xc))), "")
  }
}
out <- do.call(rbind, rows); rownames(out) <- NULL
c_write(out, "c08_one_stage_vs_two_stage.csv")
cat("\nOne-stage (verification/feasibility) vs two-stage REML on the same covariances:\n"); print(out, digits = 6)
cat("\nFixed reading: this is a verification/feasibility record, not the registered model; H5 is not assessed.\n")
if (length(dres)) c_write(unlist(dres), "c08_dosresmeta_submitted_call.txt") else cat("[c08] dosresmeta not installed: submitted-call documentation skipped\n")
ctrl[[1]] <- c_control("c08 one-stage vs two-stage", out[out$roster_set == "old", ], "b08_one_stage_vs_two_stage.csv", "endpoint",
                       c("covariance", "onestage_lin_beta", "onestage_lin_se", "onestage_lin_psi", "onestage_lin_HR_anchor", "onestage_lin_lo", "onestage_lin_hi",
                         "twostage_reml_beta", "twostage_reml_se", "twostage_reml_tau2", "abs_diff_beta", "identity_within_1e6",
                         "rcs_beta_lin", "rcs_beta_nl", "rcs_se_nl", "p_nonlinear_wald", "rcs_boundary", "rcs_starts_ok", "rcs_optim_convergence_code", "knots"),
                       rtol = 1e-6, atol = 1e-9)
c_control_write(ctrl, "c08")
c_end("c08")
