## =============================================================================
## b_common.R  --  base helpers of the pooled analysis: project root and inputs (md5-gated), readers,
##                 Stage 1 (one slope per cohort, through the Stage-1 router), Stage 2 estimators
##                 (Paule-Mandel by the direct root of its estimating equation, REML at the maximum of
##                 the restricted likelihood, DerSimonian-Laird), the unmodified Hartung-Knapp interval
##                 on t(k-1), the Q-profile interval, the prediction interval, output and console log.
##
## READS  : the two data files of the original cohorts (data/) and the two helper files that read and
##          write nothing: stage1_router.R, reml_tau2_max.R. All four are md5-gated.
## WRITES : nothing by itself; k2_write() writes to the output folder set by the calling batch.
##
## Sourced by c_common.R. Packages: readxl, metafor.
## =============================================================================

k2_root <- function() {
  r <- Sys.getenv("AFB_ROOT", unset = "")
  if (!nzchar(r)) r <- getwd()
  if (!file.exists(file.path(r, "data", "stroke_original_cohorts.xlsx")))
    stop("Run from the repository root (the folder that holds run_all.R), or set AFB_ROOT to it.", call. = FALSE)
  normalizePath(r, winslash = "/")
}
K2_ROOT <- k2_root()
## folders (the calling batch may re-point the output folder)
B_DIR <- file.path(K2_ROOT, "code", "pooled_analysis")
K2_OUT <- file.path(K2_ROOT, "output", "pooled_analysis")
dir.create(K2_OUT, recursive = TRUE, showWarnings = FALSE)

## ---- inputs, pinned by md5 ----
K2_INPUTS <- c(
  is_v4   = "data/stroke_original_cohorts.xlsx",
  mort_v2 = "data/mortality_original_cohorts.xlsx",
  router  = "code/pooled_analysis/stage1_router.R",
  reml    = "code/pooled_analysis/reml_tau2_max.R"
)
K2_MD5 <- c(
  is_v4   = "126581a35153cd12ab1b433fa0277e86",
  mort_v2 = "34835067d40d794de76c51627dc56f81",
  router  = "1b12e3c458925191381421dfda53d2d3",
  reml    = "b72971caa7b040e2c91642982541d1a6"
)

k2_path <- function(key, check = TRUE) {
  p <- file.path(K2_ROOT, K2_INPUTS[[key]])
  if (!file.exists(p)) stop("missing input: ", p, call. = FALSE)
  if (check) {
    got <- tolower(unname(tools::md5sum(p)))
    if (!identical(got, K2_MD5[[key]]))
      stop(sprintf("md5 mismatch for %s: %s (expected %s). The input differs from the distributed file; review before running.",
                   key, got, K2_MD5[[key]]), call. = FALSE)
  }
  p
}

## The two helper files (both read nothing and write nothing)
source(k2_path("router"))   # STAGE1_ROUTE_IS_O2, stage1_slope(), stage1_router(), .stage1_gl_sigma()
source(k2_path("reml"))     # reml_rll(), reml_tau2_max()

## ---- rosters, anchors --------------------------------------------------------
ROSTER_A    <- c("Kaplan-2019", "Go-Kaiser-2018", "Van-Gelder-2017", "Rosman-2026", "Boriani-2014")
ROSTER_B    <- c(ROSTER_A, "ARTESIA-2024")
ROSTER_M    <- c("Chew-2022", "Peigh-Circ-2024", "CASTLE-AF-2021")
ANCHOR_IS   <- 6.6
ANCHOR_MORT <- 11.4
ROUTES_MORT <- c("Chew-2022" = 0L, "Peigh-Circ-2024" = 0L, "CASTLE-AF-2021" = 3L)

## ---- readers ---------------------------------------------------------------
k2_read_is <- function(roster = ROSTER_B) {
  d <- as.data.frame(readxl::read_excel(k2_path("is_v4"), sheet = "df_is_pure"))
  d <- d[d$study_id %in% roster, , drop = FALSE]
  d$burden_value <- as.numeric(d$dose_midpoint_pct)
  stopifnot(setequal(unique(d$study_id), roster))
  d
}
k2_read_mort <- function() {
  d <- as.data.frame(readxl::read_excel(k2_path("mort_v2"), sheet = "df_mort_pure"))
  d <- d[d$study_id %in% ROSTER_M, , drop = FALSE]
  d$burden_value <- as.numeric(d$dose_midpoint_pct)
  stopifnot(setequal(unique(d$study_id), ROSTER_M))
  d
}

## ---- Stage 1 ------------------------------------------------------------------
## Reported construction: the project's router (declared routes).
k2_stage1 <- function(d, routes) {
  sids <- unique(d$study_id)
  m <- do.call(rbind, lapply(sids, function(s) stage1_slope(d[d$study_id == s, ], routes[[s]])))
  data.frame(study = sids, b = as.numeric(m[, "b"]), se = as.numeric(m[, "se"]), route = m[, "route"],
             b_indep = as.numeric(m[, "b_indep"]), se_indep = as.numeric(m[, "se_indep"]), row.names = NULL)
}

## Generic GLS slope through the study referent for a given covariance S.
k2_gls_slope <- function(x, y, S) {
  Si <- solve(S)
  den <- as.numeric(t(x) %*% Si %*% x)
  c(b = as.numeric(t(x) %*% Si %*% y) / den, se = sqrt(1 / den))
}

## Greenland-Longnecker covariance with FITTED cells (Orsini 2006 s2.4, closed form
## for risk and rate ratios: A_x = A_0 * RR_x * N_x / N_0 with sum(A) fixed).
##   y, v : non-referent log ratios and variances (length m)
##   A, N : cases and totals (persons for "ci", person-time for "ir"), REFERENT FIRST (length m + 1)
k2_gl_cov_fitted <- function(y, v, A, N, type = c("ci", "ir")) {
  type <- match.arg(type)
  r  <- c(1, exp(y)) * N / N[1]
  A0 <- sum(A) / sum(r)
  Af <- A0 * r
  if (type == "ci") {
    s0 <- 1 / Af[1] - 1 / N[1]; s <- 1 / Af[-1] - 1 / N[-1] + s0
  } else {
    s0 <- 1 / Af[1];             s <- 1 / Af[-1] + s0
  }
  m <- length(y); S <- diag(v, nrow = m)
  for (i in seq_len(m)) for (j in seq_len(m))
    if (i != j) S[i, j] <- (s0 / sqrt(s[i] * s[j])) * sqrt(v[i] * v[j])
  S
}
## Person-time covariance from OBSERVED counts (exact for crude rate ratios, e.g. Kaplan).
k2_cov_observed_ir <- function(v, a, A0) {
  s0 <- 1 / A0; s <- 1 / a + s0; m <- length(v); S <- diag(v, nrow = m)
  for (i in seq_len(m)) for (j in seq_len(m))
    if (i != j) S[i, j] <- (s0 / sqrt(s[i] * s[j])) * sqrt(v[i] * v[j])
  S
}

## ---- Stage 2 ------------------------------------------------------------------
k2_pm_tau2 <- function(b, v) {
  f <- function(t2) { w <- 1 / (v + t2); mu <- sum(w * b) / sum(w); sum(w * (b - mu)^2) - (length(b) - 1) }
  if (f(0) <= 0) return(0)
  hi <- 1e-6; while (f(hi) > 0 && hi < 1e3) hi <- hi * 10
  stats::uniroot(f, c(0, hi), tol = 1e-14)$root
}
k2_dl_tau2 <- function(b, v) {
  w <- 1 / v; mu <- sum(w * b) / sum(w); Q <- sum(w * (b - mu)^2); k <- length(b)
  max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
}
k2_sj_tau2 <- function(b, v) metafor::rma(yi = b, vi = v, method = "SJ")$tau2

k2_tau2 <- function(b, v, method) switch(method,
  PM = k2_pm_tau2(b, v), REML = reml_tau2_max(b, v), DL = k2_dl_tau2(b, v),
  SJ = k2_sj_tau2(b, v), FE = 0, stop("unknown method ", method))

## One pooled cell: estimator x interval method, anchor contrast vs modeled 0 % (ref = 0)
## or vs a reference coordinate `ref` (e.g. 6 for the 6 %-reference convention).
## HKSJ here is the unmodified Hartung–Knapp (q not truncated at 1), as the project reports.
k2_pool <- function(b, se, method = "PM", ci = "hksj", anchor = 1, ref = 0, t2 = NULL) {
  v <- se^2; k <- length(b)
  if (is.null(t2)) t2 <- k2_tau2(b, v, method)
  w <- 1 / (v + t2); mu <- sum(w * b) / sum(w)
  if (ci == "hksj") {
    s <- sqrt(sum(w * (b - mu)^2) / ((k - 1) * sum(w))); q <- stats::qt(0.975, k - 1)
  } else if (ci == "wald") {
    s <- sqrt(1 / sum(w)); q <- stats::qnorm(0.975)
  } else stop("ci must be hksj or wald")
  w0 <- 1 / v; mu0 <- sum(w0 * b) / sum(w0); Q <- sum(w0 * (b - mu0)^2)
  d <- anchor - ref
  data.frame(method = method, ci = ci, k = k, beta = mu, se = s, tau2 = t2, Q = Q,
             I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) * 100 else 0,
             contrast = d, HR = exp(mu * d), lo = exp((mu - q * s) * d), hi = exp((mu + q * s) * d))
}
k2_weights <- function(b, se, t2) { w <- 1 / (se^2 + t2); round(100 * w / sum(w), 2) }

## Prediction interval (Higgins, Thompson & Spiegelhalter 2009; Cochrane 2019 s10.10.4.3): t on k - 2.
k2_pi <- function(b, se, t2, anchor, se_mu) {
  v <- se^2; k <- length(b); w <- 1 / (v + t2); mu <- sum(w * b) / sum(w)
  if (k < 3) return(c(lo = NA_real_, hi = NA_real_))
  h <- stats::qt(0.975, k - 2) * sqrt(t2 + se_mu^2)
  c(lo = exp((mu - h) * anchor), hi = exp((mu + h) * anchor))
}

## Q-profile CI for tau^2 (Viechtbauer 2007), implemented directly.
k2_qprofile <- function(b, v, level = 0.95) {
  k <- length(b)
  Qg <- function(t2) { w <- 1 / (v + t2); mu <- sum(w * b) / sum(w); sum(w * (b - mu)^2) }
  root <- function(crit) {
    if (Qg(0) <= crit) return(0)
    hi <- 1e-6; while (Qg(hi) > crit && hi < 1e3) hi <- hi * 10
    stats::uniroot(function(t2) Qg(t2) - crit, c(0, hi), tol = 1e-14)$root
  }
  c(lower = root(stats::qchisq(1 - (1 - level) / 2, k - 1)),
    upper = root(stats::qchisq((1 - level) / 2, k - 1)))
}

## ---- [I] (3) the project's reported cells, explicit --------------------------------
## Paule-Mandel by the direct root of its estimating equation
## with HKSJ on t(k−1): the reported specification. Wald (z) beside it.
b_pm_cell <- function(b, se, anchor, ref = 0) {
  t2 <- k2_pm_tau2(b, se^2)
  rbind(k2_pool(b, se, "PM", "wald", anchor, ref, t2 = t2),
        k2_pool(b, se, "PM", "hksj", anchor, ref, t2 = t2))
}
## REML at the restricted-likelihood maximum (reml_tau2_max: dense grid + polish), not metafor's default stop.
b_reml_cell <- function(b, se, anchor, ref = 0) {
  t2 <- reml_tau2_max(b, se^2)
  rbind(k2_pool(b, se, "REML", "wald", anchor, ref, t2 = t2),
        k2_pool(b, se, "REML", "hksj", anchor, ref, t2 = t2))
}
b_dl_cell <- function(b, se, anchor, ref = 0) {
  t2 <- k2_dl_tau2(b, se^2)
  rbind(k2_pool(b, se, "DL", "wald", anchor, ref, t2 = t2),
        k2_pool(b, se, "DL", "hksj", anchor, ref, t2 = t2))
}
## printed-value comparison at the printed precision
b_cmp3 <- function(row, hr, lo, hi) {
  ok <- abs(round(row$HR, 3) - hr) < 1e-9 && abs(round(row$lo, 3) - lo) < 1e-9 && abs(round(row$hi, 3) - hi) < 1e-9
  cbind(row, printed = sprintf("%.3f (%.3f-%.3f)", hr, lo, hi), match_3dp = ok)
}

## ---- output -----------------------------------------------------------------
k2_write <- function(x, name) {
  f <- file.path(K2_OUT, name)
  if (is.data.frame(x)) {
    utils::write.csv(x, f, row.names = FALSE)
  } else {
    writeLines(as.character(x), f)
  }
  cat("[wrote] ", name, "\n", sep = "")
  invisible(f)
}
k2_session <- function(tag) {
  k2_write(c(sprintf("Batch %s run at %s", tag, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             utils::capture.output(utils::sessionInfo())),
           sprintf("%s_sessionInfo.txt", tag))
}
## console log with input and script md5 at the top
b_begin <- function(tag, script_file, keys = c("is_v4", "mort_v2", "router", "reml")) {
  f <- file.path(K2_OUT, sprintf("%s_console.txt", tag))
  sink(f, split = TRUE)
  cat(sprintf("Batch %s -- run at %s -- R %s\n", tag, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), R.version.string))
  sp <- file.path(B_DIR, script_file)
  if (file.exists(sp)) cat(sprintf("script  %-44s md5 %s\n", script_file, unname(tools::md5sum(sp))))
  cm <- file.path(B_DIR, "b_common.R")
  if (file.exists(cm)) cat(sprintf("helper  %-44s md5 %s\n", "b_common.R", unname(tools::md5sum(cm))))
  for (k in keys) cat(sprintf("input   %-44s md5 %s (gate OK)\n", K2_INPUTS[[k]], unname(tools::md5sum(k2_path(k)))))
  cat("Label: every analysis in this batch is POST HOC unless its header says otherwise; it is reported whatever it shows.\n\n")
  invisible(f)
}
b_end <- function(tag) { k2_session(tag); sink() }
