## =============================================================================
## reml_tau2_max.R  --  REML tau^2 as the MAXIMUM of the restricted log-likelihood
##
## With few cohorts the restricted log-likelihood can be nearly flat or have more than one stationary
## point, and a single bracketing search can return a point that is not the maximum. reml_tau2_max()
## evaluates the restricted log-likelihood on a dense logarithmic grid, polishes the best grid point
## locally, and keeps whichever of the two is higher.
##
## No tau^2, slope or pooled value is hard-coded in this file. Published cells appear only as arguments
## that the caller supplies to reml_tau2_gate().
##
## Reads: nothing. Writes: nothing. Asserts only inside reml_tau2_gate().
## =============================================================================

## restricted log-likelihood, up to the additive constant
reml_rll <- function(yi, vi) function(t2) {
  w <- 1 / (vi + t2); mu <- sum(w * yi) / sum(w)
  -0.5 * (sum(log(vi + t2)) + log(sum(w)) + sum(w * (yi - mu)^2))
}

## the maximum: dense logarithmic grid, then a local polish, then keep whichever
## of the two is actually higher. The grid is what makes this robust to the
## bimodal surface that defeated the single optimize() call.
reml_tau2_max <- function(yi, vi, lo_pow = -9, hi_pow = -1, n = 200001L) {
  f  <- reml_rll(yi, vi)
  g  <- c(0, 10^seq(lo_pow, hi_pow, length.out = n))
  t0 <- g[which.max(vapply(g, f, numeric(1)))]
  o  <- optimize(function(t2) -f(t2), c(max(0, t0 / 10), t0 * 10 + 1e-9),
                 tol = .Machine$double.eps^0.5)
  if (-o$objective > f(t0)) o$minimum else t0
}

## an earlier single-call routine, kept so that the two can be printed side by side.
## NOT called by the estimator.
reml_tau2_direct_SUPERSEDED <- function(yi, vi) {
  nll <- function(t2) { if (t2 < 0) return(1e12)
    w <- 1 / (vi + t2); mu <- sum(w * yi) / sum(w)
    0.5 * (sum(log(vi + t2)) + sum(w * (yi - mu)^2) + log(sum(w))) }
  o <- optimize(nll, c(0, 1e-2)); if (nll(0) <= o$objective) 0 else o$minimum
}

## the Hartung-Knapp cell at one tau^2, t on k - 1 df (the Stage-2 construction)
reml_hksj_cell <- function(yi, vi, t2, anchor) {
  k <- length(yi); w <- 1 / (vi + t2); mu <- sum(w * yi) / sum(w)
  se <- sqrt((sum(w * (yi - mu)^2) / (k - 1)) / sum(w)); tc <- qt(0.975, k - 1)
  c(hr = exp(mu * anchor), lo = exp((mu - tc * se) * anchor),
    hi = exp((mu + tc * se) * anchor))
}

## ---- THE GATE --------------------------------------------------------------
## `published` is the three-vector the CALLER declares this pool must reproduce.
## Supply it and the run aborts on a miss; omit it and this only prints.
reml_tau2_gate <- function(yi, vi, anchor, label = "", published = NULL,
                           tol = c(hr = 0.0006, lo = 0.0006, hi = 0.0006)) {
  t_max <- reml_tau2_max(yi, vi)
  t_dir <- reml_tau2_direct_SUPERSEDED(yi, vi)
  f     <- reml_rll(yi, vi)
  cm    <- reml_hksj_cell(yi, vi, t_max, anchor)
  cd    <- reml_hksj_cell(yi, vi, t_dir, anchor)
  cat("\n", strrep("-", 78), "\n", sep = "")
  cat("REML tau^2 — likelihood maximum vs the superseded direct routine  ", label, "\n", sep = "")
  cat(strrep("-", 78), "\n", sep = "")
  cat(sprintf("  likelihood MAXIMUM        tau2 %.6e  ->  %.3f (%.3f-%.3f)   rll %.7f\n",
              t_max, cm["hr"], cm["lo"], cm["hi"], f(t_max)))
  cat(sprintf("  reml_tau2_direct (SUPERSEDED) tau2 %.6e  ->  %.3f (%.3f-%.3f)   rll %.7f\n",
              t_dir, cd["hr"], cd["lo"], cd["hi"], f(t_dir)))
  if (f(t_dir) > f(t_max))
    stop("the superseded routine found a HIGHER restricted log-likelihood than the grid;\n",
         "  the grid bounds are wrong for this pool. Refusing.", call. = FALSE)
  if (!is.null(published)) {
    d <- abs(as.numeric(cm) - as.numeric(published))
    ok <- all(d <= as.numeric(tol))
    cat(sprintf("  published cell            %.3f (%.3f-%.3f)   |d| %.4f / %.4f / %.4f   %s\n",
                published[1], published[2], published[3], d[1], d[2], d[3],
                if (ok) "PASS" else "FAIL"))
    if (!ok) {
      cat("  The likelihood maximum does not reproduce the published REML cell for this pool.\n")
      cat("  Report nothing from this run until that is settled.\n")
      stop("REML GATE FAILED", call. = FALSE)
    }
  }
  invisible(t_max)
}
