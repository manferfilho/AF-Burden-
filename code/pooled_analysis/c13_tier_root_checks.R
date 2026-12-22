## =============================================================================
## c13_tier_root_checks.R  --  Pooled-analysis batch, check 13 + 13b  (Pool A / A+)
##
##
## PURPOSE  Document the Paule-Mandel root of the monitoring-tier moderator model (Pool A / A+, independence
##          construction, moderator Tier 1 = 1, Tier 2 = 2) and the metafor tolerance behaviour, so that the cells
##          of c06_tier_cells.csv can be read against the direct root. On the old roster the controls are these
##          (the direct root of Q_E = k - p is 3.998888e-05; metafor's default stop 6.449018e-05;
##          control = list(tol = 1e-14) returns the direct root). On the new roster the same equations are solved
##          again (k = 7, p = 2, k - p = 5). The registered Paule-Mandel estimating equation of the moderator
##          model is Q_E(tau2) = k - p; which cell is reported is the authors' decision.
## SPECIFICATION
##   Q_E(tau2) = sum w_i (y_i - x_i' b(tau2))^2, w_i = 1/(v_i + tau2), b(tau2) the weighted least-squares fit.
##   (1) Q_E at tau2 = 0, at the direct roots of Q_E = k - p and Q_E = k - 1 (uniroot, interval [0, 1], tol 1e-14;
##       a root of 0 is returned when Q_E(0) is already below the target) and at metafor's PM tau2 under
##       control = list(threshold = 1e-14, maxiter = 1e5) (the strict-threshold call); on the OLD roster also at the two printed
##       candidates 4.00e-5 and 6.45e-5.
##   (2) at each tau2: beta_tier, SE and p under z, SE and p under metafor's unmodified Hartung-Knapp, and p on
##       t(k - p) without the scaling.
##   (3) metafor rma(method = "PM", test = "knha") with default control, with control = list(tol = 1e-14) and
##       with the strict-threshold call, and stats::uniroot(Q_E - (k - p), c(0, 100)) at R's default tolerance and at 1e-14, for
##       the tier model and the intercept-only model (target k - 1).
## OUTPUTS  out/c13_console.txt, c13_tier_root_check.csv, c13_QE_grid.csv, c13b_pm_tol_check.csv,
##          c13_controls.csv, c13_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c13", "c13_tier_root_checks.R", keys = c("is_v4", "router", "reml"))
if (!requireNamespace("metafor", quietly = TRUE)) stop("needs metafor", call. = FALSE)
ctrl <- list()

tabs13 <- list(); grids13 <- list(); tabs13b <- list()
for (set in c("old", "new")) {
  pA <- C_POOLS[[paste0("A_", set)]]; dA <- c_read_pool(pA); s1 <- c_s1(dA, "is")
  y <- s1$b_indep; v <- s1$se_indep^2; x <- unname(TIERV[s1$study]); k <- length(y); p <- 2L
  stopifnot(k == length(pA$roster), all(!is.na(x)))
  cat(sprintf("\n[%s roster] Pool %s, independence construction: k = %d, p = %d (k - p = %d; k - 1 = %d)\n", set, pA$pool, k, p, k - p, k - 1))
  print(data.frame(study = s1$study, tier = x, b_indep = signif(y, 6), se_indep = signif(sqrt(v), 6)), row.names = FALSE)

  QE <- function(t2, X = cbind(1, x)) {
    w <- 1 / (v + t2)
    bhat <- solve(crossprod(X * sqrt(w)), crossprod(X * w, y))
    sum(w * (y - X %*% bhat)^2)
  }
  cells_at <- function(t2, label) {
    fz <- metafor::rma(yi = y, vi = v, mods = ~ x, tau2 = t2, test = "z")
    fk <- metafor::rma(yi = y, vi = v, mods = ~ x, tau2 = t2, test = "knha")
    bz <- as.numeric(stats::coef(fz))[2]; sez <- fz$se[2]
    data.frame(roster_set = set, label = label, tau2 = t2, QE = QE(t2), QE_minus_kp = QE(t2) - (k - p), QE_minus_k1 = QE(t2) - (k - 1),
               beta_tier = bz, se_z = sez, p_z = fz$pval[2], se_knha = fk$se[2], p_knha = fk$pval[2],
               p_t_unscaled = 2 * stats::pt(-abs(bz / sez), df = k - p), df_resid = k - p, q_scaling = fk$se[2] / sez, stringsAsFactors = FALSE)
  }
  root_of <- function(target, upper = 1, tol = 1e-14) {
    if (QE(0) <= target) return(0)
    tryCatch(stats::uniroot(function(t2) QE(t2) - target, c(0, upper), tol = tol)$root, error = function(e) NA_real_)
  }
  root_kp <- root_of(k - p); root_k1 <- root_of(k - 1)
  f_pm <- metafor::rma(yi = y, vi = v, mods = ~ x, method = "PM", test = "knha", control = list(threshold = 1e-14, maxiter = 1e5))
  cat(sprintf("metafor rma(method = 'PM', threshold = 1e-14, maxiter = 1e5): tau2 = %.6e; its Q_E = %.6f (target k - p = %d)\n", f_pm$tau2, QE(f_pm$tau2), k - p))
  cat(sprintf("direct root of Q_E = k - p: tau2 = %.6e | direct root of Q_E = k - 1: tau2 = %.6e\n", root_kp, root_k1))
  lst <- list(cells_at(0, "tau2 = 0 (old printed: 0.0080 z / 0.0769 t3-unscaled; metafor knha 0.228)"))
  if (set == "old") lst <- c(lst, list(cells_at(4.00e-5, "tau2 = 4.00e-5 (old printed direct solution; p 0.0201 z / 0.103 HK)"),
                                       cells_at(6.45e-5, "tau2 = 6.45e-5 (old metafor PM default; p 0.028 z / 0.081 knha)")))
  lst <- c(lst, list(cells_at(root_kp, "direct root of Q_E = k - p"), cells_at(root_k1, "direct root of Q_E = k - 1"),
                     cells_at(f_pm$tau2, "metafor PM root, threshold 1e-14")))
  tab <- do.call(rbind, lst)
  tabs13[[set]] <- tab
  cat("\nTier moderator model - candidate tau2 values, the equation each one solves, and the p-values under each construction:\n"); print(tab, digits = 5)
  grid <- data.frame(tau2 = c(seq(0, 2e-4, by = 5e-6), if (set == "old") c(4.00e-5, 6.45e-5), root_kp, f_pm$tau2))
  grid <- grid[order(grid$tau2), , drop = FALSE]; grid$QE <- vapply(grid$tau2, QE, numeric(1)); grid <- cbind(roster_set = set, grid)
  grids13[[set]] <- grid

  ## ---- tolerance checks ------------------------------------------------------------------------------------
  qe_fun <- function(t2, X) { w <- 1 / (v + t2); bhat <- solve(crossprod(X * sqrt(w)), crossprod(X * w, y)); sum(w * (y - X %*% bhat)^2) }
  row13b <- function(model, call_label, fit, X, pp) {
    data.frame(roster_set = set, model = model, call = call_label, tau2 = fit$tau2, QE_at_tau2 = qe_fun(fit$tau2, X), target_k_minus_p = k - pp,
               beta_last = as.numeric(stats::coef(fit))[pp], se_last = fit$se[pp], p_last = fit$pval[pp], test = fit$test, stringsAsFactors = FALSE)
  }
  out <- list()
  for (mod in c("tier moderator", "intercept only")) {
    X <- if (mod == "tier moderator") cbind(1, x) else cbind(rep(1, k)); pp <- ncol(X)
    fits <- if (mod == "tier moderator") list(
      "default control"                          = metafor::rma(yi = y, vi = v, mods = ~ x, method = "PM", test = "knha"),
      "control = list(tol = 1e-14)"              = metafor::rma(yi = y, vi = v, mods = ~ x, method = "PM", test = "knha", control = list(tol = 1e-14)),
      "control = list(threshold = 1e-14, maxiter = 1e5) [the strict-threshold call]" = metafor::rma(yi = y, vi = v, mods = ~ x, method = "PM", test = "knha", control = list(threshold = 1e-14, maxiter = 1e5)))
    else list(
      "default control"                          = metafor::rma(yi = y, vi = v, method = "PM", test = "knha"),
      "control = list(tol = 1e-14)"              = metafor::rma(yi = y, vi = v, method = "PM", test = "knha", control = list(tol = 1e-14)),
      "control = list(threshold = 1e-14, maxiter = 1e5)" = metafor::rma(yi = y, vi = v, method = "PM", test = "knha", control = list(threshold = 1e-14, maxiter = 1e5)))
    for (nm in names(fits)) out[[length(out) + 1]] <- row13b(mod, nm, fits[[nm]], X, pp)
    target <- k - pp
    for (tl in c(.Machine$double.eps^0.25, 1e-14)) {
      r <- if (qe_fun(0, X) <= target) 0 else stats::uniroot(function(t2) qe_fun(t2, X) - target, c(0, 100), tol = tl)$root
      out[[length(out) + 1]] <- data.frame(roster_set = set, model = mod, call = sprintf("stats::uniroot(Q_E - (k - p), c(0, 100), tol = %.3e) [outside metafor]", tl),
                                           tau2 = r, QE_at_tau2 = qe_fun(r, X), target_k_minus_p = target, beta_last = NA_real_, se_last = NA_real_, p_last = NA_real_, test = NA_character_, stringsAsFactors = FALSE)
    }
  }
  tabs13b[[set]] <- do.call(rbind, out)
}
tab13 <- do.call(rbind, tabs13); rownames(tab13) <- NULL
grid13 <- do.call(rbind, grids13); rownames(grid13) <- NULL
tab13b <- do.call(rbind, tabs13b); rownames(tab13b) <- NULL
c_write(tab13, "c13_tier_root_check.csv"); c_write(grid13, "c13_QE_grid.csv"); c_write(tab13b, "c13b_pm_tol_check.csv")
cat("\nPaule-Mandel tau2 by call (tier model: target Q_E = k - p; intercept-only: target k - 1):\n"); print(tab13b, digits = 7, row.names = FALSE)
for (set in c("old", "new")) {
  tm <- tab13b[tab13b$roster_set == set & tab13b$model == "tier moderator", ]
  cat(sprintf("\n[%s roster] fixed reading: tol = 1e-14 gives tau2 = %.6e with Q_E = %.6f (target %d); default control gives %.6e. If the tol = 1e-14 call returns the direct root, the metafor value of c06 under the default control is a default-tolerance stopping point of the same equation; the printed cells stand in every case.\n",
              set, tm$tau2[tm$call == "control = list(tol = 1e-14)"], tm$QE_at_tau2[tm$call == "control = list(tol = 1e-14)"], tm$target_k_minus_p[1], tm$tau2[tm$call == "default control"]))
}

## controls (by position: the archived labels carry non-ASCII characters)
t13o <- tab13[tab13$roster_set == "old", ]; t13o$p_t3_unscaled <- t13o$p_t_unscaled
ctrl[[1]] <- c_control("c13 tier root check", t13o, "b13_tier_root_check.csv", NULL,
                       c("tau2", "QE", "QE_minus_kp", "QE_minus_k1", "beta_tier", "se_z", "p_z", "se_knha", "p_knha", "p_t3_unscaled", "q_scaling"), rtol = 1e-7, atol = 1e-12)
g13o <- grid13[grid13$roster_set == "old", ]; g13o <- g13o[!duplicated(signif(g13o$tau2, 12)), ]   # the PM-root point may coincide with a grid point
ctrl[[2]] <- c_control("c13 QE grid", g13o, "b13_QE_grid.csv", "tau2", "QE", rtol = 1e-7, atol = 1e-12)   # keyed by tau2: this grid also carries the PM-root point
ctrl[[3]] <- c_control("c13b PM tolerance check", tab13b[tab13b$roster_set == "old", ], "b13b_pm_tol_check.csv", NULL,
                       c("tau2", "QE_at_tau2", "target_k_minus_p", "beta_last", "se_last", "p_last"), rtol = 1e-7, atol = 1e-12)
c_control_write(ctrl, "c13")
c_end("c13")
