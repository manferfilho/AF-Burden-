## =============================================================================
## c09_coordinate_specification_curve.R  --  pooled-analysis batch, step 9  (run AFTER c02)
##
##
## LABEL (fixed): "post hoc; pre-fixed specification curve; measures the arbitrariness of the assigned
##          axis, not its robustness". NOT registered sensitivity #12 (which stays 'not executed'). The whole
##          distribution is reported; no cell is selected; floor configurations are flagged and the as-stored
##          configuration is marked. Reported whatever it shows.
## PRE-FIXED SPECIFICATION  The alternative coordinates were fixed beforehand (Kaplan, Van Gelder, ARTESIA,
##          Boriani, Rosman, Go-Kaiser). TWO COHORTS ARE ADDED, with the alternatives fixed here before any run:
##   Al-Gibbawi 2021 (bands <1 / 1-10 / >10 %): stored band midpoints 0.5/5.5/55 (open top closed at 100 %) |
##        lower bounds 0/1/10 | upper bounds 1/10/100
##   Luo 2025 (low / high burden, cut-off 15.29 %): stored group medians 3.61/47.91 | range midpoints
##        7.645/57.645 ((0+15.29)/2 and (15.29+100)/2)
##   Grid: full factorial on the roster; OLD Pool B 5x4x4x2x2x2 = 640, Pool A 160 (controls); NEW Pool B+
##        640 x 3 x 2 = 3840, Pool A+ 960; Stage 1 reported routes; PM root + HKSJ at 6.6 %.
##   Summary: min/quartiles/max of HR and I2, share of configurations whose HK lower bound > 1, separately with
##        and without FLOOR configurations; the as-stored row marked. Scaling display (non-inferential): the
##        duration cohorts' slopes divided by f, f in [0.05, 1] (25 log-spaced values); no f is selected.
##   Marginals of the two NEW cohorts (descriptive): for each of their coordinate variants, the distribution of
##        HR over the grid.
##   follow-up for the FLOOR rules: frame column follow_up_months_median (fallbacks 30 and 42 months).
## OUTPUTS  out/c09_console.txt, c09_grid_poolB_old.csv, c09_grid_poolA_old.csv, c09_grid_poolB_new.csv,
##          c09_grid_poolA_new.csv, c09_summary.csv, c09_marginals_new_cohorts.csv, c09_scaling_display.csv,
##          c09_controls.csv, c09_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c09", "c09_coordinate_specification_curve.R")
ctrl <- list()

fd <- function(h_lo, h_hi) (h_lo + h_hi) / 2 / 24 * 100
implied <- function(hours, months) hours / (months * 30.4375 * 24) * 100

summ <- function(g, pool, set, label) data.frame(roster_set = set, pool = pool, set = label, n = nrow(g),
  HR_min = min(g$HR), HR_q25 = stats::quantile(g$HR, 0.25, names = FALSE), HR_median = stats::median(g$HR),
  HR_q75 = stats::quantile(g$HR, 0.75, names = FALSE), HR_max = max(g$HR),
  I2_min = min(g$I2), I2_max = max(g$I2), share_HKlower_above_1 = mean(g$lo > 1),
  as_stored_HR = g$HR[g$as_stored][1], as_stored_lo = g$lo[g$as_stored][1], as_stored_hi = g$hi[g$as_stored][1], stringsAsFactors = FALSE)

DURATION <- c("Kaplan-2019", "Van-Gelder-2017", "Boriani-2014", "ARTESIA-2024")
fgrid <- exp(seq(log(0.05), 0, length.out = 25))
grids <- list(); sm <- list(); etab <- list(); marg <- list()
for (set in c("old", "new")) {
  pB <- C_POOLS[[paste0("B_", set)]]; pA <- C_POOLS[[paste0("A_", set)]]
  is_B <- c_read_pool(pB)
  fu_months <- function(s, fallback) {
    zz <- if ("follow_up_months_median" %in% names(is_B)) suppressWarnings(as.numeric(is_B$follow_up_months_median[is_B$study_id == s])) else numeric(0)
    zz <- zz[is.finite(zz)]; if (length(zz)) zz[1] else fallback
  }
  fu_vg <- fu_months("Van-Gelder-2017", 30); fu_ar <- fu_months("ARTESIA-2024", 42)
  cat(sprintf("[%s roster] follow-up used for FLOOR rules: Van Gelder %.1f months, ARTESIA %.1f months\n", set, fu_vg, fu_ar))
  VAR <- list(
    "Kaplan-2019" = list(stored = c(0, 3, 90),
                         fday_mid = c(0, fd(0.1, 23.5), fd(23.5, 24)),
                         geomean = c(0, sqrt(0.1 * 23.5) / 24 * 100, sqrt(23.5 * 24) / 24 * 100),
                         lower = c(0, 0.1 / 24 * 100, 23.5 / 24 * 100),
                         upper = c(0, 23.5 / 24 * 100, 100)),
    "Van-Gelder-2017" = list(stored = c(0, 0.5, 25, 90),
                             fday_mid = c(0, fd(0.1, 6), fd(6, 24), 100),
                             min_implied = c(0, implied(3.05, fu_vg), implied(15, fu_vg), implied(24, fu_vg)),
                             equal = c(0, 30, 60, 90)),
    "ARTESIA-2024" = list(stored = c(0.05, 2, 25),
                          fday_mid = c(fd(0, 1), fd(1, 6), fd(6, 24)),
                          min_implied = c(implied(0.5, fu_ar), implied(3.5, fu_ar), implied(15, fu_ar)),
                          equal = c(0.05, 12.5, 25)),
    "Boriani-2014" = list(stored = NULL, top_23_5 = "top"),
    "Rosman-2026" = list(stored = c(15, 45, 75, 95), earlier = c(5, 25, 60, 92)),
    "Go-Kaiser-2018" = list(stored = c(2.04, 27.06), lower_mid = c(5.7, 27.06)),
    "Al-Gibbawi-2021" = list(stored = c(0.5, 5.5, 55), lower = c(0, 1, 10), upper = c(1, 10, 100)),
    "Luo-2025" = list(stored = c(3.61, 47.91), range_mid = c(7.645, 57.645)))
  for (s in pB$roster) for (nm in names(VAR[[s]])) if (!is.null(VAR[[s]][[nm]]) && !identical(VAR[[s]][[nm]], "top"))
    cat(sprintf("  %-16s %-12s %s\n", s, nm, paste(round(VAR[[s]][[nm]], 3), collapse = "/")))
  apply_variant <- function(d, s, name) {
    v <- VAR[[s]][[name]]; i <- which(d$study_id == s)
    if (is.null(v)) return(d)
    if (identical(v, "top")) { j <- i[which.max(d$burden_value[i])]; d$burden_value[j] <- fd(23, 23.5); return(d) }
    o <- i[order(d$burden_value[i])]
    stopifnot(length(o) == length(v), isTRUE(all.equal(sort(d$burden_value[i]), VAR[[s]]$stored)))
    d$burden_value[o] <- v
    d
  }
  grid_for <- function(roster) {
    g <- expand.grid(lapply(VAR[roster], names), stringsAsFactors = FALSE)
    d0 <- is_B[is_B$study_id %in% roster, ]
    out <- vector("list", nrow(g))
    for (r in seq_len(nrow(g))) {
      d <- d0
      for (s in roster) d <- apply_variant(d, s, g[r, s])
      s1 <- c_s1(d, "is")
      p  <- k2_pool(s1$b, s1$se, "PM", "hksj", ANCHOR_IS)
      out[[r]] <- cbind(g[r, , drop = FALSE], p[, c("beta", "tau2", "I2", "HR", "lo", "hi")])
    }
    res <- do.call(rbind, out); rownames(res) <- NULL
    res$floor_config <- apply(res[, roster, drop = FALSE], 1, function(z) any(z == "min_implied"))
    res$as_stored    <- apply(res[, roster, drop = FALSE], 1, function(z) all(z == "stored"))
    res
  }
  gB <- grid_for(pB$roster); gA <- grid_for(pA$roster)
  cat(sprintf("[%s roster] grid sizes: Pool %s %d, Pool %s %d\n", set, pB$pool, nrow(gB), pA$pool, nrow(gA)))
  c_write(gB, sprintf("c09_grid_poolB_%s.csv", set)); c_write(gA, sprintf("c09_grid_poolA_%s.csv", set))
  grids[[set]] <- list(A = gA, B = gB, pA = pA, pB = pB)
  sm[[set]] <- rbind(summ(gA, pA$pool, set, "all configurations"), summ(gA[!gA$floor_config, ], pA$pool, set, "without FLOOR configurations"),
                     summ(gB, pB$pool, set, "all configurations"), summ(gB[!gB$floor_config, ], pB$pool, set, "without FLOOR configurations"))
  ## marginals of the two new cohorts (new roster only)
  if (set == "new") for (nmG in c("A", "B")) for (s in C_NEW_IS) {
    g <- grids[[set]][[nmG]]
    marg[[length(marg) + 1]] <- do.call(rbind, lapply(sort(unique(g[[s]])), function(v) { z <- g[g[[s]] == v, ]
      data.frame(pool = grids[[set]][[paste0("p", nmG)]]$pool, cohort = s, variant = v, n = nrow(z), HR_min = min(z$HR), HR_median = stats::median(z$HR),
                 HR_max = max(z$HR), share_HKlower_above_1 = mean(z$lo > 1), stringsAsFactors = FALSE) }))
  }
  ## C2 one-parameter scaling display (non-inferential)
  s1B <- c_pool_s1(pB); s1A <- c_sub(s1B, pA$roster)
  etab[[set]] <- do.call(rbind, lapply(list(list(pool = pA$pool, s = s1A), list(pool = pB$pool, s = s1B)), function(z) do.call(rbind, lapply(fgrid, function(f) {
    dmask <- z$s$study %in% DURATION
    b <- ifelse(dmask, z$s$b / f, z$s$b); se <- ifelse(dmask, z$s$se / f, z$s$se)
    r <- k2_pool(b, se, "PM", "hksj", 10); data.frame(roster_set = set, pool = z$pool, f = f, HR_per10pp = r$HR, lo = r$lo, hi = r$hi, I2 = r$I2, stringsAsFactors = FALSE)
  }))))
}
smm <- do.call(rbind, sm); rownames(smm) <- NULL
c_write(smm, "c09_summary.csv")
cat("\nSpecification-curve summary (fixed reading: measures the arbitrariness of the axis, not its robustness):\n"); print(smm, digits = 5)
mg <- do.call(rbind, marg); rownames(mg) <- NULL
c_write(mg, "c09_marginals_new_cohorts.csv")
cat("\nMarginals of the two new cohorts' coordinate variants (descriptive):\n"); print(mg, digits = 5)
et <- do.call(rbind, etab); rownames(et) <- NULL
c_write(et, "c09_scaling_display.csv")
for (set in c("old", "new")) {
  e <- et[et$roster_set == set, ]
  cat(sprintf("\nScaling display (%s roster): any per-10-pp HK interval excluding 1 over f in [0.05, 1]: %s (display only; no f is selected)\n", set, any(e$lo > 1 | e$hi < 1)))
}

## controls (old rosters)
go <- grids$old
ctrl[[1]] <- c_control("c09 grid Pool B (640)", go$B, "b09_grid_poolB.csv", ROSTER_B, c("beta", "tau2", "I2", "HR", "lo", "hi", "floor_config", "as_stored"), rtol = 1e-8)
ctrl[[2]] <- c_control("c09 grid Pool A (160)", go$A, "b09_grid_poolA.csv", ROSTER_A, c("beta", "tau2", "I2", "HR", "lo", "hi", "floor_config", "as_stored"), rtol = 1e-8)
ctrl[[3]] <- c_control("c09 summary", smm[smm$roster_set == "old", ], "b09_summary.csv", c("pool", "set"),
                       c("n", "HR_min", "HR_q25", "HR_median", "HR_q75", "HR_max", "I2_min", "I2_max", "share_HKlower_above_1", "as_stored_HR", "as_stored_lo", "as_stored_hi"), rtol = 1e-8)
ctrl[[4]] <- c_control("c09 scaling display (by position)", et[et$roster_set == "old", ], "b09_scaling_display.csv", NULL, c("HR_per10pp", "lo", "hi", "I2"), rtol = 1e-8)
c_control_write(ctrl, "c09")
c_end("c09")
