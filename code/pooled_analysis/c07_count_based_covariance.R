## =============================================================================
## c07_count_based_covariance.R  --  pooled-analysis batch, step 7
##
##
## LABEL    "Registered covariance method (Greenland-Longnecker, protocol 3.8.1), executed after results were
##          known" = POST HOC as an executed analysis. ADOPTION RULE (fixed before the run): the
##          executed approximation (the reported routes) STAYS the reported route whatever this shows; this
##          output is one Supplement table beside it, reported whatever it shows.
## SPECIFICATION  On the OLD rosters (controls) and the NEW rosters. Per-study count-based route:
##   Chew 2022            GL fitted cells, "ci", counts from data/chew_2022_death_counts.csv (md5-gated)
##   Peigh-Circ 2024, Van Gelder 2017, ARTESIA 2024    GL fitted cells, "ci", frame counts (only if complete)
##   Al-Gibbawi 2021 (NEW) GL fitted cells, "ci", frame counts. The counts are DERIVED (Figure 4A digitisation)
##                        and the risk ratios were computed from them, so fitted cells reproduce the observed
##                        cells; the reported route 2 uses the odds-form variance of the router for the covariance
##                        (the SE of its log HR is the Katz risk-ratio form, derived in c_common.R; two different quantities)
##   CASTLE-AF 2021, Go-Kaiser 2018, Luo-2025 (NEW)    single contrast: unchanged
##   Kaplan 2019          observed person-time counts ("ir"); Boriani 2014 GL fitted cells "ir" with person-years
##   Rosman 2026          independent (no count basis)
##   pooled   PM root + unmodified HKSJ (and Wald); three routes side by side: reported (declared routes),
##            count-based, all-independence; anchors 6.6 % (stroke A, B, A+, B+) and 11.4 % (mortality)
## OUTPUTS  out/c07_console.txt, c07_stage1_by_covariance.csv, c07_pools_by_covariance.csv, c07_correlations.txt,
##          c07_controls.csv, c07_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c07", "c07_count_based_covariance.R")
ctrl <- list()

chew_file <- c_path("chew")
cat(sprintf("input   data/chew_2022_death_counts.csv md5 %s (gate OK)\n", unname(tools::md5sum(chew_file))))
chew <- utils::read.csv(chew_file, stringsAsFactors = FALSE); chew <- chew[order(chew$category_order), ]
CHEW_N <- as.numeric(chew$N); CHEW_D <- as.numeric(chew$deaths)
cat("Chew counts (referent first): N =", paste(CHEW_N, collapse = "/"), " deaths =", paste(CHEW_D, collapse = "/"), "\n")
cat("\n")

corr_log <- character(0)
study_slope <- function(g, mode) {
  s <- g$study_id[1]; ref <- g[as.numeric(g$dose_reference_indicator) == 1, ][1, ]; nz <- g[as.numeric(g$dose_reference_indicator) != 1, ]
  x <- nz$burden_value - ref$burden_value; y <- nz$log_HR; v <- nz$log_se^2
  if (length(v) == 1L) return(c(k2_gls_slope(x, y, matrix(v, 1, 1)), spec = "single contrast"))
  S <- diag(v, nrow = length(v)); spec <- "independent"
  if (mode == "counts") {
    if (s == "Chew-2022") {
      S <- k2_gl_cov_fitted(y, v, CHEW_D, CHEW_N, "ci"); spec <- "GL fitted cells, ci, versioned input file"
    } else if (s %in% c("Peigh-Circ-2024", "Van-Gelder-2017", "ARTESIA-2024", "Al-Gibbawi-2021")) {
      A <- as.numeric(c(ref$arm_n_events, nz$arm_n_events)); N <- as.numeric(c(ref$arm_n_total, nz$arm_n_total))
      if (all(is.finite(A)) && all(is.finite(N)) && all(A > 0) && all(N > 0)) {
        S <- k2_gl_cov_fitted(y, v, A, N, "ci")
        spec <- if (s == "Al-Gibbawi-2021") "GL fitted cells, ci, frame counts (DERIVED counts)" else "GL fitted cells, ci, frame counts"
      } else spec <- "independent (frame counts incomplete)"
    } else if (s == "Kaplan-2019") {
      S <- k2_cov_observed_ir(v, as.numeric(nz$arm_n_events), as.numeric(ref$arm_n_events)); spec <- "observed person-time counts, ir"
    } else if (s == "Boriani-2014") {
      S <- k2_gl_cov_fitted(y, v, as.numeric(c(ref$arm_n_events, nz$arm_n_events)),
                            as.numeric(c(ref$arm_person_years, nz$arm_person_years)), "ir"); spec <- "GL fitted cells, ir, person-years"
    }
  }
  if (length(v) > 1L) {
    R <- stats::cov2cor(S)
    corr_log <<- c(corr_log, sprintf("%-16s %-52s off-diagonal correlations: %s", s, spec, paste(signif(R[upper.tri(R)], 3), collapse = ", ")))
  }
  c(k2_gls_slope(x, y, S), spec = spec)
}
run <- function(d, outcome, mode, anchor, label) {
  routes <- if (outcome == "is") ROUTES_IS_C else ROUTES_MORT_C
  if (mode == "reported") {
    s1 <- k2_stage1(d, routes); s1 <- data.frame(study = s1$study, b = s1$b, se = s1$se, spec = paste("declared route", s1$route))
  } else if (mode == "independence") {
    s1 <- k2_stage1(d, routes); s1 <- data.frame(study = s1$study, b = s1$b_indep, se = s1$se_indep, spec = "independent")
  } else {
    s1 <- do.call(rbind, lapply(unique(d$study_id), function(s) {
      r <- study_slope(d[d$study_id == s, ], mode)
      data.frame(study = s, b = as.numeric(r[["b"]]), se = as.numeric(r[["se"]]), spec = r[["spec"]])
    }))
  }
  t2 <- k2_pm_tau2(s1$b, s1$se^2)
  list(stage1 = cbind(analysis = label, s1),
       pool = rbind(cbind(analysis = label, k2_pool(s1$b, s1$se, "PM", "hksj", anchor, t2 = t2)),
                    cbind(analysis = label, k2_pool(s1$b, s1$se, "PM", "wald", anchor, t2 = t2))))
}
## labels: the OLD labels are those of the earlier run (so the controls can be matched); the NEW rosters carry their own pool label
printed_ind <- c(B = " (printed SENS-08: 1.067 (0.972-1.171))", A = " (printed SENS-08: 1.079 (0.955-1.220))")
lab <- function(p, mode) {
  if (p$outcome == "mort") return(switch(mode, reported = "mortality, reported (declared routes)",
                                          counts = "mortality, GL fitted cells (registered method, executed late)", independence = "mortality, all-independence"))
  switch(mode, reported = sprintf("stroke Pool %s, reported (declared routes)", p$pool),
               counts = sprintf("stroke Pool %s, GL fitted cells + Kaplan person-time (registered method, executed late)", p$pool),
               independence = sprintf("stroke Pool %s, all-independence%s", p$pool, if (p$set == "old") printed_ind[[p$pool]] else ""))
}
R <- list()
for (p in C_POOLS) {
  d <- c_read_pool(p)
  for (mode in c("reported", "counts", "independence")) {
    r <- run(d, p$outcome, mode, p$anchor, lab(p, mode))
    r$stage1 <- cbind(roster_set = p$set, pool = p$pool, r$stage1); r$pool <- cbind(roster_set = p$set, pool = p$pool, r$pool)
    R[[length(R) + 1]] <- r
  }
}
st <- do.call(rbind, lapply(R, `[[`, "stage1")); po <- do.call(rbind, lapply(R, `[[`, "pool")); rownames(st) <- NULL; rownames(po) <- NULL
c_write(st, "c07_stage1_by_covariance.csv"); c_write(po, "c07_pools_by_covariance.csv"); c_write(unique(corr_log), "c07_correlations.txt")
cat("Stage-1 slopes by covariance route:\n"); print(st, digits = 5)
cat("\nPooled (PM + HKSJ / Wald):\n"); print(po[, c("roster_set", "analysis", "ci", "k", "tau2", "I2", "HR", "lo", "hi")], digits = 5)
cat("\nWithin-study correlations:\n"); cat(paste(unique(corr_log), collapse = "\n"), "\n")
ctrl[[1]] <- c_control("c07 stage1 by covariance", st[st$roster_set == "old", ], "b07_stage1_by_covariance.csv", c("analysis", "study"), c("b", "se", "spec"))
ctrl[[2]] <- c_control("c07 pools by covariance", po[po$roster_set == "old", ], "b07_pools_by_covariance.csv", c("analysis", "method", "ci"),
                       c("k", "beta", "se", "tau2", "Q", "I2", "contrast", "HR", "lo", "hi"))
cat("\nFixed reading: the reported route stays the reported route; this table is reported beside it whatever it shows (CH-12).\n")
c_control_write(ctrl, "c07")
c_end("c07")
