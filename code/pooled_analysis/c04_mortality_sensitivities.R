## =============================================================================
## c04_mortality_sensitivities.R  --  pooled-analysis batch, step 4  (with the mortality sensitivity rows)
##
##
## LABEL    ALL POST HOC (results known); S5 is registered #13 executed late; the k = 2 fits are
##          DESCRIPTIVE; the word "robust" is not available to any of these results. Reported whatever
##          they show; none replaces the reported pool.
## SPECIFICATION  (11.4 % vs 0 % and per 10 pp; PM root + unmodified HKSJ; reported routes):
##   S0 reported pool            S1 CASTLE-AF direction inverted (HR 1/1.26, same log-SE)
##   S2 CASTLE-AF appendix estimate re-expressed (1/0.89, SE from 1/1.45-1/0.54 CI)
##   S3 Peigh SE floor sqrt(1/deaths)   S4 without CASTLE-AF   S5 percent-of-time only (without Peigh)
##   Run on the OLD roster (k = 3; CONTROL against the outputs of an earlier run) and on the NEW roster M+ (k = 4,
##   Luo-2025 added). On the new roster S4 leaves Chew + Peigh + Luo (k = 3) and S5 leaves Chew + CASTLE-AF
##   + Luo (k = 3).
## MORTALITY SENS ROWS (QUIPS from the ratings declared in c_common.R,
##   monitoring tier and publication year from the frame, exposure family from the declared construct table):
##   SENS-01 = SENS-05 leave-one-out | SENS-02 and SENS-03 (High-RoB excluded = Low-or-Moderate only)
##   SENS-07 published 2018 or later | SENS-09 = SENS-13 percent-of-time cohorts only (registered #9 and #13)
##   SENS-11 CIED/ICM only (monitoring Tier 1).  SENS-04, -06, -08, -10, -12: moot or reported elsewhere (c07).
## OUTPUTS  out/c04_console.txt, c04_mortality_sensitivities.csv, c04_mortality_sens_rows.csv,
##          c04_controls.csv, c04_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c04", "c04_mortality_sensitivities.R")
ctrl <- list()

printed_old <- c(S0_reported = "1.055 (0.969-1.148)", S1_castle_inverted = "1.040 (0.903-1.197)", S2_castle_appendix = "1.052 (0.965-1.148)",
                 S3_peigh_se_floor = "1.058 (0.979-1.143)", S4_without_castle_k2 = "1.056 (0.731-1.525)", S5_pct_time_only_k2 = "1.087 (1.025-1.152)")

run_set <- function(set) {
  p <- C_POOLS[[paste0("M_", set)]]; d0 <- c_read_pool(p)
  is_castle_eff <- d0$study_id == "CASTLE-AF-2021" & as.numeric(d0$dose_reference_indicator) == 0
  stopifnot(sum(is_castle_eff) == 1, abs(exp(as.numeric(d0$log_HR[is_castle_eff])) - 1.26) < 1e-6)
  is_peigh_eff <- d0$study_id == "Peigh-Circ-2024" & as.numeric(d0$dose_reference_indicator) == 0
  set_castle <- function(d, hr, lo, hi, keep_se = FALSE) {
    se_old <- as.numeric(d$log_se[is_castle_eff])
    for (cc in c("HR_reported", "HR_ci_lower", "HR_ci_upper")) if (cc %in% names(d)) d[[cc]][is_castle_eff] <- c(HR_reported = hr, HR_ci_lower = lo, HR_ci_upper = hi)[[cc]]
    d$log_HR[is_castle_eff] <- log(hr)
    d$log_se[is_castle_eff] <- if (keep_se) se_old else (log(hi) - log(lo)) / (2 * stats::qnorm(0.975))
    d
  }
  peigh_floor <- function(d) {
    deaths <- suppressWarnings(as.numeric(d$arm_n_events[is_peigh_eff]))
    if (any(!is.finite(deaths)) || any(deaths <= 0)) {
      cat("S3: Peigh arm_n_events not available in the frame for every non-reference row -> S3 NOT COMPUTED.\n"); return(NULL)
    }
    se_old <- as.numeric(d$log_se[is_peigh_eff]); se_new <- pmax(se_old, sqrt(1 / deaths))
    cat(sprintf("S3 (%s roster): Peigh rows deaths = %s | SE reported = %s | SE floored = %s\n", set, paste(deaths, collapse = "/"),
                paste(signif(se_old, 4), collapse = "/"), paste(signif(se_new, 4), collapse = "/")))
    d$log_se[is_peigh_eff] <- se_new; d
  }
  scen <- list(
    S0_reported          = d0,
    S1_castle_inverted   = set_castle(d0, 1 / 1.26, 1 / 2.29, 1 / 0.69, keep_se = TRUE),
    S2_castle_appendix   = set_castle(d0, 1 / 0.89, 1 / 1.45, 1 / 0.54),
    S3_peigh_se_floor    = peigh_floor(d0),
    S4_without_castle_k2 = d0[d0$study_id != "CASTLE-AF-2021", ],
    S5_pct_time_only_k2  = d0[d0$study_id != "Peigh-Circ-2024", ])
  scen <- scen[!vapply(scen, is.null, logical(1))]
  label <- c(S0_reported = "reported pool (old roster: the gate reproduces the reported value)",
             S1_castle_inverted = "POST HOC: CASTLE-AF p.599 estimate read as <50% vs >=50% (display beside S0 = 'both codings')",
             S2_castle_appendix = "POST HOC: CASTLE-AF appendix Suppl Table 3 (n = 339) estimate, re-expressed",
             S3_peigh_se_floor = "POST HOC: Peigh SEs floored at sqrt(1/deaths) (lower bound; omits the reference term)",
             S4_without_castle_k2 = "POST HOC: without CASTLE-AF",
             S5_pct_time_only_k2 = "registered #13 (pattern-excluded), executed late: percent-of-time cohorts only (CASTLE-AF direction assumed)")
  res <- do.call(rbind, lapply(names(scen), function(nm) {
    d <- scen[[nm]]; s1 <- c_s1(d, "mort")
    r <- c_cells(s1, ANCHOR_MORT, nm, label[[nm]])
    r$castle_b <- if ("CASTLE-AF-2021" %in% s1$study) s1$b[s1$study == "CASTLE-AF-2021"] else NA_real_
    r
  }))
  res <- res[, c("scenario", "k", "studies", "castle_b", "PM_HR", "PM_HK_lo", "PM_HK_hi", "PM_Wald_lo", "PM_Wald_hi", "FE_HR", "FE_lo", "FE_hi",
                 "tau2", "I2", "per10pp_HR", "per10pp_lo", "per10pp_hi", "note")]
  res <- cbind(roster_set = set, res)
  res$printed_old <- if (set == "old") unname(printed_old[res$scenario]) else NA_character_
  res$text <- c_fmt(res$PM_HR, res$PM_HK_lo, res$PM_HK_hi)
  res$match_printed_3dp <- if (set == "old") res$text == res$printed_old else NA
  res
}
res <- rbind(run_set("old"), run_set("new")); rownames(res) <- NULL
c_write(res, "c04_mortality_sensitivities.csv")
cat("\nMortality sensitivities at 11.4 % vs 0 % (PM + HKSJ unless stated):\n")
print(res[, c("roster_set", "scenario", "k", "PM_HR", "PM_HK_lo", "PM_HK_hi", "FE_HR", "FE_lo", "FE_hi", "I2", "match_printed_3dp")], digits = 5)
ctrl[[1]] <- c_control("c04 mortality scenarios", res[res$roster_set == "old", ], "b04_mortality_sensitivities.csv", "scenario",
                       c("k", "studies", "castle_b", "PM_HR", "PM_HK_lo", "PM_HK_hi", "PM_Wald_lo", "PM_Wald_hi", "FE_HR", "FE_lo", "FE_hi",
                         "tau2", "I2", "per10pp_HR", "per10pp_lo", "per10pp_hi"))

## ---- the mortality SENS rows -------------------------------------------------------------------------------------------------------------
## k = 2 rows of the SENS table: no pooled value (as c14); the scenarios S4/S5 keep their registered t(1) display above
cc_sens <- function(ss, anchor, label) {
  r <- c_cells(ss, anchor, label)
  r$cohort_HR_per10pp <- NA_character_
  if (nrow(ss) == 2L) {
    r$cohort_HR_per10pp <- paste(sprintf("%s %.3f (Wald %.3f-%.3f)", ss$study, exp(10 * ss$b), exp(10 * (ss$b - stats::qnorm(0.975) * ss$se)),
                                         exp(10 * (ss$b + stats::qnorm(0.975) * ss$se))), collapse = "; ")
    r[, c("PM_HR", "PM_HK_lo", "PM_HK_hi", "PM_Wald_lo", "PM_Wald_hi", "FE_HR", "FE_lo", "FE_hi", "tau2", "I2", "per10pp_HR", "per10pp_lo", "per10pp_hi")] <- NA_real_
    r$note <- "k = 2: NOT pooled; the cohorts' own slopes are in cohort_HR_per10pp"
  }
  r
}
sens_rows <- function(set) {
  p <- C_POOLS[[paste0("M_", set)]]; d0 <- c_read_pool(p); s1 <- c_s1(d0, "mort"); ids <- s1$study
  one <- function(s, f) f(d0[d0$study_id == s, ][1, ])
  yr   <- vapply(ids, one, numeric(1), f = function(r) as.numeric(r$publication_year))
  tier <- vapply(ids, one, numeric(1), f = function(r) as.numeric(r$monitoring_intensity_tier))
  rows <- list()
  for (s in ids) rows[[length(rows) + 1]] <- cc_sens(s1[s1$study != s, ], ANCHOR_MORT, sprintf("SENS-01/05 leave-one-out: omit %s", s))
  rows[[length(rows) + 1]] <- cc_sens(c_sub(s1, ids[QUIPS_OVERALL[ids] != "High"]), ANCHOR_MORT, "SENS-02/03 High-RoB excluded = Low-or-Moderate only (QUIPS, Supplementary Table S7)")
  rows[[length(rows) + 1]] <- cc_sens(c_sub(s1, ids[yr >= 2018]), ANCHOR_MORT, "SENS-07 published 2018 or later")
  rows[[length(rows) + 1]] <- cc_sens(c_sub(s1, ids[CONSTRUCT[ids] == "percent-of-time"]), ANCHOR_MORT,
                                      "SENS-09 = SENS-13 percent-of-time cohorts only (registered #9 and #13; CASTLE-AF direction assumed)")
  rows[[length(rows) + 1]] <- cc_sens(c_sub(s1, ids[tier == 1]), ANCHOR_MORT, "SENS-11 CIED/ICM only (monitoring Tier 1)")
  out <- cbind(roster_set = set, pool = p$pool, label_status = "POST HOC (none of these rows is registered; k = 2 rows not pooled; S4/S5 in the other table keep the registered t(1) display)", do.call(rbind, rows)); out$text <- c_fmt(out$PM_HR, out$PM_HK_lo, out$PM_HK_hi); out
}
sr <- rbind(sens_rows("old"), sens_rows("new")); rownames(sr) <- NULL
c_write(sr, "c04_mortality_sens_rows.csv")
cat("\nMortality SENS rows (old roster = the original cohorts; new roster = M+):\n")
print(sr[, c("roster_set", "scenario", "k", "studies", "PM_HR", "PM_HK_lo", "PM_HK_hi", "FE_HR", "I2")], digits = 5)

cat("\nFixed reading (CH-05 d, extended): with two to four cohorts, Chew and Peigh dominate every variant; these sensitivities cannot discriminate between codings and must not be summarised as 'robust'. The k = 2 fits are descriptive and the t(1) interval is reported as registered, not interpreted.\n")
c_control_write(ctrl, "c04")
c_end("c04")
