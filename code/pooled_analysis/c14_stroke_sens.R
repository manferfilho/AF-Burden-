## =============================================================================
## c14_stroke_sens.R  --  pooled-analysis batch, step 14  (stroke SENS rows on Pool B / B+)
##
##
## LABEL    ALL POST HOC (results known); reported whatever they show. SENS-02 is not estimable (no cohort is
##          Low risk of bias in Supplementary Table S7). A fit on k = 2 cohorts is NOT pooled (registered
##          rule: no t(1) value); its descriptive values are written to the CSV and flagged. The word
##          "robust" is not available to any of these results.
## SPECIFICATION  Stage 1 with the declared routes; Stage 2 = Paule-Mandel tau2 (direct root) + unmodified
##          Hartung-Knapp on t(k-1) at 6.6 % vs 0 % (anchor, as the reported pool). Pools: B (k = 6, old;
##          CONTROL by the printed values below, informational) and B+ (k = 8, new).
##   SENS-01  adjusted estimates only: adjustment_intensity > 0 (frame / CSV column; Kaplan and Boriani and,
##            new, Al-Gibbawi-2021 have 0)
##   SENS-02  QUIPS Low only (Supplementary Table S7): not estimable
##   SENS-03  cohorts with >= 500 participants (n_total; Al-Gibbawi-2021, n = 384, drops out)
##   SENS-05  leave-one-out
##   SENS-07  published 2018 or later
##   SENS-09  percent-of-time family only (declared construct table; old k = 2, new k = 4)
##   SENS-11  (= SENS-30) monitoring Tier 1 only (Go-Kaiser and, new, Luo-2025 are Tier 2)
##   SENS-13  stroke: omit Boriani
## PRINTED (old roster, informational match flags): SENS-01 1.091 (0.890-1.339); SENS-07 1.070 (0.874-1.309);
##          SENS-11 1.037 (0.984-1.094); SENS-13 omit Boriani 1.076 (0.944-1.227). A flag FALSE means that the
##          printed value refers to something other than this definition on Pool B; it is reported, not interpreted.
## OUTPUTS  out/c14_console.txt, c14_stroke_sens.csv, c14_controls.csv, c14_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c14", "c14_stroke_sens.R")
ctrl <- list()

printed <- c("SENS-01" = "1.091 (0.890-1.339)", "SENS-07" = "1.070 (0.874-1.309)",
             "SENS-11" = "1.037 (0.984-1.094)", "SENS-13" = "1.076 (0.944-1.227)")

sens_set <- function(set) {
  p <- C_POOLS[[paste0("B_", set)]]; d <- c_read_pool(p); s1 <- c_s1(d, "is"); ids <- s1$study
  one <- function(s, col) as.numeric(d[[col]][d$study_id == s][1])
  adj  <- vapply(ids, one, numeric(1), col = "adjustment_intensity")
  n    <- vapply(ids, one, numeric(1), col = "n_total")
  yr   <- vapply(ids, one, numeric(1), col = "publication_year")
  tier <- vapply(ids, one, numeric(1), col = "monitoring_intensity_tier")
  names(adj) <- names(n) <- names(yr) <- names(tier) <- ids
  stopifnot(all(is.finite(adj)), all(is.finite(n)), all(is.finite(yr)), all(is.finite(tier)),
            all(TIERV[ids] == tier), all(ids %in% names(QUIPS_OVERALL)), all(ids %in% names(CONSTRUCT)))
  mk <- function(sub, label, code) {
    ss <- c_sub(s1, sub); r <- c_cells(ss, ANCHOR_IS, label)
    r$cohort_HR_per10pp <- if (nrow(ss) == 2L) paste(sprintf("%s %.3f (Wald %.3f-%.3f)", ss$study, exp(10 * ss$b),
                              exp(10 * (ss$b - stats::qnorm(0.975) * ss$se)), exp(10 * (ss$b + stats::qnorm(0.975) * ss$se))), collapse = "; ") else NA_character_
    cbind(roster_set = set, pool = p$pool, sens = code, r)
  }
  rows <- list(
    mk(ids[adj > 0],                         "SENS-01 adjusted estimates only (adjustment_intensity > 0)", "SENS-01"),
    mk(ids[QUIPS_OVERALL[ids] == "Low"],          "SENS-02 QUIPS Low only (Supplementary Table S7)", "SENS-02"),
    mk(ids[n >= 500],                        "SENS-03 cohorts with >= 500 participants", "SENS-03"))
  for (s in ids) rows[[length(rows) + 1]] <- mk(setdiff(ids, s), sprintf("SENS-05 leave-one-out: omit %s", s), "SENS-05")
  rows <- c(rows, list(
    mk(ids[yr >= 2018],                      "SENS-07 published 2018 or later", "SENS-07"),
    mk(ids[CONSTRUCT[ids] == "percent-of-time"], "SENS-09 percent-of-time family only", "SENS-09"),
    mk(ids[tier == 1],                       "SENS-11 (= SENS-30) monitoring Tier 1 only", "SENS-11"),
    mk(setdiff(ids, "Boriani-2014"),         "SENS-13 stroke: omit Boriani", "SENS-13")))
  out <- do.call(rbind, rows)
  ## a fit on two cohorts is described, not pooled (registered rule)
  out$reported_as <- ifelse(out$k == 2L, "k = 2: NOT pooled (no t(1) value); the cohorts' own slopes are in cohort_HR_per10pp",
                     ifelse(out$k < 2L, "not estimable / single cohort", "pooled (PM + HKSJ)"))
  out$text <- ifelse(out$k == 2L, "k = 2: not pooled", c_fmt(out$PM_HR, out$PM_HK_lo, out$PM_HK_hi))
  out$printed_old <- if (set == "old") unname(printed[out$sens]) else NA_character_
  out$match_printed_3dp_informational <- if (set == "old")
    ifelse(is.na(out$printed_old), NA, c_fmt(out$PM_HR, out$PM_HK_lo, out$PM_HK_hi) == out$printed_old) else NA
  ## k <= 2: no pooled value is written (the k = 2 rule); the two cohorts' own slopes are in cohort_HR_per10pp
  pooled_cols <- c("PM_HR", "PM_HK_lo", "PM_HK_hi", "PM_Wald_lo", "PM_Wald_hi", "FE_HR", "FE_lo", "FE_hi", "tau2", "I2", "per10pp_HR", "per10pp_lo", "per10pp_hi")
  out[out$k <= 2L, pooled_cols] <- NA_real_
  out$note[out$k == 2L] <- "k = 2: NOT pooled; the cohorts' own slopes are in cohort_HR_per10pp"
  stopifnot(all(is.na(out$PM_HR[out$k <= 2L])))
  out
}
res <- rbind(sens_set("old"), sens_set("new")); rownames(res) <- NULL
c_write(res, "c14_stroke_sens.csv")
cat("Stroke SENS rows at 6.6 % vs 0 % (PM + unmodified HKSJ; Pool B old / B+ new):\n")
print(res[, c("roster_set", "sens", "scenario", "k", "studies", "PM_HR", "PM_HK_lo", "PM_HK_hi", "I2", "reported_as", "cohort_HR_per10pp", "match_printed_3dp_informational")], digits = 5)

## informational control of the old roster against the printed values (never stops the run)
chk <- res[res$roster_set == "old" & !is.na(res$printed_old), c("sens", "text", "printed_old", "match_printed_3dp_informational")]
cat("\nOld roster vs the values printed earlier (informational):\n"); print(chk)
## no control against an earlier run applies here
ctrl[[1]] <- data.frame(control = "c14 stroke SENS printed values (informational)", archive = "printed text",
                        status = if (nrow(chk) && all(chk$match_printed_3dp_informational)) "PASS" else "DIFF", n_cells = nrow(chk),
                        max_rel_diff = NA_real_, detail = paste(sprintf("%s=%s", chk$sens, ifelse(chk$match_printed_3dp_informational, "match", "no match")), collapse = "; "),
                        stringsAsFactors = FALSE)
cat(sprintf("[control] %s %s\n", ctrl[[1]]$control, ctrl[[1]]$status))

cat("\nFixed reading: SENS-02 is not estimable; fits on 2 to 5 cohorts describe how far one cohort moves the pool, they are not tests; Al-Gibbawi-2021 (High risk of bias, unadjusted crude ratios) drops out of SENS-01 and SENS-03 and stays in SENS-07, SENS-09 and SENS-11; the word robust is not available.\n")
c_control_write(ctrl, "c14")
c_end("c14")
