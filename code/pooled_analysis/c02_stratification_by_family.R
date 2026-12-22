## =============================================================================
## c02_stratification_by_family.R  --  pooled-analysis batch, step 2
##
##
## LABEL    POST HOC, requested at review; DESCRIPTIVE; NOT a test of construct modification;
##          no between-family test of any kind. Reported whatever it shows.
## SPECIFICATION  Per-study slopes per 10 pp (reported routes), grouped by exposure family;
##          pooled rows by PM tau2 (direct root), unmodified HKSJ on t(k-1), prediction interval on
##          t(k-2), REML (likelihood maximum) + HK comparator.
##          CHANGES FORCED BY THE NEW ROSTERS (declared before the run):
##          * the percent-of-time family now holds four stroke cohorts (Go-Kaiser, Rosman, Luo-2025,
##            Al-Gibbawi-2021; two of them single-contrast) and three mortality cohorts (Chew,
##            CASTLE-AF, Luo-2025). Under the rule used for the duration family (a family with
##            k >= 3 is pooled in ONE row; k <= 2 is never pooled, no t(1) interval), these families
##            now get one pooled row each, labelled "POST HOC extension of the family rule".
##          * the duration-converted family is unchanged (k = 4); its row is a control.
##          OLD rosters are re-run as controls against the outputs of an earlier run.
## OUTPUTS  out/c02_console.txt, c02_study_rows_stroke.csv, c02_pooled_rows_stroke.csv,
##          c02_study_rows_mortality.csv, c02_pooled_rows_mortality.csv, c02_controls.csv, c02_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c02", "c02_stratification_by_family.R")
ctrl <- list()

## labels of the AF measure of each cohort, as in the tables of the article; labels, not computed values
construct_is <- c("Go-Kaiser-2018" = "percent-of-time", "Rosman-2026" = "percent-of-time",
                  "Van-Gelder-2017" = "longest episode", "ARTESIA-2024" = "longest episode",
                  "Kaplan-2019" = "maximum daily duration", "Boriani-2014" = "maximum daily duration",
                  "Luo-2025" = "percent-of-time", "Al-Gibbawi-2021" = "percent-of-time")
measure_is <- c("Go-Kaiser-2018" = "adjusted HR", "Rosman-2026" = "standardized risk ratio",
                "Van-Gelder-2017" = "adjusted HR (landmark)", "ARTESIA-2024" = "adjusted HR",
                "Kaplan-2019" = "crude rate ratio", "Boriani-2014" = "crude incidence-rate ratio",
                "Luo-2025" = "adjusted HR (Table 2, fully adjusted model)",
                "Al-Gibbawi-2021" = "crude risk ratio (computed in R from DERIVED counts)")
tier_is <- c("Go-Kaiser-2018" = "Tier 2", "Rosman-2026" = "Tier 1", "Van-Gelder-2017" = "Tier 1",
             "ARTESIA-2024" = "Tier 1", "Kaplan-2019" = "Tier 1", "Boriani-2014" = "Tier 1",
             "Luo-2025" = "Tier 2", "Al-Gibbawi-2021" = "Tier 1")
coord_is <- c("Go-Kaiser-2018" = "measured (source medians)", "Rosman-2026" = "assigned (band midpoints 15/45/75/95; earlier stored 5/25/60/92)",
              "Van-Gelder-2017" = "assigned (0/0.5/25/90; no recorded rule; never perturbed)",
              "ARTESIA-2024" = "assigned (0.05/2/25; no recorded rule; never perturbed)",
              "Kaplan-2019" = "assigned (0/3/90; no recorded rule; never perturbed)",
              "Boriani-2014" = "assigned (fraction-of-day midpoints; top-stratum closure perturbed in 4c)",
              "Luo-2025" = "assigned (group medians, Table 1: 3.61 / 47.91; same convention as the Go-Kaiser source medians)",
              "Al-Gibbawi-2021" = "assigned (band midpoints 0.5/5.5/55; open top closed at 100%)")
DURATION <- c("Kaplan-2019", "Van-Gelder-2017", "Boriani-2014", "ARTESIA-2024")
PCT_IS   <- c("Go-Kaiser-2018", "Rosman-2026", "Luo-2025", "Al-Gibbawi-2021")
PCT_M    <- c("Chew-2022", "CASTLE-AF-2021", "Luo-2025")
z <- stats::qnorm(0.975)
study_rows <- function(s, construct, measure, tier, coord) {
  data.frame(study = s$study, construct = construct[s$study], effect_measure = measure[s$study],
             tier = tier[s$study], coordinates = coord[s$study], route = s$route,
             b_per_pp = s$b, se_per_pp = s$se,
             HR_per_10pp = exp(10 * s$b), lo_per_10pp = exp(10 * (s$b - z * s$se)), hi_per_10pp = exp(10 * (s$b + z * s$se)),
             row.names = NULL, stringsAsFactors = FALSE)
}
lv <- c("percent-of-time", "longest episode", "maximum daily duration")
pool10 <- function(s, label) {
  v <- s$se^2; k <- length(s$b)
  t2 <- k2_pm_tau2(s$b, v)
  pm <- k2_pool(s$b, s$se, "PM", "hksj", 10, t2 = t2)
  pw <- k2_pool(s$b, s$se, "PM", "wald", 10, t2 = t2)
  pi2 <- k2_pi(s$b, s$se, t2, 10, pw$se)                    # t on k - 2, Wald SE of the mean (Higgins 2009)
  t2r <- reml_tau2_max(s$b, v)
  rr <- k2_pool(s$b, s$se, "REML", "hksj", 10, t2 = t2r)
  data.frame(row = label, k = k, studies = paste(s$study, collapse = " + "),
             PM_HR_10pp = pm$HR, PM_HK_lo = pm$lo, PM_HK_hi = pm$hi, tau2 = t2, tau = sqrt(t2), Q = pm$Q, I2 = pm$I2,
             PI_t_km2_lo = pi2[["lo"]], PI_t_km2_hi = pi2[["hi"]],
             REML_HR_10pp = rr$HR, REML_HK_lo = rr$lo, REML_HK_hi = rr$hi, REML_tau2 = t2r, stringsAsFactors = FALSE)
}
not_pooled <- function(label, studies) data.frame(row = label, k = length(studies), studies = paste(studies, collapse = " + "),
  PM_HR_10pp = NA, PM_HK_lo = NA, PM_HK_hi = NA, tau2 = NA, tau = NA, Q = NA, I2 = NA, PI_t_km2_lo = NA, PI_t_km2_hi = NA,
  REML_HR_10pp = NA, REML_HK_lo = NA, REML_HK_hi = NA, REML_tau2 = NA, stringsAsFactors = FALSE)

## ---- stroke / thromboembolism ---------------------------------------------------------------------------------------
res <- list()
for (set in c("old", "new")) {
  pB <- C_POOLS[[paste0("B_", set)]]; pA <- C_POOLS[[paste0("A_", set)]]
  s1B <- c_pool_s1(pB); s1A <- c_sub(s1B, pA$roster)
  rows <- study_rows(s1B, construct_is, measure_is, tier_is, coord_is)
  rows <- rows[order(factor(rows$construct, levels = lv), rows$study), ]
  rows <- cbind(roster_set = set, rows)
  pooled <- rbind(
    pool10(c_sub(s1B, DURATION), "duration-converted family (longest episode + maximum daily duration), k = 4; coordinate-dependent; pools two constructs and two effect-measure types"),
    pool10(s1B, sprintf("reported Pool %s (all %d), per 10 pp - footnote reference only", pB$pool, nrow(s1B))),
    pool10(s1A, sprintf("reported Pool %s (%d), per 10 pp - footnote reference only", pA$pool, nrow(s1A))))
  if (set == "old") {
    pooled <- rbind(pooled, not_pooled("percent-of-time family (Go-Kaiser + Rosman): NOT POOLED (k = 2; one single-contrast cohort) - no value by specification",
                                       c("Go-Kaiser-2018", "Rosman-2026")))
  } else {
    pooled <- rbind(pooled, pool10(c_sub(s1B, PCT_IS),
      "percent-of-time family (Go-Kaiser, Rosman, Luo-2025, Al-Gibbawi-2021), k = 4; POST HOC extension of the family rule (k >= 3 is pooled); two single-contrast cohorts; pools adjusted and crude effect measures and two monitoring tiers"))
  }
  res[[set]] <- list(rows = rows, pooled = cbind(roster_set = set, pooled))
}
rows_is <- rbind(res$old$rows, res$new$rows); pooled_is <- rbind(res$old$pooled, res$new$pooled)
rownames(rows_is) <- NULL; rownames(pooled_is) <- NULL
c_write(rows_is, "c02_study_rows_stroke.csv"); c_write(pooled_is, "c02_pooled_rows_stroke.csv")
cat("Stroke/TE study slopes per 10 pp, grouped by exposure family (new roster B+):\n")
print(rows_is[rows_is$roster_set == "new", c("study", "construct", "tier", "HR_per_10pp", "lo_per_10pp", "hi_per_10pp")], digits = 5)
cat("\nPooled rows (per 10 pp):\n")
print(pooled_is[, c("roster_set", "k", "studies", "PM_HR_10pp", "PM_HK_lo", "PM_HK_hi", "I2", "PI_t_km2_lo", "PI_t_km2_hi")], digits = 5)
ctrl[[1]] <- c_control("c02 stroke study rows", rows_is[rows_is$roster_set == "old", ], "b02_study_rows_stroke.csv", "study",
                       c("construct", "effect_measure", "tier", "coordinates", "route", "b_per_pp", "se_per_pp", "HR_per_10pp", "lo_per_10pp", "hi_per_10pp"))
ctrl[[2]] <- c_control("c02 stroke pooled rows", pooled_is[pooled_is$roster_set == "old", ], "b02_pooled_rows_stroke.csv", "studies",
                       c("k", "PM_HR_10pp", "PM_HK_lo", "PM_HK_hi", "tau2", "tau", "Q", "I2", "PI_t_km2_lo", "PI_t_km2_hi", "REML_HR_10pp", "REML_HK_lo", "REML_HK_hi", "REML_tau2"))

## ---- mortality ----------------------------------------------------------------------------------------------------------
construct_m <- c("Chew-2022" = "percent-of-time", "CASTLE-AF-2021" = "percent-of-time (binary; direction assumed)",
                 "Peigh-Circ-2024" = "AF pattern (categories)", "Luo-2025" = "percent-of-time (binary: high vs low)")
measure_m <- c("Chew-2022" = "adjusted HR", "CASTLE-AF-2021" = "HR (direction not stated by the source)",
               "Peigh-Circ-2024" = "adjusted HR", "Luo-2025" = "adjusted HR (Table 2, fully adjusted model *)")
tier_m <- c("Chew-2022" = "Tier 1", "CASTLE-AF-2021" = "Tier 1", "Peigh-Circ-2024" = "Tier 1", "Luo-2025" = "Tier 2")
coord_m <- c("Chew-2022" = "assigned (see the Supplement)", "CASTLE-AF-2021" = "assigned (see the Supplement)",
             "Peigh-Circ-2024" = "assigned (see the Supplement)", "Luo-2025" = "assigned (group medians, Table 1: 3.61 / 47.91; same convention as the Go-Kaiser source medians)")
## The label vectors are transcriptions of the labels used in the tables of the article.
resm <- list()
for (set in c("old", "new")) {
  pM <- C_POOLS[[paste0("M_", set)]]; s1M <- c_pool_s1(pM)
  rows <- cbind(roster_set = set, study_rows(s1M, construct_m, measure_m, tier_m, coord_m))
  pooled <- if (set == "old") not_pooled("percent-of-time family (Chew + CASTLE-AF): NOT POOLED (k = 2) - no value by specification", c("Chew-2022", "CASTLE-AF-2021"))
            else pool10(c_sub(s1M, PCT_M), "percent-of-time family (Chew, CASTLE-AF, Luo-2025), k = 3; POST HOC extension of the family rule (k >= 3 is pooled); CASTLE-AF direction assumed; two single-contrast cohorts")
  resm[[set]] <- list(rows = rows, pooled = cbind(roster_set = set, pooled))
}
rows_m <- rbind(resm$old$rows, resm$new$rows); pooled_m <- rbind(resm$old$pooled, resm$new$pooled)
rownames(rows_m) <- NULL; rownames(pooled_m) <- NULL
c_write(rows_m, "c02_study_rows_mortality.csv"); c_write(pooled_m, "c02_pooled_rows_mortality.csv")
cat("\nMortality study slopes per 10 pp (new roster M+; the AF-pattern family is Peigh alone):\n")
print(rows_m[rows_m$roster_set == "new", c("study", "construct", "tier", "HR_per_10pp", "lo_per_10pp", "hi_per_10pp")], digits = 5)
cat("\nMortality pooled rows (per 10 pp):\n")
print(pooled_m[, c("roster_set", "k", "studies", "PM_HR_10pp", "PM_HK_lo", "PM_HK_hi", "I2", "PI_t_km2_lo", "PI_t_km2_hi")], digits = 5)
ctrl[[3]] <- c_control("c02 mortality study rows", rows_m[rows_m$roster_set == "old", ], "b02_study_rows_mortality.csv", "study",
                       c("construct", "effect_measure", "tier", "route", "b_per_pp", "se_per_pp", "HR_per_10pp", "lo_per_10pp", "hi_per_10pp"))   # the free-text "coordinates" label is not compared (ASCII in this batch)

cat("\nFixed reading: the stratification is descriptive; it is confounded with effect measure and monitoring tier, depends on assigned coordinates, and does not test whether the exposure construct modifies the association. The words 'robust', 'confirms' and 'consistent across constructs' are not available.\n")
c_control_write(ctrl, "c02")
c_end("c02")
