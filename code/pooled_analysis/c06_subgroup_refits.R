## =============================================================================
## c06_subgroup_refits.R  --  pooled-analysis batch, step 6  (Pool A / A+)
##
##
## LABEL    Re-reporting of registered cells (AF type, section 3.9 b; CHA2DS2-VASc; tier interaction, 3.9 h)
##          on the new roster; the 1-df AF-type trend is a POST HOC record. Author-initiated. Reported
##          whatever it shows.
## SPECIFICATION  On Pool A (k = 5, old: controls) and Pool A+ (k = 7, new); Stage 1 twice:
##          independence through each study's own referent (b_indep) and the declared routes.
##   AF type  registered rule: a stratum with k >= 3 is pooled (PM + unmodified HKSJ); a stratum with
##          fewer cohorts is DESCRIBED, each cohort with its own slope (Wald), not pooled (for k = 2 this
##          extends the family rule "no t(1) value for a two-study family"). Strata:
##          Mixed = Boriani, Kaplan, Rosman + Al-Gibbawi-2021 (device-detected, non-permanent AF,
##          about 45 % with a clinical diagnosis); Clinical-AF = Go-Kaiser + Luo-2025 (new-onset clinical AF
##          after myocardial infarction); SCAF = Van Gelder. Interaction: not estimable under the registered
##          rule. For the record only (POST HOC): the 1-df numeric trend (SCAF 0 / Mixed 0.5 / Clinical 1),
##          PM + Knapp-Hartung, with metafor's default PM stop AND with control = list(tol = 1e-14) (see c13).
##   CHA2DS2-VASc  cohort means: Go-Kaiser 2.6, Kaplan 3.0, Rosman 4.0, Van Gelder 4.0 (old, k = 4; Boriani
##          excluded: CHADS2) and, new, + Al-Gibbawi-2021 4.1 (mean 4.1 +- 2.1, p.339),
##          k = 5. Luo-2025 EXCLUDED (reports only a median, 3 [2-4]; the precedent is
##          Boriani). Cohort-mean moderator: aggregation bias; k = 5, 3 residual df. PM + Knapp-Hartung
##          (independence; declared routes) and REML + z.
##   tier     moderator Tier 1 = 1, Tier 2 = 2 (Go-Kaiser, and now Luo-2025) on the independence construction:
##          REML + z, REML + HK, PM + z, PM + HK (metafor default PM stop), tau2 = 0 rows; PM with
##          tol = 1e-14 added. With two Tier-2 cohorts the tier coefficient is no longer "Go-Kaiser's
##          slope minus the Tier-1 pooled slope"; it contrasts the Tier-2 and Tier-1 groups under a common tau2.
## OUTPUTS  out/c06_console.txt, c06_aftype_strata.csv, c06_aftype_record.txt, c06_chads.csv, c06_chads.txt,
##          c06_tier_cells.csv, c06_controls.csv, c06_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c06", "c06_subgroup_refits.R", keys = c("is_v4", "router", "reml"))
if (!requireNamespace("metafor", quietly = TRUE)) stop("needs metafor", call. = FALSE)
ctrl <- list()

AFTYPE <- c("Boriani-2014" = "Mixed", "Kaplan-2019" = "Mixed", "Rosman-2026" = "Mixed", "Al-Gibbawi-2021" = "Mixed",
            "Go-Kaiser-2018" = "Clinical-AF", "Luo-2025" = "Clinical-AF", "Van-Gelder-2017" = "SCAF")
CHADS_OLD <- c("Go-Kaiser-2018" = 2.6, "Kaplan-2019" = 3.0, "Rosman-2026" = 4.0, "Van-Gelder-2017" = 4.0)
CHADS_NEW <- c(CHADS_OLD, "Al-Gibbawi-2021" = 4.1)
PM_TIGHT  <- list(tol = 1e-14, maxiter = 1e5)

strata_all <- list(); txt_all <- list(); chads_rows <- list(); chads_txt <- list(); tier_all <- list()
for (set in c("old", "new")) {
  p <- C_POOLS[[paste0("A_", set)]]; dA <- c_read_pool(p); s1 <- c_s1(dA, "is")
  ## the declared tier vector must agree with the frame/CSV column
  frame_tier <- vapply(s1$study, function(s) as.numeric(dA$monitoring_intensity_tier[dA$study_id == s][1]), numeric(1))
  stopifnot(all(TIERV[s1$study] == frame_tier), all(!is.na(AFTYPE[s1$study])))

  ## ---- AF type -----------------------------------------------------------------------------------------------
  af_runs <- function(b, se, label) {
    aft <- factor(AFTYPE[s1$study], levels = c("Mixed", "Clinical-AF", "SCAF"))
    num <- unname(c(SCAF = 0, Mixed = 0.5, `Clinical-AF` = 1)[as.character(aft)])
    strata <- do.call(rbind, lapply(levels(aft), function(l) {
      i <- which(aft == l)
      if (!length(i)) return(NULL)
      if (length(i) >= 3L) {
        cbind(construction = label, stratum = l, studies = paste(s1$study[i], collapse = " + "),
              k2_pool(b[i], se[i], "PM", "hksj", ANCHOR_IS), rule = "pooled (k >= 3): registered rule")
      } else {
        do.call(rbind, lapply(i, function(j) cbind(construction = label, stratum = l, studies = s1$study[j],
              k2_pool(b[j], se[j], "FE", "wald", ANCHOR_IS),
              rule = if (length(i) == 1L) "single study: described, not pooled (registered rule)" else "stratum of 2: each cohort described, not pooled (no t(1) value)")))
      }
    }))
    sizes <- paste(sprintf("%s k = %d", levels(aft), as.integer(table(aft))), collapse = "; ")
    m_def   <- metafor::rma(yi = b, sei = se, mods = ~ num, method = "PM", test = "knha")
    m_tight <- metafor::rma(yi = b, sei = se, mods = ~ num, method = "PM", test = "knha", control = PM_TIGHT)
    list(strata = strata,
         txt = c(paste("====", label, "(", set, "roster ) ===="),
                 sprintf("Interaction under the registered rule: NOT ESTIMABLE (strata with fewer than three cohorts: %s).", sizes),
                 "For the record only (POST HOC): numeric 0/0.5/1 trend, PM + Knapp-Hartung, metafor default PM stop:",
                 utils::capture.output(print(m_def)),
                 "Same, control = list(tol = 1e-14):",
                 utils::capture.output(print(m_tight)),
                 "Interval method: metafor test = 'knha' = unmodified Hartung-Knapp (no truncation of q at 1)."))
  }
  r_ind <- af_runs(s1$b_indep, s1$se_indep, "independence (earlier subgroup construction)")
  r_rte <- af_runs(s1$b, s1$se, "declared routes (primary construction)")
  st <- rbind(r_ind$strata, r_rte$strata); rownames(st) <- NULL
  strata_all[[set]] <- cbind(roster_set = set, st)
  txt_all[[set]] <- c(r_ind$txt, "", r_rte$txt, "")

  ## ---- CHA2DS2-VASc ------------------------------------------------------------------------------------------------
  chads <- if (set == "old") CHADS_OLD else CHADS_NEW
  if (set == "old") stopifnot(isTRUE(all.equal(diff(range(chads)), 1.4)), isTRUE(all.equal(stats::median(chads), 3.5)))
  else              stopifnot(isTRUE(all.equal(diff(range(chads)), 1.5)), isTRUE(all.equal(stats::median(chads), 4.0)))   # new k = 5: 2.6-4.1, median 4.0
  s4 <- s1[s1$study %in% names(chads), ]; s4$chads <- chads[s4$study]
  fits <- list(
    "independence, PM + Knapp-Hartung, metafor default PM stop (registered estimator; re-reporting)" = metafor::rma(yi = b_indep, sei = se_indep, mods = ~ chads, method = "PM", test = "knha", data = s4),
    "independence, PM + Knapp-Hartung, control = list(tol = 1e-14)" = metafor::rma(yi = b_indep, sei = se_indep, mods = ~ chads, method = "PM", test = "knha", control = PM_TIGHT, data = s4),
    "independence, REML + z (the submitted specification)" = metafor::rma(yi = b_indep, sei = se_indep, mods = ~ chads, method = "REML", test = "z", data = s4),
    "declared routes, PM + Knapp-Hartung, metafor default PM stop" = metafor::rma(yi = b, sei = se, mods = ~ chads, method = "PM", test = "knha", data = s4),
    "declared routes, PM + Knapp-Hartung, control = list(tol = 1e-14)" = metafor::rma(yi = b, sei = se, mods = ~ chads, method = "PM", test = "knha", control = PM_TIGHT, data = s4))
  chads_rows[[set]] <- do.call(rbind, lapply(names(fits), function(nm) { f <- fits[[nm]]
    data.frame(roster_set = set, specification = nm, k = f$k, studies = paste(s4$study, collapse = " + "),
               beta_per_point = as.numeric(stats::coef(f))[2], se = f$se[2], p = f$pval[2], tau2 = f$tau2, QE = f$QE, stringsAsFactors = FALSE) }))
  chads_txt[[set]] <- c(sprintf("==== CHA2DS2-VASc x burden (%s roster; k = %d: %s) ====", set, nrow(s4), paste(sprintf("%s %.1f", s4$study, s4$chads), collapse = ", ")),
                        unlist(lapply(names(fits), function(nm) c(paste0(nm, ":"), utils::capture.output(print(fits[[nm]])), ""))),
                        "Caveat fixed in advance: aggregation bias (cohort-mean moderator); few cohorts, few residual df.", "")

  ## ---- tier interaction cells (independence construction, own reference) ----------------------------------------------------
  sA <- s1; sA$tier <- TIERV[sA$study]
  specs <- list(c("REML", "z"), c("REML", "knha"), c("PM", "z"), c("PM", "knha"), c("tau2=0", "z"), c("tau2=0", "knha"), c("PM tol=1e-14", "z"), c("PM tol=1e-14", "knha"))
  cells <- do.call(rbind, lapply(specs, function(cc) {
    f <- if (cc[1] == "tau2=0") {
      metafor::rma(yi = b_indep, vi = se_indep^2, mods = ~ tier, tau2 = 0, test = cc[2], data = sA)
    } else if (cc[1] == "PM tol=1e-14") {
      metafor::rma(yi = b_indep, vi = se_indep^2, mods = ~ tier, method = "PM", test = cc[2], control = PM_TIGHT, data = sA)
    } else {
      metafor::rma(yi = b_indep, vi = se_indep^2, mods = ~ tier, method = cc[1], test = cc[2], control = list(threshold = 1e-14, maxiter = 10000), data = sA)
    }
    data.frame(method = cc[1], test = cc[2], tau2 = f$tau2, beta_tier = as.numeric(stats::coef(f))[2], se = f$se[2], p = f$pval[2], stringsAsFactors = FALSE)
  }))
  cells$printed <- if (set == "old") c("0.0145", "0.131", "0.0201",
                                       "0.1027", "0.0080", "0.0769", "", "") else ""
  tier_all[[set]] <- cbind(roster_set = set, k = nrow(sA), n_tier2 = sum(sA$tier == 2), cells)
}
strata <- do.call(rbind, strata_all); rownames(strata) <- NULL
chads_df <- do.call(rbind, chads_rows); rownames(chads_df) <- NULL
tier_df <- do.call(rbind, tier_all); rownames(tier_df) <- NULL
c_write(strata, "c06_aftype_strata.csv"); c_write(unlist(txt_all), "c06_aftype_record.txt")
c_write(chads_df, "c06_chads.csv"); c_write(unlist(chads_txt), "c06_chads.txt")
c_write(tier_df, "c06_tier_cells.csv")
cat("AF-type strata (registered rule):\n"); print(strata[, c("roster_set", "construction", "stratum", "studies", "k", "HR", "lo", "hi", "rule")], digits = 5)
cat("\n", paste(unlist(txt_all), collapse = "\n"), "\n")
cat("\nCHA2DS2-VASc meta-regression:\n"); print(chads_df[, c("roster_set", "specification", "k", "beta_per_point", "se", "p", "tau2")], digits = 5)
cat("\n", paste(unlist(chads_txt), collapse = "\n"), "\n")
cat("\nTier interaction cells:\n"); print(tier_df, digits = 5)

so <- strata[strata$roster_set == "old", ]
ctrl[[1]] <- c_control("c06 AF-type strata", so, "b06_aftype_strata.csv", c("construction", "stratum", "studies"),
                       c("method", "ci", "k", "beta", "se", "tau2", "Q", "I2", "contrast", "HR", "lo", "hi", "rule"))
ctrl[[2]] <- c_control("c06 tier cells", tier_df[tier_df$roster_set == "old", ], "b06_tier_cells.csv", c("method", "test"),
                       c("tau2", "beta_tier", "se", "p"))
cat("\nFixed reading: the AF-type interaction is not estimable under the registered rule; the 1-df trend is a post hoc record. The CHA2DS2-VASc regression uses aggregated cohort means and cannot separate patient-level from cohort-level differences. The tier coefficient contrasts the Tier-2 and Tier-1 groups; it rests on two Tier-2 cohorts that also differ in setting (patch/ambulatory vs in-hospital ECG).\n")
c_control_write(ctrl, "c06")
c_end("c06")
