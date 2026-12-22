## =============================================================================
## c11_goodness_of_fit.R  --  pooled-analysis batch, step 11
##
##
## LABEL    POST HOC diagnostic (related to the registered H1/H2 linearity question). Reported whatever it shows;
##          the table is printed only if complete (all contributors, untestable rows shown, both covariance
##          routes, Peigh with and without the SE floor, a measured/assigned-x column); the Results sentence names
##          adequate and poor fits alike.
## SPECIFICATION  (Orsini, Bellocco & Greenland 2006, eq. 8: chi2 = (y - X b)' S^-1 (y - X b) with b the
##          study's Stage-1 GLS slope under the same S; df = m - 1; m = 1 is untestable), on the OLD rosters
##          (9 contributors, 20 rows: controls) and the NEW rosters (12 contributors: + Luo-2025 in both
##          endpoints [single contrast, untestable] and Al-Gibbawi-2021 [m = 2, testable], 26 rows).
##   routes   (1) the reported route (declared routes, router); (2) all-independence (diag S)
##   Peigh    both as reported and with SEs floored at sqrt(1/deaths) (rule of scenario S3 in c04; frame counts)
##   x column "assigned" for every cohort except Go-Kaiser ("measured, source medians"); Luo-2025's coordinates are
##          group medians (assigned, same convention as Go-Kaiser), Al-Gibbawi's are band midpoints (assigned)
## OUTPUTS  out/c11_console.txt, c11_goodness_of_fit.csv, c11_controls.csv, c11_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c11", "c11_goodness_of_fit.R")
ctrl <- list()

xflag <- c("Go-Kaiser-2018" = "measured (source medians)", "Kaplan-2019" = "assigned", "Van-Gelder-2017" = "assigned",
           "Rosman-2026" = "assigned", "Boriani-2014" = "assigned", "ARTESIA-2024" = "assigned",
           "Chew-2022" = "assigned", "Peigh-Circ-2024" = "assigned", "CASTLE-AF-2021" = "assigned",
           "Luo-2025" = "assigned (group medians)", "Al-Gibbawi-2021" = "assigned (band midpoints)")
reported_S <- function(g, route) {
  ref <- g[as.numeric(g$dose_reference_indicator) == 1, ][1, ]; nz <- g[as.numeric(g$dose_reference_indicator) != 1, ]
  v <- nz$log_se^2
  if (length(v) == 1L) return(matrix(v, 1, 1))
  if (route != 2L) return(diag(v, nrow = length(v)))
  ty <- if ("dosresmeta_type" %in% names(g)) unique(stats::na.omit(g$dosresmeta_type))[1] else NA
  if (identical(ty, "ir")) return(.stage1_gl_sigma(v, as.numeric(nz$arm_n_events), A0 = as.numeric(ref$arm_n_events), rate = TRUE))
  .stage1_gl_sigma(v, as.numeric(nz$arm_n_events), n = as.numeric(nz$arm_n_total), A0 = as.numeric(ref$arm_n_events), N0 = as.numeric(ref$arm_n_total))
}
gof_one <- function(g, route, route_label, peigh_floor = FALSE) {
  s <- g$study_id[1]
  ref <- g[as.numeric(g$dose_reference_indicator) == 1, ][1, ]; nz <- g[as.numeric(g$dose_reference_indicator) != 1, ]
  if (peigh_floor) {
    deaths <- suppressWarnings(as.numeric(nz$arm_n_events))
    if (any(!is.finite(deaths)) || any(deaths <= 0)) return(NULL)
    nz$log_se <- pmax(nz$log_se, sqrt(1 / deaths)); g <- rbind(ref, nz)
  }
  x <- nz$burden_value - ref$burden_value; y <- nz$log_HR; m <- length(y)
  S <- if (route_label == "all-independence") diag(nz$log_se^2, nrow = m) else reported_S(g, route)
  sl <- k2_gls_slope(x, y, S)
  r <- y - x * sl[["b"]]
  chi2 <- if (m > 1) as.numeric(t(r) %*% solve(S) %*% r) else NA_real_
  data.frame(study = s, x_coordinates = xflag[[s]], route = route_label,
             peigh_variant = if (s == "Peigh-Circ-2024") (if (peigh_floor) "SE floored at sqrt(1/deaths)" else "as reported") else "",
             m_nonref = m, slope = sl[["b"]], se = sl[["se"]],
             chi2 = chi2, df = if (m > 1) m - 1 else NA_integer_,
             p = if (m > 1) stats::pchisq(chi2, m - 1, lower.tail = FALSE) else NA_real_,
             status = if (m > 1) "testable" else "untestable (single contrast)", stringsAsFactors = FALSE)
}
all_g <- list()
for (set in c("old", "new")) {
  pB <- C_POOLS[[paste0("B_", set)]]; pM <- C_POOLS[[paste0("M_", set)]]
  is_B <- c_read_pool(pB); mort <- c_read_pool(pM)
  isr <- unique(is_B$study_id); mr <- unique(mort$study_id)
  rows <- list()
  for (s in isr) for (rl in c("reported route", "all-independence"))
    rows[[length(rows) + 1]] <- gof_one(is_B[is_B$study_id == s, ], ROUTES_IS_C[[s]], rl)
  for (s in mr) for (rl in c("reported route", "all-independence")) {
    rows[[length(rows) + 1]] <- gof_one(mort[mort$study_id == s, ], ROUTES_MORT_C[[s]], rl)
    if (s == "Peigh-Circ-2024") rows[[length(rows) + 1]] <- gof_one(mort[mort$study_id == s, ], ROUTES_MORT_C[[s]], rl, peigh_floor = TRUE)
  }
  rows <- rows[!vapply(rows, is.null, logical(1))]
  g <- do.call(rbind, rows)
  n_expected <- 2 * (length(isr) + length(mr)) + 2
  cat(sprintf("[%s roster] rows %d of %d expected (%d contributors x 2 routes + Peigh floor x 2); COMPLETE = %s\n", set, nrow(g), n_expected,
              length(isr) + length(mr), nrow(g) == n_expected))
  all_g[[set]] <- cbind(roster_set = set, g)
}
gof <- do.call(rbind, all_g); rownames(gof) <- NULL
c_write(gof, "c11_goodness_of_fit.csv")
cat("Within-study goodness of fit of the linear model (Orsini 2006 eq. 8); complete table or nothing (CH-16):\n"); print(gof, digits = 4)
ctrl[[1]] <- c_control("c11 goodness of fit", gof[gof$roster_set == "old", ], "b11_goodness_of_fit.csv", c("study", "route", "peigh_variant"),
                       c("x_coordinates", "m_nonref", "slope", "se", "chi2", "df", "p", "status"))
cat("\nFixed reading: the Results sentence must name adequate and poor fits alike; the Peigh value is approximate because the printed standard errors are narrower than the death counts allow. Al-Gibbawi's covariance rests on derived counts.\n")
c_control_write(ctrl, "c11")
c_end("c11")
