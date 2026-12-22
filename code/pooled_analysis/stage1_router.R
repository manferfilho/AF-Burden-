## =============================================================================
## stage1_router.R  --  Stage 1 of the pooled analysis: one log-linear slope per cohort
##
## The slope of each cohort (log relative effect per percentage point of time in AF) is estimated by the
## route DECLARED for that cohort:
##   0 = independence: closed-form weighted least squares through the cohort's own reference category
##   1 = dosresmeta(covariance = "gl")
##   2 = explicit Greenland-Longnecker covariance (Orsini 2006, section 2.4), written out
##   3 = vacuous: one non-reference contrast, where all of the above coincide
## The route is a declaration, not the outcome of whether a library call succeeds, so the estimator does
## not depend on the package version.
##
## No slope, standard error or pooled value is hard-coded in this file. stage1_router_gate() compares the
## slopes with those stored in a JSON file of an earlier run; that file is not distributed and the gate is
## not called by the pooled-analysis batch.
##
## Reads: nothing. Writes: nothing. Asserts only inside the gate.
## =============================================================================

## ---- the declaration -------------------------------------------------------
## Route 0 = independence (closed-form WLS through the per-study referent)
##      1 = dosresmeta(covariance = "gl")
##      2 = explicit Greenland-Longnecker (Orsini 2006 s2.4), written out
##      3 = vacuous: one non-referent contrast, where all of the above coincide
##
## Routes 0 and 3 follow from the data. Rosman and Kaplan are on independence
## because their printed counts are not usable for the contrast structure;
## Go-Kaiser has a single non-referent category, so a covariance between
## contrasts is undefined. Van Gelder, Boriani and ARTESiA carry usable counts
## and more than one contrast, and take the explicit GL construction.
STAGE1_ROUTE_IS_O2 <- c(
  "Kaplan-2019"     = 0L,   # counts not usable for the contrast structure
  "Rosman-2026"     = 0L,   # counts not usable for the contrast structure
  "Go-Kaiser-2018"  = 3L,   # one non-referent category; GL undefined
  "Van-Gelder-2017" = 2L,   # explicit Greenland-Longnecker
  "Boriani-2014"    = 2L,   # explicit Greenland-Longnecker (rate form)
  "ARTESIA-2024"    = 2L    # explicit Greenland-Longnecker
)

## ---- route 2's covariance, Orsini 2006 s2.4 --------------------------------
## For rate data (type "ir") the referent's person-time does not enter: the
## covariance between log-rate-ratio contrasts depends on event counts only.
.stage1_gl_sigma <- function(v, cases, n = NULL, A0, N0 = NULL, rate = FALSE) {
  v <- as.numeric(v); cases <- as.numeric(cases)
  if (rate) { s0 <- 1/A0;               s <- 1/cases + 1/A0 }
  else      { s0 <- 1/A0 + 1/(N0 - A0); s <- 1/cases + 1/(as.numeric(n) - cases) + s0 }
  S <- diag(v, nrow = length(v))
  for (i in seq_along(v)) for (j in seq_along(v))
    if (i != j) S[i, j] <- (s0 / sqrt(s[i] * s[j])) * sqrt(v[i] * v[j])
  S
}

## ---- one study, one route --------------------------------------------------
## `d` is the rows of one study after the caller's row filters. `dose_col` names the dose column.
stage1_slope <- function(d, route, dose_col = "burden_value",
                         type_col = "dosresmeta_type") {
  stopifnot(is.data.frame(d), length(route) == 1L, route %in% 0:3)
  is_ref <- d$dose_reference_indicator == 1
  if (sum(is_ref) < 1L) stop("no reference row for this study", call. = FALSE)
  ref <- d[is_ref, ][1, ]
  nz  <- d[!is_ref, ]
  if (!nrow(nz)) stop("no non-reference rows for this study", call. = FALSE)

  x <- nz[[dose_col]] - ref[[dose_col]]
  y <- nz$log_HR
  v <- nz$log_se^2

  ty <- if (type_col %in% names(d)) unique(stats::na.omit(d[[type_col]]))[1] else "ci"
  if (is.na(ty) || !nzchar(ty)) ty <- "ci"

  ## The vacuous case is declared, not detected, but it must still BE vacuous:
  ## with one contrast every construction reduces to the same scalar ratio.
  if (route == 3L && length(x) != 1L)
    stop("route 3 declared but this study has ", length(x),
         " non-referent contrasts; route 3 is only defined at one", call. = FALSE)
  if (route == 2L && length(x) < 2L)
    stop("route 2 declared but Greenland-Longnecker needs >= 2 contrasts", call. = FALSE)

  if (route == 1L)
    stop("route 1 (dosresmeta covariance='gl') is not exercised by the published\n",
         "  configuration and is deliberately not implemented here. If a future frame\n",
         "  needs it, add it as a declared route and re-run stage1_router_gate().",
         call. = FALSE)

  S <- if (route %in% c(0L, 3L)) {
    diag(v, nrow = length(v))
  } else if (ty == "ir") {
    .stage1_gl_sigma(v, nz$arm_n_events, A0 = ref$arm_n_events, rate = TRUE)
  } else {
    .stage1_gl_sigma(v, nz$arm_n_events, n = nz$arm_n_total,
                     A0 = ref$arm_n_events, N0 = ref$arm_n_total)
  }

  Si  <- solve(S)
  den <- as.numeric(t(x) %*% Si %*% x)
  b   <- as.numeric(t(x) %*% Si %*% y) / den
  se  <- sqrt(1 / den)

  ## the independence slope, always, so the two are never confusable again
  Sxx    <- sum(x^2 / v)
  b_ind  <- sum(x * y / v) / Sxx
  se_ind <- sqrt(1 / Sxx)

  c(b = b, se = se, route = as.numeric(route),
    b_indep = b_ind, se_indep = se_ind, gl_minus_indep = b - b_ind)
}

## ---- the whole roster ------------------------------------------------------
stage1_router <- function(data, routes = STAGE1_ROUTE_IS_O2,
                          dose_col = "burden_value", type_col = "dosresmeta_type",
                          verbose = TRUE) {
  sids <- unique(data$study_id)
  miss <- setdiff(sids, names(routes))
  if (length(miss))
    stop("no route declared for: ", paste(miss, collapse = ", "),
         "\n  A study with no declared route cannot be given one silently.", call. = FALSE)
  out <- do.call(rbind, lapply(sids, function(s)
    stage1_slope(data[data$study_id == s, ], routes[[s]], dose_col, type_col)))
  rownames(out) <- sids
  if (verbose) {
    cat("\n=== Stage-1 per-study slopes (declared-route router, stage1_router_v1_0.R) ===\n")
    print(round(out[, c("b", "se", "route", "b_indep", "gl_minus_indep")], 9))
    cat("  route: 0 independence | 2 explicit Greenland-Longnecker | 3 vacuous (one contrast)\n")
    nz <- rownames(out)[abs(out[, "gl_minus_indep"]) > 1e-12]
    if (length(nz))
      cat("  routes departing from independence: ", paste(nz, collapse = ", "), "\n", sep = "")
  }
  out
}

## ---- THE GATE --------------------------------------------------------------
## Compares the slopes, per study, with those stored in a JSON file of an earlier run (not distributed).
## The JSON is read only to be compared against; nothing downstream consumes its values.
## Not called by the pooled-analysis batch.
stage1_router_gate <- function(data, json_path, pool = c("primary_B", "primary_A"),
                               routes = STAGE1_ROUTE_IS_O2,
                               dose_col = "burden_value", tol = 5e-10) {
  pool <- match.arg(pool)
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("jsonlite is needed for the Stage-1 router gate", call. = FALSE)
  if (!file.exists(json_path))
    stop("DP04 artefact not found: ", json_path, call. = FALSE)
  j <- jsonlite::fromJSON(json_path)$stage1_o2[[pool]]
  ## Study labels. jsonlite writes a data frame's rownames out as a "_row"
  ## column; whether "_row", "X_row" or the frame's own rownames survives the
  ## round trip depends on the reader's check.names behaviour, which is not
  ## something to assume. Take whichever is present, and refuse if none is:
  ## an unlabelled artefact must never be matched to studies by position.
  lab <- if ("_row"  %in% names(j)) as.character(j[["_row"]])
    else if ("X_row" %in% names(j)) as.character(j[["X_row"]])
    else if (!identical(rownames(j), as.character(seq_len(nrow(j))))) rownames(j)
    else stop("the DP04 artefact carries no study labels; refusing to match by position",
              call. = FALSE)
  pub <- setNames(as.numeric(j$b),  lab)
  pse <- setNames(as.numeric(j$se), lab)
  got <- stage1_router(data, routes, dose_col = dose_col, verbose = FALSE)

  sids <- rownames(got)
  miss <- setdiff(sids, names(pub))
  if (length(miss))
    stop("not in the published artefact: ", paste(miss, collapse = ", "), call. = FALSE)

  db <- abs(got[sids, "b"]  - pub[sids])
  ds <- abs(got[sids, "se"] - pse[sids])
  cat("\n", strrep("-", 78), "\n", sep = "")
  cat("STAGE-1 ROUTER GATE - reproduce the published per-study slopes (", pool, ")\n", sep = "")
  cat(strrep("-", 78), "\n", sep = "")
  for (s in sids)
    cat(sprintf("  %-16s route %d  b %+.10f  published %+.10f  |d| %.2e  se |d| %.2e  %s\n",
                s, as.integer(got[s, "route"]), got[s, "b"], pub[[s]],
                db[[s]], ds[[s]], if (db[[s]] <= tol && ds[[s]] <= tol) "PASS" else "FAIL"))
  bad <- sids[db > tol | ds > tol]
  if (length(bad)) {
    cat("\n  GATE FAILED for: ", paste(bad, collapse = ", "), "\n", sep = "")
    cat("  The router does not reproduce the published Stage 1. Report nothing from this run.\n")
    stop("STAGE-1 ROUTER GATE FAILED", call. = FALSE)
  }
  cat(sprintf("\n  GATE: %d/%d studies reproduce to <= %.0e on both b and se.\n",
              length(sids), length(sids), tol))
  cat("  NOTE: this gates REPRODUCTION of the published construction, not its correctness.\n")
  invisible(got)
}
