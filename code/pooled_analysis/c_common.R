## =============================================================================
## c_common.R  --  shared helpers of the pooled-analysis batch (scripts c01-c15)
##
## The R code is ASCII only, on purpose (no encoding surprises on Windows); the input CSV is UTF-8 and is
## read with encoding = "UTF-8".
##
## WHAT THIS FILE DOES
##   1. Sources b_common.R (md5-gated). That file supplies the readers, the Stage-1 router calls, the
##      Paule-Mandel / REML / DL estimators, the unmodified Hartung-Knapp interval, the Q-profile and the
##      prediction interval.
##   2. Points every output to output/pooled_analysis/ and refuses to write anywhere else (c_write() stops
##      if the output folder is not that folder). The data files are never written.
##   3. Defines the rosters. OLD = the original cohorts (A, k = 5; B = A + ARTESIA, k = 6; M, mortality,
##      k = 3). NEW = with the cohorts added in October 2026 (A+ = A + Luo-2025 + Al-Gibbawi-2021, k = 7;
##      B+ = B + both, k = 8; M+ = M + Luo-2025, k = 4). The readers c_read_is() / c_read_mort() take the
##      data files of the original cohorts as they are (via k2_read_is / k2_read_mort) and append the rows
##      of data/added_cohorts.csv (md5-gated).
##   4. Derives log HR and log SE for the added rows IN R (convention of the data files:
##      log HR = ln(HR_reported); log SE = (ln hi - ln lo)/3.92). For Al-Gibbawi-2021, whose paper reports
##      no category-vs-reference estimate, the crude risk ratios and their Katz standard errors are
##      computed here from the counts derived from its Figure 4A.
##   5. c_gate_primary(): with the OLD rosters, Paule-Mandel + unmodified Hartung-Knapp must reproduce
##      1.076 (0.954-1.213), 1.060 (0.960-1.170) and 1.055 (0.969-1.148) at 3 dp. Every script runs this
##      gate first (inside c_begin) and STOPS if it fails.
##   6. c_control(): compares a freshly computed OLD-roster table with the output of an earlier run. Those
##      earlier outputs are not distributed, so every such control reports SKIPPED; controls never stop a run.
##
## DECLARED ROUTES OF THE ADDED STUDIES (Stage-1 router, stage1_router.R)
##   Luo-2025         3  one non-reference contrast (high vs low); vacuous
##   Al-Gibbawi-2021  2  explicit Greenland-Longnecker, type "ci", from the derived arm counts
##   Luo-J-2021       2  explicit Greenland-Longnecker, type "ci" (replacement analyses only)
##
## Usage (from the repository root):
##   source("code/pooled_analysis/c00_run_all.R")
## Packages: readxl, metafor; dosresmeta optional (c08).
## =============================================================================

## ---- 0. locate the project root and this folder -------------------------------------------
.c_root0 <- Sys.getenv("AFB_ROOT", unset = "")
if (!nzchar(.c_root0)) .c_root0 <- getwd()
C_DIR <- normalizePath(file.path(.c_root0, "code", "pooled_analysis"), winslash = "/", mustWork = TRUE)
source(file.path(C_DIR, "c_pins.R"))

## ---- 1. b_common.R, md5-gated ---------------------------------------------------------------
.bcommon <- file.path(C_DIR, "b_common.R")
if (!file.exists(.bcommon)) stop("missing helper: ", .bcommon, call. = FALSE)
.got <- unname(tolower(tools::md5sum(.bcommon)))
if (!identical(.got, C_PINS[["b_common"]]))
  stop(sprintf("md5 mismatch for b_common.R: %s (expected %s). The helper file differs from the distributed file; review before running.", .got, C_PINS[["b_common"]]), call. = FALSE)
source(.bcommon)                                   # defines K2_ROOT, B_DIR, K2_OUT, k2_*, b_*, rosters, anchors
B_OLD_OUT <- file.path(.c_root0, "output", "earlier_run_not_distributed")   # outputs of an earlier run (controls); not distributed
C_OUT <- file.path(.c_root0, "output", "pooled_analysis")
dir.create(C_OUT, recursive = TRUE, showWarnings = FALSE)
B_DIR  <- C_DIR                                    # (b_common's globals are looked up at call time)
K2_OUT <- C_OUT
if (identical(normalizePath(C_OUT, winslash = "/", mustWork = FALSE), normalizePath(B_OLD_OUT, winslash = "/", mustWork = FALSE)))
  stop("the output folder must differ from the folder of the earlier run used for controls", call. = FALSE)

c_assert_out <- function() {
  a <- normalizePath(K2_OUT, winslash = "/", mustWork = FALSE); b <- normalizePath(C_OUT, winslash = "/", mustWork = FALSE)
  o <- normalizePath(B_OLD_OUT, winslash = "/", mustWork = FALSE)
  if (!identical(a, b) || identical(a, o))
    stop("output folder guard: K2_OUT is not output/pooled_analysis/ ; refusing to write.", call. = FALSE)
  invisible(TRUE)
}
c_write <- function(x, name) { c_assert_out(); k2_write(x, name) }

## ---- 2. rosters, routes, declared tables -------------------------------------------------------
C_NEW_IS   <- c("Luo-2025", "Al-Gibbawi-2021")
C_NEW_M    <- c("Luo-2025")
ROSTER_AP  <- c(ROSTER_A, C_NEW_IS)                # A+ (k = 7)
ROSTER_BP  <- c(ROSTER_B, C_NEW_IS)                # B+ (k = 8)
ROSTER_MP  <- c(ROSTER_M, C_NEW_M)                 # M+ (k = 4)
ROUTES_IS_C   <- c(STAGE1_ROUTE_IS_O2, "Luo-2025" = 3L, "Al-Gibbawi-2021" = 2L, "Luo-J-2021" = 2L)
ROUTES_MORT_C <- c(ROUTES_MORT, "Luo-2025" = 3L, "Luo-J-2021" = 2L)

## Overall QUIPS rating of each estimate, as in Supplementary Table S7. Declared here, not read from the data files.
QUIPS_OVERALL <- c("Kaplan-2019" = "High", "Boriani-2014" = "High", "Van-Gelder-2017" = "Moderate",
              "ARTESIA-2024" = "Moderate", "Go-Kaiser-2018" = "Moderate", "Rosman-2026" = "Moderate",
              "Chew-2022" = "Moderate", "Peigh-Circ-2024" = "High", "CASTLE-AF-2021" = "High",
              "Luo-2025" = "Moderate", "Al-Gibbawi-2021" = "High", "Luo-J-2021" = "Moderate")
## Exposure family (main-text Table 1 construct); new studies measure percent of time in AF.
CONSTRUCT <- c("Go-Kaiser-2018" = "percent-of-time", "Rosman-2026" = "percent-of-time",
               "Van-Gelder-2017" = "longest episode", "ARTESIA-2024" = "longest episode",
               "Kaplan-2019" = "maximum daily duration", "Boriani-2014" = "maximum daily duration",
               "Luo-2025" = "percent-of-time", "Al-Gibbawi-2021" = "percent-of-time", "Luo-J-2021" = "percent-of-time",
               "Chew-2022" = "percent-of-time", "CASTLE-AF-2021" = "percent-of-time", "Peigh-Circ-2024" = "AF pattern")

## Monitoring-intensity tier (1 = CIED/ICM continuous; 2 = other; Luo-2025 Tier 2, Al-Gibbawi-2021 Tier 1).
## Declared here; c06/c13/c14 check it against the frame/CSV column.
TIERV <- c("Boriani-2014" = 1, "Kaplan-2019" = 1, "Rosman-2026" = 1, "Van-Gelder-2017" = 1, "ARTESIA-2024" = 1, "Go-Kaiser-2018" = 2,
           "Luo-2025" = 2, "Al-Gibbawi-2021" = 1)

## the pools: old (control) and new
C_POOLS <- list(
  list(id = "A_old", set = "old", pool = "A",  outcome = "is",   roster = ROSTER_A,  anchor = ANCHOR_IS),
  list(id = "B_old", set = "old", pool = "B",  outcome = "is",   roster = ROSTER_B,  anchor = ANCHOR_IS),
  list(id = "M_old", set = "old", pool = "M",  outcome = "mort", roster = ROSTER_M,  anchor = ANCHOR_MORT),
  list(id = "A_new", set = "new", pool = "A+", outcome = "is",   roster = ROSTER_AP, anchor = ANCHOR_IS),
  list(id = "B_new", set = "new", pool = "B+", outcome = "is",   roster = ROSTER_BP, anchor = ANCHOR_IS),
  list(id = "M_new", set = "new", pool = "M+", outcome = "mort", roster = ROSTER_MP, anchor = ANCHOR_MORT))
names(C_POOLS) <- vapply(C_POOLS, `[[`, "", "id")

## ---- 3. input files (md5-gated) -------------------------------------------------------------
c_path <- function(key) {
  p <- switch(key,
              new_rows = file.path(.c_root0, "data", "added_cohorts.csv"),
              chew     = file.path(.c_root0, "data", "chew_2022_death_counts.csv"),
              stop("unknown key ", key))
  if (!file.exists(p)) stop("missing input: ", p, call. = FALSE)
  got <- unname(tolower(tools::md5sum(p)))
  if (!identical(got, C_PINS[[key]]))
    stop(sprintf("md5 mismatch for %s: %s (expected %s). The input differs from the distributed file; review before running.", basename(p), got, C_PINS[[key]]), call. = FALSE)
  p
}

## ---- 4. the new rows, derived in R ----------------------------------------------------------------
## outcome "is" or "mort"; luo = which Luo-2025 estimate set: "primary" (Table 2), "tableS7", "per10".
## Luo-J-2021 (role luoj2021) and Al-Gibbawi-2021 (role primary) have one set each.
.C_NEW_COLS <- c("row_id", "study_id", "outcome_family", "analysis_role", "effect_basis", "dose_midpoint_pct",
                 "dose_reference_indicator", "arm_n_total", "arm_n_events", "HR_reported", "HR_ci_lower", "HR_ci_upper")
c_new_rows <- function(outcome, luo = "primary") {
  stopifnot(outcome %in% c("is", "mort"), luo %in% c("primary", "tableS7", "per10"))
  x <- utils::read.csv(c_path("new_rows"), stringsAsFactors = FALSE, na.strings = c("NA", ""), encoding = "UTF-8")   # strings marked UTF-8, no conversion (works in any locale); the CSV carries section and dagger signs in text columns
  stopifnot(all(.C_NEW_COLS %in% names(x)))
  x <- x[x$outcome_family == outcome, , drop = FALSE]
  keep <- (x$study_id == "Luo-2025" & x$analysis_role == luo) |
          (x$study_id == "Al-Gibbawi-2021" & x$analysis_role == "primary") |
          (x$study_id == "Luo-J-2021" & x$analysis_role == "luoj2021")
  x <- x[keep, , drop = FALSE]; rownames(x) <- NULL
  x$log_HR <- NA_real_; x$log_se <- NA_real_
  grp <- split(seq_len(nrow(x)), paste(x$study_id, x$analysis_role))
  for (g in grp) {
    r <- x[g, , drop = FALSE]; is_ref <- as.numeric(r$dose_reference_indicator) == 1
    if (sum(is_ref) != 1L) stop("new rows: exactly one reference row per study/role required: ", r$study_id[1], call. = FALSE)
    lh <- rep(0, nrow(r)); se <- rep(NA_real_, nrow(r))
    if (all(r$effect_basis == "hr_ci")) {
      hr <- as.numeric(r$HR_reported); lo <- as.numeric(r$HR_ci_lower); hi <- as.numeric(r$HR_ci_upper)
      stopifnot(all(hr[is_ref] == 1), all(is.finite(c(hr, lo, hi)[rep(!is_ref, 3)])),
                all(lo[!is_ref] < hr[!is_ref]), all(hr[!is_ref] < hi[!is_ref]))
      lh[!is_ref] <- log(hr[!is_ref])
      se[!is_ref] <- (log(hi[!is_ref]) - log(lo[!is_ref])) / 3.92          # convention of the frames
    } else if (all(r$effect_basis == "crude_rr_from_counts")) {
      a <- as.numeric(r$arm_n_events); n <- as.numeric(r$arm_n_total)
      stopifnot(all(is.finite(a)), all(is.finite(n)), all(a > 0), all(n > a))
      a0 <- a[is_ref]; n0 <- n[is_ref]
      rr <- (a / n) / (a0 / n0)                                              # crude risk ratio, computed here
      lh[!is_ref] <- log(rr[!is_ref])
      se[!is_ref] <- sqrt(1 / a[!is_ref] - 1 / n[!is_ref] + 1 / a0 - 1 / n0)   # Katz
      x$HR_reported[g] <- ifelse(is_ref, 1, rr)
      x$HR_ci_lower[g] <- ifelse(is_ref, NA, exp(lh - stats::qnorm(0.975) * se))
      x$HR_ci_upper[g] <- ifelse(is_ref, NA, exp(lh + stats::qnorm(0.975) * se))
    } else stop("new rows: unknown effect_basis for ", r$study_id[1], call. = FALSE)
    x$log_HR[g] <- lh; x$log_se[g] <- se
  }
  x$burden_value <- as.numeric(x$dose_midpoint_pct)
  x
}

.c_assemble <- function(base, nr, roster, old_ids) {
  old <- intersect(roster, old_ids); new <- setdiff(roster, old_ids)
  if (!all(new %in% c("Luo-2025", "Al-Gibbawi-2021", "Luo-J-2021")))
    stop("unknown study in roster: ", paste(setdiff(new, c("Luo-2025", "Al-Gibbawi-2021", "Luo-J-2021")), collapse = ", "), call. = FALSE)
  if (all(c("Luo-2025", "Luo-J-2021") %in% roster))
    stop("Luo-2025 and Luo-J-2021 overlap (NOAFCAMI registries); they are never pooled together.", call. = FALSE)
  b <- base[base$study_id %in% old, , drop = FALSE]
  n <- nr[nr$study_id %in% new, , drop = FALSE]
  if (nrow(n)) {
    miss <- setdiff(names(b), names(n))
    if (length(miss)) stop("new rows lack columns of the canonical frame: ", paste(miss, collapse = ", "), call. = FALSE)
    d <- rbind(b, n[, names(b), drop = FALSE])
  } else d <- b
  rownames(d) <- NULL
  stopifnot(setequal(unique(d$study_id), roster))
  d
}
## roster: any subset of ROSTER_B plus Luo-2025 / Al-Gibbawi-2021 / Luo-J-2021
## ---- Rosman 2026 at the midpoints of its published bands (decision of 13 December 2026) ------------
## The assigned percentages
## of Rosman 2026, stored in the data file as 5/25/60/92 (25 and 60 outside their own bands), are replaced
## in memory by the band midpoints 15/45/75/95, the rule of the other percentage-of-time cohorts. The data
## file is not changed. In c_begin() the gate runs first, on the stored values; the replacement applies after it.
C_ROSMAN_FROM <- c(5, 25, 60, 92); C_ROSMAN_TO <- c(15, 45, 75, 95); C_ROSMAN_ON <- FALSE
c_rosman_midpoints <- function(d) {
  if (!C_ROSMAN_ON) return(d)
  i <- which(d$study_id == "Rosman-2026")
  if (!length(i)) return(d)
  stopifnot(isTRUE(all.equal(sort(d$burden_value[i]), C_ROSMAN_FROM)))
  d$burden_value[i] <- C_ROSMAN_TO[match(d$burden_value[i], C_ROSMAN_FROM)]
  if ("dose_midpoint_pct" %in% names(d)) d$dose_midpoint_pct[i] <- d$burden_value[i]
  d
}
c_read_is <- function(roster, luo = "primary") {
  base <- c_rosman_midpoints(k2_read_is(ROSTER_B))
  .c_assemble(base, c_new_rows("is", luo), roster, ROSTER_B)
}
c_read_mort <- function(roster = ROSTER_MP, luo = "primary") {
  base <- k2_read_mort()
  .c_assemble(base, c_new_rows("mort", luo), roster, ROSTER_M)
}
c_read_pool <- function(p, luo = "primary") if (p$outcome == "is") c_read_is(p$roster, luo) else c_read_mort(p$roster, luo)

## Stage 1 with the declared routes (project router via k2_stage1)
c_s1 <- function(d, outcome) k2_stage1(d, if (outcome == "is") ROUTES_IS_C else ROUTES_MORT_C)
c_pool_s1 <- function(p, luo = "primary") c_s1(c_read_pool(p, luo), p$outcome)
c_sub <- function(s1, studies) s1[s1$study %in% studies, , drop = FALSE]

## ---- 5. one summary row per fitted set --------------------------------------------------------------
## Same columns as the scenario table of c04, without castle_b.
c_cells <- function(s1, anchor, label = "", note = "") {
  k <- nrow(s1)
  r <- data.frame(scenario = label, k = k, studies = if (k > 0) paste(s1$study, collapse = " + ") else "(none)",
                  PM_HR = NA_real_, PM_HK_lo = NA_real_, PM_HK_hi = NA_real_, PM_Wald_lo = NA_real_, PM_Wald_hi = NA_real_,
                  FE_HR = NA_real_, FE_lo = NA_real_, FE_hi = NA_real_, tau2 = NA_real_, I2 = NA_real_,
                  per10pp_HR = NA_real_, per10pp_lo = NA_real_, per10pp_hi = NA_real_, note = note, stringsAsFactors = FALSE)
  if (k == 0L) { r$note <- trimws(paste(note, "no cohort remains: not estimable")); return(r) }
  fe <- k2_pool(s1$b, s1$se, "FE", "wald", anchor)
  r$FE_HR <- fe$HR; r$FE_lo <- fe$lo; r$FE_hi <- fe$hi
  if (k == 1L) { r$note <- trimws(paste(note, "k = 1: not pooled; the FE columns show the cohort's own slope (Wald)")); return(r) }
  t2 <- k2_pm_tau2(s1$b, s1$se^2)
  pm  <- k2_pool(s1$b, s1$se, "PM", "hksj", anchor, t2 = t2)
  pmw <- k2_pool(s1$b, s1$se, "PM", "wald", anchor, t2 = t2)
  p10 <- k2_pool(s1$b, s1$se, "PM", "hksj", 10, t2 = t2)
  r$PM_HR <- pm$HR; r$PM_HK_lo <- pm$lo; r$PM_HK_hi <- pm$hi; r$PM_Wald_lo <- pmw$lo; r$PM_Wald_hi <- pmw$hi
  r$tau2 <- t2; r$I2 <- pm$I2; r$per10pp_HR <- p10$HR; r$per10pp_lo <- p10$lo; r$per10pp_hi <- p10$hi
  if (k == 2L) r$note <- trimws(paste(note, "k = 2: t with 1 df; DESCRIPTIVE; reported as registered, not interpreted"))
  r
}
c_fmt <- function(hr, lo, hi) ifelse(is.na(hr), "not estimable", sprintf("%.3f (%.3f-%.3f)", hr, lo, hi))

## ---- 6. the gate ----------------------------------------------------------------------------------------
C_PRINTED_PRIMARY <- list(A = c(1.076, 0.954, 1.213), B = c(1.060, 0.960, 1.170), M = c(1.055, 0.969, 1.148))
c_gate_primary <- function() {
  dB <- c_read_is(ROSTER_B); dM <- c_read_mort(ROSTER_M)
  ## the old-roster path of this batch must be the path of b_common.R (same data files, same rows)
  if (!isTRUE(all.equal(dB, k2_read_is(ROSTER_B), check.attributes = FALSE)) ||
      !isTRUE(all.equal(dM, k2_read_mort(), check.attributes = FALSE)))
    stop("GATE FAILED: c_read_is/c_read_mort on the old rosters differ from k2_read_is/k2_read_mort.", call. = FALSE)
  S  <- list(A = c_s1(dB[dB$study_id %in% ROSTER_A, , drop = FALSE], "is"), B = c_s1(dB, "is"), M = c_s1(dM, "mort"))
  AN <- c(A = ANCHOR_IS, B = ANCHOR_IS, M = ANCHOR_MORT)
  ok_all <- TRUE
  for (pl in names(S)) {
    r <- b_pm_cell(S[[pl]]$b, S[[pl]]$se, AN[[pl]]); r <- r[r$ci == "hksj", ]
    got <- round(c(r$HR, r$lo, r$hi), 3); ok <- all(abs(got - C_PRINTED_PRIMARY[[pl]]) < 1e-9)
    cat(sprintf("gate %s (old roster, k = %d): PM/HKSJ %s vs printed %s -> %s\n", pl, nrow(S[[pl]]),
                paste(sprintf("%.3f", got), collapse = " "), paste(sprintf("%.3f", C_PRINTED_PRIMARY[[pl]]), collapse = " "), if (ok) "PASS" else "FAIL"))
    ok_all <- ok_all && ok
  }
  if (!ok_all) stop("GATE FAILED: the reported construction is not reproduced on the old rosters. Stop; nothing from this run is to be used.", call. = FALSE)
  invisible(TRUE)
}

## ---- 7. controls against the outputs of an earlier run (not distributed) ------------------------------------
c_control <- function(tag, new, archive, key, vals = NULL, rtol = 1e-9, atol = 1e-12, allow_subset = FALSE) {
  mk <- function(status, detail = "", n = NA_integer_, maxd = NA_real_)
    data.frame(control = tag, archive = archive, status = status, n_cells = n, max_rel_diff = maxd, detail = detail, stringsAsFactors = FALSE)
  show <- function(r) { cat(sprintf("[control] %-36s vs %-34s %s%s\n", r$control, r$archive, r$status, if (nzchar(r$detail)) paste0("  (", r$detail, ")") else "")); r }
  f <- file.path(B_OLD_OUT, archive)
  if (!file.exists(f)) return(show(mk("SKIPPED", "archived file not found")))
  pin <- unname(C_CONTROL_MD5[archive]); got <- unname(tolower(tools::md5sum(f)))
  if (is.na(pin) || !identical(got, pin)) return(show(mk("SKIPPED", sprintf("archived md5 %s differs from its pin", got))))
  old <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(key %in% names(old)) || !all(key %in% names(new))) return(show(mk("DIFF", "key column missing")))
  kk <- function(d) if (is.null(key)) as.character(seq_len(nrow(d))) else do.call(paste, c(lapply(d[key], function(v) as.character(if (is.numeric(v)) signif(v, 12) else v)), sep = "|"))   # key = NULL: by position; numeric keys at 12 significant digits
  ko <- kk(old); kn <- kk(new)
  if (anyDuplicated(kn)) return(show(mk("DIFF", "duplicate keys in the new table")))
  idx <- match(ko, kn)
  if (anyNA(idx)) {
    if (!allow_subset) return(show(mk("DIFF", sprintf("%d archived rows have no counterpart in the new table", sum(is.na(idx))))))
    old <- old[!is.na(idx), , drop = FALSE]; idx <- idx[!is.na(idx)]      # archived rows outside the scope of this script
    if (!length(idx)) return(show(mk("DIFF", "no archived row has a counterpart")))
  }
  if (is.null(vals)) vals <- setdiff(intersect(names(old), names(new)), key)
  ncell <- 0L; maxd <- 0; bad <- character(0)
  for (v in vals) {
    if (!(v %in% names(new))) { bad <- c(bad, paste0(v, ":missing")); next }
    a <- old[[v]]; b <- new[[v]][idx]
    if (is.numeric(a) || is.logical(a)) {
      a <- as.numeric(a); b <- as.numeric(b)
      one_na <- xor(is.na(a), is.na(b)); both <- !is.na(a) & !is.na(b)
      d <- rep(0, length(a)); d[both] <- abs(a[both] - b[both])
      rel <- d / pmax(abs(a), 1e-12)
      viol <- one_na | (both & d > atol + rtol * abs(a))
      ncell <- ncell + length(a); if (any(both)) maxd <- max(maxd, rel[both])
      if (any(viol)) bad <- c(bad, sprintf("%s:%d", v, sum(viol)))
    } else {
      a <- as.character(a); b <- as.character(b); a[is.na(a)] <- ""; b[is.na(b)] <- ""
      ncell <- ncell + length(a)
      if (any(a != b)) bad <- c(bad, sprintf("%s:%d", v, sum(a != b)))
    }
  }
  if (length(bad)) show(mk("DIFF", paste("columns with differences:", paste(bad, collapse = ", ")), ncell, maxd))
  else show(mk("PASS", "", ncell, maxd))
}
c_control_write <- function(ctrl, tag) {
  df <- do.call(rbind, ctrl)
  c_write(df, sprintf("%s_controls.csv", tag))
  cat(sprintf("\nControls of %s: %d PASS, %d DIFF, %d SKIPPED (controls report; they do not stop the run)\n", tag,
              sum(df$status == "PASS"), sum(df$status == "DIFF"), sum(df$status == "SKIPPED")))
  invisible(df)
}

## ---- 8. console log with md5 of every input ---------------------------------------------------------------------------
c_begin <- function(tag, script_file, keys = c("is_v4", "mort_v2", "router", "reml")) {
  c_assert_out()
  f <- file.path(C_OUT, sprintf("%s_console.txt", tag))
  sink(f, split = TRUE)
  tryCatch({
    cat(sprintf("Pooled-analysis batch %s -- run at %s -- R %s\n", tag, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), R.version.string))
    for (nm in c(script_file, "c_common.R", "c_pins.R")) {
      sp <- file.path(C_DIR, nm)
      if (file.exists(sp)) cat(sprintf("script  %-44s md5 %s\n", nm, unname(tools::md5sum(sp))))
    }
    cat(sprintf("helper  %-44s md5 %s (pinned)\n", "b_common.R", unname(tools::md5sum(.bcommon))))
    cat(sprintf("input   %-44s md5 %s (gate OK)\n", "data/added_cohorts.csv", unname(tools::md5sum(c_path("new_rows")))))
    for (k in keys) cat(sprintf("input   %-44s md5 %s (gate OK)\n", K2_INPUTS[[k]], unname(tools::md5sum(k2_path(k)))))
    cat("Label: every analysis in this batch is POST HOC unless its header says otherwise; it is reported whatever it shows.\n")
    cat("Rosters: OLD = the original cohorts (A k=5, B k=6, M k=3; used as controls); NEW = A+ k=7, B+ k=8, M+ k=4 (Luo-2025 both outcomes, Al-Gibbawi-2021 stroke only).\n\n")
    C_ROSMAN_ON <<- FALSE
    c_gate_primary()
    C_ROSMAN_ON <<- TRUE
    cat("Rosman 2026: the assigned percentages stored in the data file (5/25/60/92) are replaced in memory by the band midpoints 15/45/75/95 (decision of 13 December 2026); the gate above ran on the stored values.\n")
    cat("\n")
  }, error = function(e) { while (sink.number() > 0) sink(); stop(e) })
  invisible(f)
}
c_end <- function(tag) {
  c_write(c(sprintf("Pooled-analysis batch %s run at %s", tag, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
            utils::capture.output(utils::sessionInfo())), sprintf("%s_sessionInfo.txt", tag))
  sink()
}
