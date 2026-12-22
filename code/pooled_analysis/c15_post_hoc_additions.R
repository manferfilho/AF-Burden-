## =============================================================================
## c15_post_hoc_additions.R  --  pooled-analysis batch, step 15  (post hoc additions on the new rosters)
##
##
## LABEL    ALL POST HOC (results known when the variants were written); reported whatever they show; none
##          replaces the reported pool. The Luo-2025 convention "most adjusted model" and the Table S7 row were
##          stated after the values were known. The percent-of-time slope of Luo-2025
##          (per 10 pp) is a different parametrisation of the same cohort, shown for transparency.
## SPECIFICATION  Stage 1 with the declared routes, Stage 2 = Paule-Mandel tau2 + unmodified Hartung-Knapp
##          (c_cells), 6.6 % vs 0 % (stroke) and 11.4 % vs 0 % (mortality) and per 10 pp. Pools A+ (k = 7) and B+
##          (k = 8) for stroke, M+ (k = 4) for mortality. Variants:
##   V0  reported new roster                          V1  without Luo-2025
##   V2  without Al-Gibbawi-2021 (stroke only)        V3  Luo-J-2021 in place of Luo-2025 (Luo-J is a replacement
##                                                        only: it overlaps Luo-2025 in the NOAFCAMI registries and
##                                                        is never pooled with it); Al-Gibbawi kept in stroke
##   V3b Luo-J-2021 in place of Luo-2025, Al-Gibbawi dropped (stroke only)
##   V4  Luo-2025 Table S7 estimates (alternative adjustment set) V5  Luo-2025 per-10 % slope (coordinates 0/10)
##   V6  Al-Gibbawi coordinates at the LOWER band bounds (0 / 1 / 10)   (stroke only)
##   V7  Al-Gibbawi coordinates at the UPPER band bounds (1 / 10 / 100) (stroke only)
##   V8  Luo-2025 coordinates at the range midpoints (7.645 / 57.645)
##   (the full coordinate grid is in c09; V6-V8 are the named single-axis moves, for the text)
## OUTPUTS  out/c15_console.txt, c15_post_hoc_additions.csv, c15_study_slopes.csv, c15_controls.csv, c15_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c15", "c15_post_hoc_additions.R")
ctrl <- list()

set_x <- function(d, s, newx) {
  i <- which(d$study_id == s); o <- i[order(d$burden_value[i])]
  stopifnot(length(o) == length(newx)); d$burden_value[o] <- newx; d
}
AG_LOWER <- c(0, 1, 10); AG_UPPER <- c(1, 10, 100); LUO_MID <- c(7.645, 57.645)

## variant table: roster modifications per outcome
variants <- function(outcome) {
  v <- list(
    list(id = "V0",  label = "reported new roster",                                   luo = "Luo-2025",   ag = TRUE,  est = "primary", x = NULL),
    list(id = "V1",  label = "without Luo-2025",                                      luo = NA,           ag = TRUE,  est = "primary", x = NULL),
    list(id = "V2",  label = "without Al-Gibbawi-2021",                               luo = "Luo-2025",   ag = FALSE, est = "primary", x = NULL),
    list(id = "V3",  label = "Luo-J-2021 in place of Luo-2025 (replacement only)",    luo = "Luo-J-2021", ag = TRUE,  est = "primary", x = NULL),
    list(id = "V3b", label = "Luo-J-2021 in place of Luo-2025, without Al-Gibbawi-2021", luo = "Luo-J-2021", ag = FALSE, est = "primary", x = NULL),
    list(id = "V4",  label = "Luo-2025 Table S7 estimates (alternative adjustment set)", luo = "Luo-2025", ag = TRUE, est = "tableS7", x = NULL),
    list(id = "V5",  label = "Luo-2025 per-10 % slope (coordinates 0 / 10)",           luo = "Luo-2025",   ag = TRUE,  est = "per10",   x = NULL),
    list(id = "V6",  label = "Al-Gibbawi coordinates at lower band bounds (0 / 1 / 10)", luo = "Luo-2025", ag = TRUE,  est = "primary", x = list(s = "Al-Gibbawi-2021", v = AG_LOWER)),
    list(id = "V7",  label = "Al-Gibbawi coordinates at upper band bounds (1 / 10 / 100)", luo = "Luo-2025", ag = TRUE, est = "primary", x = list(s = "Al-Gibbawi-2021", v = AG_UPPER)),
    list(id = "V8",  label = "Luo-2025 coordinates at range midpoints (7.645 / 57.645)", luo = "Luo-2025", ag = TRUE,  est = "primary", x = list(s = "Luo-2025", v = LUO_MID)))
  if (outcome == "mort") v <- Filter(function(z) !(z$id %in% c("V2", "V3b", "V6", "V7")), v)   # Al-Gibbawi has no mortality estimate
  v
}
build_roster <- function(p, z) {
  base <- if (p$outcome == "mort") ROSTER_M else if (p$pool == "A+") ROSTER_A else ROSTER_B
  c(base, if (!is.na(z$luo)) z$luo, if (p$outcome == "is" && isTRUE(z$ag)) "Al-Gibbawi-2021")
}

rows <- list(); slopes <- list()
for (pid in c("A_new", "B_new", "M_new")) {
  p <- C_POOLS[[pid]]; anchor <- p$anchor
  for (z in variants(p$outcome)) {
    ros <- build_roster(p, z)
    d <- if (p$outcome == "is") c_read_is(ros, luo = z$est) else c_read_mort(ros, luo = z$est)
    if (!is.null(z$x)) d <- set_x(d, z$x$s, z$x$v)
    s1 <- c_s1(d, p$outcome)
    r <- c_cells(s1, anchor, sprintf("%s %s", z$id, z$label))
    rows[[length(rows) + 1]] <- cbind(roster_set = "new-variants", pool = p$pool, variant = z$id, outcome = p$outcome, r)
    sl <- data.frame(pool = p$pool, variant = z$id, study = s1$study, b = s1$b, se = s1$se, HR_per10pp = exp(10 * s1$b),
                     HR_per10pp_lo = exp(10 * (s1$b - stats::qnorm(0.975) * s1$se)), HR_per10pp_hi = exp(10 * (s1$b + stats::qnorm(0.975) * s1$se)),
                     stringsAsFactors = FALSE)
    slopes[[length(slopes) + 1]] <- sl
  }
}
res <- do.call(rbind, rows); rownames(res) <- NULL
res$text <- c_fmt(res$PM_HR, res$PM_HK_lo, res$PM_HK_hi)
c_write(res, "c15_post_hoc_additions.csv")
sl <- do.call(rbind, slopes); rownames(sl) <- NULL
c_write(sl, "c15_study_slopes.csv")
cat("Post hoc additions (PM + unmodified HKSJ; anchor 6.6 % stroke, 11.4 % mortality):\n")
print(res[, c("pool", "variant", "scenario", "k", "PM_HR", "PM_HK_lo", "PM_HK_hi", "per10pp_HR", "per10pp_lo", "per10pp_hi", "tau2", "I2")], digits = 5)
cat("\nThe Luo cohort in each of its parametrisations and Luo-J-2021 (study-level slopes, HR per 10 pp):\n")
print(sl[sl$study %in% c("Luo-2025", "Luo-J-2021", "Al-Gibbawi-2021"), ], digits = 5)

## consistency with the reported cells of the same run: V0 equals the reported pool; V1 (mortality) equals the old M roster
chk <- list()
for (pid in c("A_new", "B_new", "M_new")) {
  p <- C_POOLS[[pid]]; s1 <- c_pool_s1(p); rr <- c_cells(s1, p$anchor, "reported")
  v0 <- res[res$pool == p$pool & res$variant == "V0", ]
  chk[[length(chk) + 1]] <- data.frame(control = sprintf("c15 V0 equals the reported pool %s", p$pool), archive = "this run (c_cells)",
    status = if (isTRUE(all.equal(c(rr$PM_HR, rr$PM_HK_lo, rr$PM_HK_hi), c(v0$PM_HR, v0$PM_HK_lo, v0$PM_HK_hi), tolerance = 1e-12))) "PASS" else "DIFF",
    n_cells = 3L, max_rel_diff = NA_real_, detail = "", stringsAsFactors = FALSE)
}
po <- C_POOLS[["M_old"]]; so <- c_pool_s1(po); ro <- c_cells(so, po$anchor, "old M"); v1 <- res[res$pool == "M+" & res$variant == "V1", ]
chk[[length(chk) + 1]] <- data.frame(control = "c15 M+ V1 (without Luo-2025) equals the old M pool", archive = "this run (c_cells)",
  status = if (isTRUE(all.equal(c(ro$PM_HR, ro$PM_HK_lo, ro$PM_HK_hi), c(v1$PM_HR, v1$PM_HK_lo, v1$PM_HK_hi), tolerance = 1e-12))) "PASS" else "DIFF",
  n_cells = 3L, max_rel_diff = NA_real_, detail = "", stringsAsFactors = FALSE)
for (i in seq_along(chk)) { ctrl[[length(ctrl) + 1]] <- chk[[i]]; cat(sprintf("[control] %-52s %s\n", chk[[i]]$control, chk[[i]]$status)) }

cat("\nFixed reading: Luo-J-2021 replaces Luo-2025 and is never added to it (overlapping registries); every row here is post hoc, none replaces the reported pool, and the coordinate rows (V6-V8) show how far an assumed band bound moves the estimate, they do not select a value.\n")
c_control_write(ctrl, "c15")
c_end("c15")
