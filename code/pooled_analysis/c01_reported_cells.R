## =============================================================================
## c01_reported_cells.R  --  pooled-analysis batch, step 1
##
##
## PURPOSE  The reported pooled cells (PM tau2 by the direct root + unmodified HKSJ on t(k-1);
##          DL and REML comparators; Wald beside HKSJ) for the OLD rosters (A k=5, B k=6, M k=3 =
##          controls, compared with the outputs of an earlier run) and the NEW rosters
##          (A+ k=7, B+ k=8, M+ k=4). The specification was fixed beforehand; nothing is added after
##          seeing output. No Bayesian model is fitted in this batch.
## GATE     (in c_begin) the old rosters reproduce 1.076 (0.954-1.213), 1.060 (0.960-1.170),
##          1.055 (0.969-1.148) at 3 dp or the run stops.
## OUTPUTS  out/c01_console.txt, c01_stage1.csv, c01_4b_panels.csv, c01_6pct_reference_rows.csv,
##          c01_tableS5_frequentist.csv, c01_weight_shares.csv, c01_hk_q.csv, c01_deviations.csv,
##          c01_old_vs_new_primary.csv, c01_controls.csv, c01_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c01", "c01_reported_cells.R")
ctrl <- list()

S1 <- lapply(C_POOLS, c_pool_s1)
st <- do.call(rbind, lapply(C_POOLS, function(p) cbind(roster_set = p$set, pool = p$pool, S1[[p$id]])))
rownames(st) <- NULL
c_write(st, "c01_stage1.csv")
cat("Stage-1 slopes (per percentage point), all six pools:\n"); print(st, digits = 6)
old <- st[st$roster_set == "old", ]
ctrl[[1]] <- c_control("c01 stage1", old, "b01_stage1.csv", c("pool", "study"), c("b", "se", "route", "b_indep", "se_indep"))

## ---- B. estimator x interval panels at the anchor and at the 6 %-reference ------------------------------
panel_for <- function(p, ref = 0) {
  s <- S1[[p$id]]; an <- p$anchor
  cc <- rbind(cbind(pool = p$pool, b_dl_cell(s$b, s$se, an, ref = ref)),
              cbind(pool = p$pool, b_reml_cell(s$b, s$se, an, ref = ref)),
              cbind(pool = p$pool, b_pm_cell(s$b, s$se, an, ref = ref)))
  cc$q_HK <- vapply(seq_len(nrow(cc)), function(i) {
    w <- 1 / (s$se^2 + cc$tau2[i]); mu <- sum(w * s$b) / sum(w); sum(w * (s$b - mu)^2) / (length(s$b) - 1) }, numeric(1))
  cbind(roster_set = p$set, cc)
}
cells <- do.call(rbind, lapply(C_POOLS, panel_for)); rownames(cells) <- NULL
cells$as_text <- c_fmt(cells$HR, cells$lo, cells$hi)
ref6 <- do.call(rbind, lapply(C_POOLS, function(p) { r <- panel_for(p, ref = 6); r$q_HK <- NULL; r })); rownames(ref6) <- NULL
c_write(cells, "c01_4b_panels.csv")
c_write(ref6, "c01_6pct_reference_rows.csv")
cat("\nEstimator x interval panels (HR at the anchor vs 0 %; 6.6 % stroke, 11.4 % mortality):\n")
print(cells[, c("roster_set", "pool", "method", "ci", "k", "tau2", "q_HK", "HR", "lo", "hi")], digits = 6)
o <- cells[cells$roster_set == "old", ]
ctrl[[2]] <- c_control("c01 stroke panels A,B", o[o$pool %in% c("A", "B"), ], "b01_4b_stroke_panel_vs_DP04.csv", c("pool", "method", "ci"),
                       c("k", "beta", "se", "tau2", "Q", "I2", "contrast", "HR", "lo", "hi", "q_HK"))
ctrl[[3]] <- c_control("c01 mortality panel M", o[o$pool == "M", ], "b01_4b_mortality_panel.csv", c("pool", "method", "ci"),
                       c("k", "beta", "se", "tau2", "Q", "I2", "contrast", "HR", "lo", "hi", "q_HK"))
r6 <- ref6[ref6$roster_set == "old", ]
ctrl[[4]] <- c_control("c01 6%-reference rows", r6, "b01_4b_6pct_reference_rows.csv", c("pool", "method", "ci"),
                       c("k", "beta", "se", "tau2", "Q", "I2", "contrast", "HR", "lo", "hi"))

## ---- C. Frequentist projections, PM + HKSJ, 0 %-reference --------------------------------------------------------
proj <- do.call(rbind, lapply(C_POOLS, function(p) {
  s <- S1[[p$id]]; dd <- c(5, 10, 25, 50, p$anchor)
  do.call(rbind, lapply(dd, function(d) {
    r <- b_pm_cell(s$b, s$se, d); r <- r[r$ci == "hksj", ]
    cbind(roster_set = p$set, pool = p$pool, dose = d, r)
  }))
}))
rownames(proj) <- NULL; proj$as_text <- c_fmt(proj$HR, proj$lo, proj$hi)
c_write(proj, "c01_tableS5_frequentist.csv")
cat("\nFrequentist projections (PM + HKSJ):\n"); print(proj[, c("roster_set", "pool", "dose", "k", "HR", "lo", "hi")], digits = 6)
po <- proj[proj$roster_set == "old", ]
ctrl[[5]] <- c_control("c01 frequentist projections", po, "b01_tableS5_frequentist.csv", c("pool", "dose", "method", "ci"),
                       c("k", "beta", "se", "tau2", "Q", "I2", "contrast", "HR", "lo", "hi"))

## ---- D. GRADE weight shares of High-RoB estimates (QUIPS ratings declared in c_common.R) ----------------------------------
wsh <- do.call(rbind, lapply(C_POOLS, function(p) {
  s <- S1[[p$id]]
  do.call(rbind, lapply(c("PM", "REML", "DL", "FE"), function(m) {
    t2 <- k2_tau2(s$b, s$se^2, m); w <- 1 / (s$se^2 + t2); w <- w / sum(w)
    data.frame(roster_set = p$set, pool = p$pool, method = m, tau2 = t2,
               high_rob_share_pct = round(100 * sum(w[QUIPS_OVERALL[s$study] == "High"]), 2),
               exceeds_50pct = 100 * sum(w[QUIPS_OVERALL[s$study] == "High"]) > 50,
               weights = paste(sprintf("%s=%.1f", s$study, 100 * w), collapse = "; "))
  }))
}))
rownames(wsh) <- NULL
c_write(wsh, "c01_weight_shares.csv")
cat("\nHigh-RoB weight shares (rule: down-rate by two levels if more than 50 %):\n"); print(wsh[, c("roster_set", "pool", "method", "tau2", "high_rob_share_pct", "exceeds_50pct")], digits = 5)
ctrl[[6]] <- c_control("c01 weight shares", wsh[wsh$roster_set == "old", ], "b01_weight_shares.csv", c("pool", "method"),
                       c("tau2", "high_rob_share_pct", "weights"))

## ---- E. HK scaling factor q (1 at the PM root by construction) ---------------------------------------------------------
hkq <- cells[, c("roster_set", "pool", "method", "ci", "tau2", "q_HK")]
c_write(hkq, "c01_hk_q.csv")
ctrl[[7]] <- c_control("c01 HK q", hkq[hkq$roster_set == "old", ], "b01_hk_q.csv", c("pool", "method", "ci"), c("tau2", "q_HK"))

## ---- F. stroke A <-> B deviation at the 0 %-reference; the mortality A <-> C row needs the stored Bayesian fit: not re-run
pmhr <- function(id) { p <- C_POOLS[[id]]; s <- S1[[id]]; b_pm_cell(s$b, s$se, p$anchor)$HR[1] }
dev <- data.frame(roster_set = c("old", "new"), comparison = "stroke A<->B, 0%-ref",
                  first = c(pmhr("A_old"), pmhr("A_new")), second = c(pmhr("B_old"), pmhr("B_new")))
dev$pct_over_second <- 100 * (dev$first - dev$second) / dev$second
dev$pct_over_first  <- 100 * (dev$first - dev$second) / dev$first
c_write(dev, "c01_deviations.csv")
cat("\nStroke A<->B deviation (PM point estimates; the printed OLD value is 1.50 %):\n"); print(dev, digits = 6)

## ---- G. old vs new, the reported cell (PM + HKSJ at the anchor) -------------------------------------------------------------
g <- function(id) { p <- C_POOLS[[id]]; s <- S1[[id]]; r <- b_pm_cell(s$b, s$se, p$anchor); r[r$ci == "hksj", ] }
ovn <- do.call(rbind, lapply(c("A", "B", "M"), function(pl) {
  a <- g(paste0(pl, "_old")); b <- g(paste0(pl, "_new"))
  data.frame(pool = pl, k_old = a$k, HR_old = a$HR, lo_old = a$lo, hi_old = a$hi, tau2_old = a$tau2, I2_old = a$I2,
             pool_new = paste0(pl, "+"), k_new = b$k, HR_new = b$HR, lo_new = b$lo, hi_new = b$hi, tau2_new = b$tau2, I2_new = b$I2,
             delta_HR = b$HR - a$HR, text_old = c_fmt(a$HR, a$lo, a$hi), text_new = c_fmt(b$HR, b$lo, b$hi))
}))
c_write(ovn, "c01_old_vs_new_primary.csv")
cat("\nReported cell, old vs new roster (PM + unmodified HKSJ at the anchor; descriptive comparison, nothing is selected):\n")
print(ovn[, c("pool", "k_old", "text_old", "pool_new", "k_new", "text_new", "I2_old", "I2_new")], digits = 6)

c_control_write(ctrl, "c01")
c_end("c01")
