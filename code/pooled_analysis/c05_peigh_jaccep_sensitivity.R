## =============================================================================
## c05_peigh_jaccep_sensitivity.R  --  pooled-analysis batch, step 5
##
##
## LABEL    POST HOC (decided before the original run). Kaplan 2019
##          stays in the reported pools; Peigh-JACC EP 2024 is a labelled sensitivity. Reported whatever it shows.
## SPECIFICATION  Source mmc1.docx (md5 45330ec442a7ffb626c4a1020ca8d460), Supplemental
##          Figure 5, adjusted ischaemic-stroke HRs vs no AF by baseline maximum daily AF duration:
##          6 min-<1 h 0.94 (0.57-1.55); 1-<5.5 h 1.44 (0.91-2.29); 5.5-<23.5 h 1.62 (1.01-2.59); >=23.5 h
##          1.81 (1.22-2.68). Independence route; coordinates V1 fraction-of-day midpoints (top closed at 24 h)
##          and V2 (top category at 90 %). Pools A and B (old: controls) and A+ and B+ (new), Kaplan replaced
##          by Peigh-JACC EP; PM root + unmodified HKSJ at 6.6 % vs 0 %.
##          Adjusted-estimates restriction (SENS-01 definition: adjustment_intensity > 0 in the frame; crude
##          Kaplan and Boriani excluded, and on the new roster crude Al-Gibbawi-2021 as well) with Peigh-JACC
##          EP added. The QUIPS-based restriction is not computed (Peigh-JACC EP is un-appraised).
##          Direction count: highest-category estimate > 1, over the roster cohorts, with Kaplan and with
##          Peigh-JACC EP; Wilson 95 % CI. On the new roster the count has n = 8.
## OUTPUTS  out/c05_console.txt, c05_peigh_jaccep_swap.csv, c05_direction_count_rows.csv, c05_direction_count.csv,
##          c05_controls.csv, c05_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c05", "c05_peigh_jaccep_sensitivity.R")
ctrl <- list()

pj_hr <- c(0.94, 1.44, 1.62, 1.81); pj_lo <- c(0.57, 0.91, 1.01, 1.22); pj_hi <- c(1.55, 2.29, 2.59, 2.68)
pj_y  <- log(pj_hr); pj_v <- ((log(pj_hi) - log(pj_lo)) / (2 * stats::qnorm(0.975)))^2
slope_indep <- function(x, y, v) { den <- sum(x^2 / v); c(b = sum(x * y / v) / den, se = sqrt(1 / den)) }
X <- list(V1 = c(1.1 / 2, 6.5 / 2, 29 / 2, 47.5 / 2) / 24 * 100,
          V2 = c(c(1.1 / 2, 6.5 / 2, 29 / 2) / 24 * 100, 90))
cat(sprintf("coordinates V1: %s | V2: %s\n", paste(round(X$V1, 2), collapse = "/"), paste(round(X$V2, 2), collapse = "/")))

top_est <- function(g) { nz <- g[as.numeric(g$dose_reference_indicator) != 1, ]; exp(as.numeric(nz$log_HR[which.max(nz$burden_value)])) }
wilson <- function(x, n) { zz <- stats::qnorm(0.975); pp <- x / n; den <- 1 + zz^2 / n
  c(lo = (pp + zz^2 / (2 * n) - zz * sqrt(pp * (1 - pp) / n + zz^2 / (4 * n^2))) / den,
    hi = (pp + zz^2 / (2 * n) + zz * sqrt(pp * (1 - pp) / n + zz^2 / (4 * n^2))) / den) }

all_res <- list(); all_cnt <- list(); all_dc <- list()
for (set in c("old", "new")) {
  pA <- C_POOLS[[paste0("A_", set)]]; pB <- C_POOLS[[paste0("B_", set)]]
  dB <- c_read_pool(pB); s1 <- c_s1(dB, "is"); s1A <- c_sub(s1, pA$roster)
  pooled <- function(sw) with(sw, k2_pool(b, se, "PM", "hksj", anchor = ANCHOR_IS))
  rA <- pooled(s1A); rB <- pooled(s1)
  res <- list()
  res[["rep"]] <- data.frame(variant = "reported", roster = c(pA$pool, pB$pool), k = c(rA$k, rB$k), peigh_b = NA_real_, peigh_se = NA_real_,
                             HR = c(rA$HR, rB$HR), lo = c(rA$lo, rB$lo), hi = c(rA$hi, rB$hi), I2 = c(rA$I2, rB$I2),
                             tau2 = c(rA$tau2, rB$tau2), note = "reported pools (old roster: the gate reproduces the reported values)", stringsAsFactors = FALSE)
  for (nm in names(X)) {
    pj <- slope_indep(X[[nm]], pj_y, pj_v)
    for (rs in c("A", "B")) {
      base <- if (rs == "A") s1A else s1
      sw <- base[base$study != "Kaplan-2019", c("study", "b", "se")]
      sw <- rbind(sw, data.frame(study = "Peigh-JACCEP-2024", b = pj[["b"]], se = pj[["se"]]))
      r <- pooled(sw)
      res[[paste(nm, rs)]] <- data.frame(variant = nm, roster = if (rs == "A") pA$pool else pB$pool, k = r$k,
        peigh_b = pj[["b"]], peigh_se = pj[["se"]], HR = r$HR, lo = r$lo, hi = r$hi, I2 = r$I2, tau2 = r$tau2,
        note = "POST HOC; Kaplan replaced by Peigh-JACC EP; independence route; PM + HKSJ at 6.6% vs 0%", stringsAsFactors = FALSE)
    }
  }
  adj <- vapply(s1$study, function(s) as.numeric(dB$adjustment_intensity[dB$study_id == s][1]) > 0, logical(1))
  for (nm in names(X)) {
    pj <- slope_indep(X[[nm]], pj_y, pj_v)
    sw <- s1[adj, c("study", "b", "se")]
    sw <- rbind(sw, data.frame(study = "Peigh-JACCEP-2024", b = pj[["b"]], se = pj[["se"]]))
    r <- pooled(sw)
    res[[paste(nm, "adj")]] <- data.frame(variant = nm, roster = "SENS-01 adjusted + Peigh-JACC EP", k = r$k,
      peigh_b = pj[["b"]], peigh_se = pj[["se"]], HR = r$HR, lo = r$lo, hi = r$hi, I2 = r$I2, tau2 = r$tau2,
      note = paste0("POST HOC; adjusted-estimates subset (", paste(s1$study[!adj], collapse = ", "), " excluded as crude) + Peigh-JACC EP; old printed SENS-01 (k = 4) 1.091 (0.890-1.339)"),
      stringsAsFactors = FALSE)
  }
  all_res[[set]] <- cbind(roster_set = set, do.call(rbind, res))

  ## direction count over the roster of Pool B / B+
  ids <- s1$study
  dc <- data.frame(study = ids, top_HR = vapply(ids, function(s) top_est(dB[dB$study_id == s, ]), numeric(1)), row.names = NULL)
  dc$direction_positive <- dc$top_HR > 1
  dc2 <- rbind(dc[dc$study != "Kaplan-2019", ], data.frame(study = "Peigh-JACCEP-2024", top_HR = 1.81, direction_positive = TRUE))
  cat(sprintf("\nHighest-category estimates from the frame (%s roster):\n", set)); print(dc)
  cnt <- data.frame(roster = c(sprintf("Pool %s with Kaplan (reported)", pB$pool), sprintf("Pool %s with Peigh-JACC EP (post hoc)", pB$pool)),
                    positive = c(sum(dc$direction_positive), sum(dc2$direction_positive)), n = c(nrow(dc), nrow(dc2)))
  cnt$wilson_lo <- mapply(function(x, n) wilson(x, n)[["lo"]], cnt$positive, cnt$n)
  cnt$wilson_hi <- mapply(function(x, n) wilson(x, n)[["hi"]], cnt$positive, cnt$n)
  all_cnt[[set]] <- cbind(roster_set = set, cnt)
  all_dc[[set]] <- rbind(cbind(roster_set = set, set = "with Kaplan", dc), cbind(roster_set = set, set = "with Peigh-JACC EP", dc2))
}
out <- do.call(rbind, all_res); rownames(out) <- NULL
cnt <- do.call(rbind, all_cnt); rownames(cnt) <- NULL
dcr <- do.call(rbind, all_dc); rownames(dcr) <- NULL
c_write(out, "c05_peigh_jaccep_swap.csv"); c_write(dcr, "c05_direction_count_rows.csv"); c_write(cnt, "c05_direction_count.csv")
cat("\nPeigh-JACC EP in place of Kaplan (PM + HKSJ at 6.6 % vs 0 %):\n"); print(out[, c("roster_set", "variant", "roster", "k", "HR", "lo", "hi", "I2", "tau2")], digits = 5)
cat("\nDirection count (highest-category estimate > 1), Wilson 95 % CI (old printed: 5/6, 44-97 %):\n"); print(cnt, digits = 4)
ctrl[[1]] <- c_control("c05 Peigh-JACC swap", out[out$roster_set == "old", ], "b05_peigh_jaccep_swap.csv", c("variant", "roster"),
                       c("k", "peigh_b", "peigh_se", "HR", "lo", "hi", "I2", "tau2"))
ctrl[[2]] <- c_control("c05 direction count", cnt[cnt$roster_set == "old", ], "b05_direction_count.csv", "roster",
                       c("positive", "n", "wilson_lo", "wilson_hi"))

cat("\nFixed reading: the reported pools keep Kaplan; this substitution is not used for inference. If any interval excludes unity, it rests on a post hoc substitution of an un-appraised estimate.\n")
c_control_write(ctrl, "c05")
c_end("c05")
