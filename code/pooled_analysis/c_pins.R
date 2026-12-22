## =============================================================================
## c_pins.R  --  md5 values of files read by the pooled-analysis batch (read by c_common.R; data only)
##
## C_PINS          the added-cohorts table, the Chew 2022 death counts and b_common.R
##                 (the data files of the original cohorts and the two helper files are pinned in b_common.R).
## C_CONTROL_MD5   md5 values of the outputs of an earlier run, with which the old-roster controls were
##                 compared. Those outputs are not distributed: each such control reports SKIPPED, and
##                 nothing else depends on them.
## =============================================================================

C_PINS <- c(
  new_rows = "0a006f94b2c2d1900d3bccc0cbdf070c",   # data/added_cohorts.csv
  chew     = "f3671e503c9df386f2a7fcfec88c58a7",   # data/chew_2022_death_counts.csv
  b_common = "8d72d0d278308195d60c612452a72e29"    # code/pooled_analysis/b_common.R
)

C_CONTROL_MD5 <- c(
  "b01_stage1.csv"                    = "c908b9ff54cab4de2cf3c049beafa62c",
  "b01_4b_stroke_panel_vs_DP04.csv"   = "055dbfd867a4a820a5689bd24a7720a6",
  "b01_4b_mortality_panel.csv"        = "acb0d7ff036a9d4cb2305d95b544e04e",
  "b01_4b_6pct_reference_rows.csv"    = "db95038ac936be4d1af301cbc607280b",
  "b01_tableS5_frequentist.csv"       = "dff47cc6af933cfc5eb51b52896f0bc1",
  "b01_weight_shares.csv"             = "249a3ebf41664786c5a82ee83ff169ea",
  "b01_hk_q.csv"                      = "41967939165a4593b90cdef4248dbd94",
  "b01_deviations.csv"                = "8dea0d9b01abd44a1320f4d4954c1940",
  "b02_study_rows_stroke.csv"         = "41443ec8bee4b64183e99d164190a558",
  "b02_pooled_rows_stroke.csv"        = "a69a3bfd8524a0f366ac8804eec9d558",
  "b02_study_rows_mortality.csv"      = "e65b51386bbefa1804a3ef2208cf52ab",
  "b03_heterogeneity_per10pp.csv"     = "aa11163841e239f2dcd736b236b32d77",
  "b04_mortality_sensitivities.csv"   = "b8291c7f251f4e9284a9adb876031b97",
  "b05_peigh_jaccep_swap.csv"         = "1ce31224438415b26c2356dae9d0e50e",
  "b05_direction_count.csv"           = "aa2721c1271f1c259c683a747c564640",
  "b06_aftype_strata.csv"             = "3ef20498a8b0312ce02cb4cf8d72d8fb",
  "b06_tier_cells.csv"                = "737b09723edacfc0a54708d4b5c19e23",
  "b07_stage1_by_covariance.csv"      = "0c08036fa298011282fd3e74d9871241",
  "b07_pools_by_covariance.csv"       = "a78c0094162c35a07c76643dc6063150",
  "b08_one_stage_vs_two_stage.csv"    = "8c40bcaa1a111bb04223cbdd2ba679ce",
  "b09_summary.csv"                   = "3b95933e03742a425ef29114e71ae671",
  "b09_grid_poolA.csv"                = "37e55c223db6c55a08b7405de83c2b36",
  "b09_grid_poolB.csv"                = "78dae2649f899afa2aa85ea9386d6222",
  "b09_scaling_display.csv"           = "e2dcc363562ba52a85c48a59cc84f4a0",
  "b11_goodness_of_fit.csv"           = "1e52ae2f27d3420828f90604c69f9dca",
  "b13_tier_root_check.csv"           = "f5186e15cdb51325e4d7ccf920ef5d94",
  "b13_QE_grid.csv"                   = "96ade9595c9cae8f89f475b38d2fa9fb",
  "b13b_pm_tol_check.csv"             = "fa8f98462b9e1bda30b614edbfbbbc70"
)
