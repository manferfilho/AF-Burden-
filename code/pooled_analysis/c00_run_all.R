## =============================================================================
## c00_run_all.R  --  driver of the pooled-analysis batch
##
## Run from the repository root (see README.md):
##   source("code/pooled_analysis/c00_run_all.R")
##
## WHAT IT DOES  Runs c01 ... c09, c11 ... c15 (there is no c10), each in a fresh environment, with the
##   console sink reset between scripts. A script that fails is recorded as FAILED and the next one still
##   runs, except that a failed gate (in any script) stops the whole batch: nothing from a run that does not
##   reproduce the pooled estimates of the original cohorts is to be used. Writes c00_status.csv,
##   c00_controls_summary.csv (every control of every script: PASS / DIFF / SKIPPED) and c00_console.txt.
## OUTPUT FOLDER  output/pooled_analysis/ only (c_write refuses anything else). Files already there are moved
##   to output/pooled_analysis/_previous_run_<time>/ first. The data files are read, never written.
## =============================================================================

.c00_root <- Sys.getenv("AFB_ROOT", unset = "")
if (!nzchar(.c00_root)) .c00_root <- getwd()
.c00_dir <- normalizePath(file.path(.c00_root, "code", "pooled_analysis"), winslash = "/", mustWork = TRUE)
.c00_out <- file.path(.c00_root, "output", "pooled_analysis"); dir.create(.c00_out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(AFB_ROOT = .c00_root)

.c00_scripts <- c("c01_reported_cells.R", "c02_stratification_by_family.R", "c03_heterogeneity_table.R",
                  "c04_mortality_sensitivities.R", "c05_peigh_jaccep_sensitivity.R", "c06_subgroup_refits.R",
                  "c07_count_based_covariance.R", "c08_onestage_verification.R", "c09_coordinate_specification_curve.R",
                  "c11_goodness_of_fit.R", "c12_session_versions.R", "c13_tier_root_checks.R",
                  "c14_stroke_sens.R", "c15_post_hoc_additions.R")

## stale results of an earlier invocation must never be mistaken for this run: every top-level file of out/ is MOVED (not deleted) into out/_previous_run_<time>/
.c00_stale <- list.files(.c00_out, full.names = TRUE)                     # every top-level file of out/ (folders stay)
.c00_stale <- .c00_stale[!dir.exists(.c00_stale)]
if (length(.c00_stale)) {
  .c00_prev <- file.path(.c00_out, paste0("_previous_run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  dir.create(.c00_prev, showWarnings = FALSE); file.rename(.c00_stale, file.path(.c00_prev, basename(.c00_stale)))
}
.c00_log <- file.path(.c00_out, "c00_console.txt")
cat(sprintf("Pooled-analysis batch driver -- %s -- R %s\n\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), R.version.string),
    file = .c00_log)
.c00_status <- list(); .c00_halt <- FALSE
for (.f in .c00_scripts) {
  if (.c00_halt) { .c00_status[[length(.c00_status) + 1]] <- data.frame(script = .f, status = "NOT RUN (batch halted)", seconds = NA_real_, message = "", stringsAsFactors = FALSE); next }
  cat(sprintf("\n=== %s ===\n", .f))
  t0 <- Sys.time(); msg <- ""
  ok <- tryCatch({ source(file.path(.c00_dir, .f), local = new.env(parent = globalenv())); TRUE },
                 error = function(e) { msg <<- conditionMessage(e); FALSE })
  while (sink.number() > 0) sink()                       # a failed script may leave its sink open
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  .c00_status[[length(.c00_status) + 1]] <- data.frame(script = .f, status = if (ok) "OK" else "FAILED", seconds = round(secs, 1),
                                                       message = gsub("[\r\n]+", " ", msg), stringsAsFactors = FALSE)
  line <- sprintf("%-40s %s  %6.1f s  %s\n", .f, if (ok) "OK    " else "FAILED", secs, msg)
  cat(line); cat(line, file = .c00_log, append = TRUE)
  if (!ok && grepl("GATE FAILED", msg, fixed = TRUE)) {
    cat("GATE FAILED: the batch is halted. Nothing from this run is to be used.\n")
    cat("GATE FAILED: the batch is halted.\n", file = .c00_log, append = TRUE); .c00_halt <- TRUE
  }
}
.st <- do.call(rbind, .c00_status); rownames(.st) <- NULL
utils::write.csv(.st, file.path(.c00_out, "c00_status.csv"), row.names = FALSE)

## controls summary
.cf <- list.files(.c00_out, pattern = "^c[0-9]+_controls\\.csv$", full.names = TRUE)
.cs <- if (length(.cf)) do.call(rbind, lapply(.cf, function(f) cbind(file = basename(f), utils::read.csv(f, stringsAsFactors = FALSE)))) else NULL
if (!is.null(.cs)) {
  utils::write.csv(.cs, file.path(.c00_out, "c00_controls_summary.csv"), row.names = FALSE)
  if (.c00_halt) cat("\nBATCH HALTED: the controls below are those of the scripts that ran before the halt; the control set is INCOMPLETE and nothing from this run is to be used.\n")
  cat(sprintf("\nControls over all scripts: %d PASS, %d DIFF, %d SKIPPED (a DIFF is reported; it does not stop the batch)\n",
              sum(.cs$status == "PASS"), sum(.cs$status == "DIFF"), sum(.cs$status == "SKIPPED")))
}
cat(sprintf("\nScripts: %d OK, %d FAILED, %d not run. Outputs: %s\n",
            sum(.st$status == "OK"), sum(.st$status == "FAILED"), sum(grepl("NOT RUN", .st$status)), "output/pooled_analysis/"))
rm(list = ls(all.names = TRUE, pattern = "^\\.c00_|^\\.f$|^\\.st$|^\\.cs$|^\\.cf$"))
