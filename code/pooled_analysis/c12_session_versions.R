## =============================================================================
## c12_session_versions.R  --  pooled-analysis batch, step 12
##
##
## PURPOSE  Print the software versions that the Supplement states (R, platform, metafor, readxl, jsonlite,
##          dosresmeta if installed, here; brms, cmdstanr, rstan, posterior, loo and Quarto are listed for
##          completeness although no Bayesian model is fitted in this batch). Nothing is analysed.
## OUTPUTS  out/c12_console.txt, c12_versions.csv, c12_sessionInfo.txt
## =============================================================================

source(file.path(Sys.getenv("AFB_ROOT", unset = getwd()), "code", "pooled_analysis", "c_common.R"))
c_begin("c12", "c12_session_versions.R", keys = c("router", "reml"))

ver <- function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else "not installed"
cmdstan <- tryCatch(if (requireNamespace("cmdstanr", quietly = TRUE)) as.character(cmdstanr::cmdstan_version()) else "cmdstanr not installed",
                    error = function(e) paste("cmdstan_version() failed:", conditionMessage(e)))
quarto_v <- tryCatch({
  if (requireNamespace("quarto", quietly = TRUE)) as.character(quarto::quarto_version()) else {
    out <- suppressWarnings(system2("quarto", "--version", stdout = TRUE, stderr = TRUE)); paste(out, collapse = " ") }
}, error = function(e) paste("quarto not found:", conditionMessage(e)))
v <- data.frame(component = c("R", "platform", "metafor", "readxl", "jsonlite", "dosresmeta", "here", "brms", "cmdstanr", "CmdStan", "posterior", "loo", "rstan", "Quarto"),
                version = c(R.version.string, R.version$platform, ver("metafor"), ver("readxl"), ver("jsonlite"), ver("dosresmeta"), ver("here"),
                            ver("brms"), ver("cmdstanr"), cmdstan, ver("posterior"), ver("loo"), ver("rstan"), quarto_v), stringsAsFactors = FALSE)
c_write(v, "c12_versions.csv"); print(v)

c_end("c12")
