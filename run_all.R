## Runs every script of the pooled analysis. Start R in the folder that holds this file
## (or open AF-Burden.Rproj in RStudio) and run:   source("run_all.R")
## Results are written to output/pooled_analysis/ . See README.md.
if (!file.exists(file.path("code", "pooled_analysis", "c00_run_all.R")))
  stop("Run this from the folder that holds run_all.R (current folder: ", getwd(), ").", call. = FALSE)
source(file.path("code", "pooled_analysis", "c00_run_all.R"))
