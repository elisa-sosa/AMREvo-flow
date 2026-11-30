#!/usr/bin/env Rscript
# Render cohort figures from the canonical status table, without changing QC.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
script <- gsub("~+~", " ", script, fixed = TRUE)
source(file.path(dirname(normalizePath(script)), "reporting_helpers.R"))
args <- reporting_args()
project <- required_arg(args, "project")
load_reporting_runtime(project, isTRUE(args[["use-system-library"]]))
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

source(file.path(dirname(normalizePath(script)), "cohort_plots.R"))

status <- read.delim(required_arg(args, "status"), colClasses = "character", check.names = FALSE,
                     quote = "\"", comment.char = "", na.strings = character())
threshold <- function(key, default) as.numeric(args[[key]] %||% default)
`%||%` <- function(x, y) if (is.null(x)) y else x
figures <- cohort_figures(status, list(
  ont_bases = threshold("ont-min-bases", 5000000), ont_n50 = threshold("ont-min-n50", 1000),
  ont_q = threshold("ont-min-mean-q", 9), min_completeness = threshold("assembly-min-completeness", 95),
  pass_completeness = threshold("assembly-pass-completeness", 99),
  pass_contamination = threshold("assembly-pass-contamination", 1),
  max_contamination = threshold("assembly-max-contamination", 5)))
outdir <- required_arg(args, "output-dir")
for (name in names(figures)) {
  height <- if (name == "figure7_longitudinal_st_composition") max(4.5, 2 + attr(figures, "patients") * .85) else if (name == "qc_distributions_failures") 9 else 6
  width <- if (name == "figure7_longitudinal_st_composition") max(12, attr(figures, "timepoints") * .45) else if (name == "qc_distributions_failures") 16 else 11
  save_reporting_png(figures[[name]], file.path(outdir, paste0(name, ".png")), width, height)
}
record_reporting_session(required_arg(args, "session-output"), project)
if (!is.null(args$versions)) {
  versions <- read.delim(args$versions, colClasses = "character", check.names = FALSE, na.strings = character())
  versions <- versions[versions$source != "R_reporting", , drop = FALSE]
  packages <- c("renv", "ggplot2", "dplyr", "tidyr", "patchwork", "ape")
  runtime <- data.frame(sample_id = "COHORT", material = "cohort", source = "R_reporting",
                        tool_or_key = c("R", packages),
                        version_or_value = c(as.character(getRversion()), vapply(packages, function(p) as.character(packageVersion(p)), "")))
  write.table(rbind(versions, runtime), required_arg(args, "versions-output"), sep = "\t", quote = TRUE, row.names = FALSE)
}
cat("COHORT_PNGS_OK\n")
