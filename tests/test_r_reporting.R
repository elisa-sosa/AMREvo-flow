# Numerical/data semantics and end-to-end PNG checks, using synthetic data.
args <- commandArgs(trailingOnly = TRUE)
project <- normalizePath(args[1], mustWork = TRUE)
source(file.path(project, "bin", "reporting_helpers.R"))
load_reporting_runtime(project, use_system_library = TRUE)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
source(file.path(project, "bin", "cohort_plots.R"))
rows <- read.delim(file.path(project, "samples", "reporting_status.example.tsv"), colClasses = "character",
                   check.names = FALSE, na.strings = character())
thresholds <- list(ont_bases = 5e6, ont_n50 = 1000, ont_q = 9, min_completeness = 95,
                   pass_completeness = 99, pass_contamination = 1, max_contamination = 5)
figures <- cohort_figures(rows, thresholds)
stopifnot(length(figures) == 9, attr(figures, "patients") == 3)
st_plot <- ggplot_build(figures$figure7_longitudinal_st_composition)
stopifnot(sum(st_plot$data[[2]]$ymax - st_plot$data[[2]]$ymin) == 2)
stopifnot(min(st_plot$data[[1]]$xmin) == -1.45)
stopifnot(sum(ggplot_build(figures$figure6_hybrid_st_frequencies)$data[[1]]$y) == 2)

# Pending/no-read cohorts still get all nine PNGs.
pending <- rows
pending$species <- pending$sequence_type <- pending$assembly_qc <- ""
pending_figures <- cohort_figures(pending, thresholds)
empty_figures <- cohort_figures(rows[FALSE, ], thresholds)
stopifnot(length(pending_figures) == 9, length(empty_figures) == 9)

# First ten by sample_id, preserved numeric ordering, one row per patient,
# and failed unapproved assembly QC never contributes an ST.
many <- rows[rep(1, 12), ]
many$sample_id <- sprintf("SYNTHETIC-%02d", seq_len(12))
many$sequence_type <- rep(c("10", "69"), 6)
many_figures <- cohort_figures(many, thresholds)
segments <- ggplot_build(many_figures$figure7_longitudinal_st_composition)$data[[2]]
stopifnot(sum(segments$ymax - segments$ymin) == 10)
stopifnot(sum(ggplot_build(many_figures$figure6_hybrid_st_frequencies)$data[[1]]$y) == 12)
failed <- rows[1, ]
failed$assembly_qc <- "FAIL"
failed_figures <- cohort_figures(failed, thresholds)
stopifnot(ggplot_build(failed_figures$figure6_hybrid_st_frequencies)$data[[1]]$label == "No eligible data")
failed$assembly_qc_override <- "true"
overridden_figures <- cohort_figures(failed, thresholds)
stopifnot(sum(ggplot_build(overridden_figures$figure6_hybrid_st_frequencies)$data[[1]]$y) == 1)

scaled <- rows[rep(1, 1733), ]
scaled$sample_id <- sprintf("SYNTHETIC-%04d", seq_len(1733))
scaled$patient_id <- sprintf("SYNTHETIC-P%02d", (seq_len(1733) - 1) %% 25 + 1)
scaled$timepoint <- as.character((seq_len(1733) - 1) %% 28 - 1)
scaled_figures <- cohort_figures(scaled, thresholds)
stopifnot(attr(scaled_figures, "patients") == 25)
test_dir <- tempfile("amrevo-r-figures-")
dir.create(test_dir)
for (name in names(figures)) {
  path <- file.path(test_dir, paste0(name, ".png"))
  save_reporting_png(figures[[name]], path, 12, 7)
  con <- file(path, "rb")
  signature <- readBin(con, "raw", n = 8)
  close(con)
  stopifnot(identical(as.integer(signature), c(137L, 80L, 78L, 71L, 13L, 10L, 26L, 10L)))
}
save_reporting_png(scaled_figures$figure7_longitudinal_st_composition,
                   file.path(test_dir, "scaled_figure7.png"), 14, 24)
cat("R_REPORTING_TESTS_OK\n", test_dir, "\n")
