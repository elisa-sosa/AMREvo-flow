#!/usr/bin/env Rscript
# Explicit one-time restoration; plotting tasks never install packages.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || args[1] != "--project") stop("Usage: setup_reporting.R --project PATH")
project <- normalizePath(args[2], mustWork = TRUE)
Sys.setenv(RENV_PATHS_ROOT = file.path(project, "renv", "local"),
           RENV_PATHS_SANDBOX = file.path(project, "renv", "sandbox"),
           RENV_PATHS_LIBRARY = file.path(project, "renv", "library"))
bootstrap <- file.path(project, ".r-bootstrap")
dir.create(bootstrap, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(bootstrap, .libPaths()))
# This bootstrap pin is also recorded by the generated renv.lock.
if (!length(find.package("renv", quiet = TRUE)) || as.character(packageVersion("renv")) != "1.1.8") {
  install.packages("https://cran.r-project.org/src/contrib/Archive/renv/renv_1.1.8.tar.gz",
                   repos = NULL, type = "source", lib = bootstrap)
}
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (getRversion() < "4.4" || getRversion() >= "4.5") stop("Use an R 4.4.x module for this lockfile")
project_library <- renv::paths$library(project = project)
dir.create(project_library, recursive = TRUE, showWarnings = FALSE)
# Be explicit: setup can be launched from an R module that already has its own
# site library. Without `library`, renv may compare and restore that active
# library instead of materialising AMREvoFlow's isolated project library.
renv::restore(project = project,
              library = project_library,
              lockfile = file.path(project, "renv.lock"),
              prompt = FALSE)
source(file.path(project, "bin", "reporting_helpers.R"))
load_reporting_runtime(project)
cat("REPORTING_RENV_OK\n")
