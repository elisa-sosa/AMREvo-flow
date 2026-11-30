# Shared reporting runtime and figure helpers. No installation occurs here.

reporting_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  result <- list()
  while (length(args)) {
    key <- sub("^--", "", args[1])
    if (args[1] == "--use-system-library") {
      result[[key]] <- TRUE
      args <- args[-1]
    } else {
      if (!startsWith(args[1], "--") || length(args) < 2) stop("Expected --option value")
      result[[key]] <- args[2]
      args <- args[-c(1, 2)]
    }
  }
  result
}

required_arg <- function(args, name) {
  value <- args[[name]]
  if (is.null(value) || !nzchar(value)) stop("Missing --", name)
  value
}

load_reporting_runtime <- function(project, use_system_library = FALSE) {
  project <- normalizePath(project, mustWork = TRUE)
  original_wd <- getwd()
  on.exit(setwd(original_wd))
  # Keep cache/sandbox locks within this workflow, independent of other renv
  # projects or concurrent exploratory sessions using the user's home cache.
  Sys.setenv(RENV_PATHS_ROOT = file.path(project, "renv", "local"),
             RENV_PATHS_SANDBOX = file.path(project, "renv", "sandbox"),
             RENV_PATHS_LIBRARY = file.path(project, "renv", "library"))
  bootstrap <- file.path(project, ".r-bootstrap")
  if (dir.exists(bootstrap)) .libPaths(c(bootstrap, .libPaths()))
  if (!requireNamespace("renv", quietly = TRUE)) {
    stop("Run Rscript --vanilla bin/setup_reporting.R --project <AMREvoFlow> once first")
  }
  lock <- renv::lockfile_read(file.path(project, "renv.lock"))
  expected_minor <- paste(strsplit(lock$R$Version, ".", fixed = TRUE)[[1]][1:2], collapse = ".")
  observed_minor <- paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = ".")
  if (observed_minor != expected_minor) stop("Reporting requires R ", expected_minor, ".x; got ", getRversion())
  if (!use_system_library) {
    if (!dir.exists(renv::paths$library(project = project))) {
      stop("Reporting project library is missing; run bin/setup_reporting.R first")
    }
    renv::load(project = project, quiet = TRUE)
  }
  problems <- character()
  for (package in names(lock$Packages)) {
    expected <- lock$Packages[[package]]$Version
    if (!requireNamespace(package, quietly = TRUE)) {
      problems <- c(problems, paste(package, "is missing"))
    } else if (utils::packageVersion(package) != package_version(expected)) {
      problems <- c(problems, paste(package, "must be", expected, "but is", utils::packageVersion(package)))
    }
  }
  if (length(problems)) stop(paste(c("Restore the reporting renv.lock before running:", problems), collapse = "\n"))
  if (Sys.info()[["sysname"]] != "Darwin" && !capabilities("cairo")) stop("This R runtime lacks Cairo PNG support")
  if (as.character(getRversion()) != lock$R$Version) {
    warning("R patch differs from the lockfile (", getRversion(), " vs ", lock$R$Version,
            "); actual R and system versions are recorded in sessionInfo()")
  }
  invisible(lock)
}

record_reporting_session <- function(path, project) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    paste("AMREvoFlow reporting lock MD5:", tools::md5sum(file.path(project, "renv.lock"))),
    capture.output(sessionInfo())
  ), path)
}

save_reporting_png <- function(plot, path, width = 11, height = 6) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  open_reporting_png(path, width, height)
  on.exit(grDevices::dev.off())
  print(plot)
}

open_reporting_png <- function(path, width, height) {
  backend <- if (Sys.info()[["sysname"]] == "Darwin") "quartz" else "cairo"
  before <- grDevices::dev.cur()
  grDevices::png(path, width = width, height = height, units = "in", res = 180, type = backend)
  if (grDevices::dev.cur() == before) stop("Could not open the PNG device: ", backend)
}

empty_plot <- function(title, message = "No eligible data") {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = message) +
    ggplot2::theme_void() + ggplot2::labs(title = title)
}

reporting_palette <- function() {
  # AMREvo Data/01_data/AMREvo_colours.csv: full/light project palette.
  c("#4E79A7", "#F28E2B", "#59A14F", "#B6992D", "#499894", "#E15759",
    "#79706E", "#D37295", "#B07AA1", "#9D7660", "#A0CBE8", "#FFBE7D",
    "#8CD17D", "#EDC948", "#86BCB6", "#FF9D9A", "#BAB0AC", "#FABFD2", "#D4A6C8", "#D7B5A6")
}

st_colours <- function(levels) {
  established <- c(ST10 = "#59A14F", ST45 = "#B07AA1", ST58 = "#EDC948",
                   ST90 = "#9D7660", ST424 = "#E15759", ST11188 = "#4E79A7")
  remaining <- setdiff(levels, names(established))
  available <- setdiff(reporting_palette(), unname(established))
  if (length(remaining) > length(available)) {
    # Deterministic extension for larger cohorts; never silently recycle colours.
    available <- c(available, grDevices::hcl.colors(length(remaining), "Dark 3"))
  }
  c(established, stats::setNames(available[seq_along(remaining)], remaining))[levels]
}
