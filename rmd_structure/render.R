#!/usr/bin/env Rscript
# Render steps in isolated R processes; all scientific settings live in the Rmds.
arguments <- commandArgs(trailingOnly = TRUE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
architecture_root <- dirname(normalizePath(script_path, mustWork = TRUE))
source(file.path(architecture_root, "lib", "bootstrap.R"))

help <- function() cat(paste(
  "Usage: Rscript rmd_structure/render.R [--step NUMBER | --all] [options]",
  "  --run-dir DIR        Run directory, relative to rmd_structure/ or absolute",
  "  --include-pyscenic   Append optional steps 12 and 13 to --all",
  "  --check              Parse chunks and check dependencies/inputs without running analysis",
  "  --input FILE         Render one custom Rmd instead of a numbered step",
  "  --help               Show this help",
  "Edit each Rmd's parameters chunk to change thresholds, genes, or plotting settings.",
  sep = "\n"), "\n")

if (length(arguments) && arguments[[1]] == "--worker") {
  if (!requireNamespace("rmarkdown", quietly = TRUE) || !rmarkdown::pandoc_available()) {
    stop("Rendering requires rmarkdown and Pandoc. Install Pandoc or set RSTUDIO_PANDOC to its directory.")
  }
  input <- normalizePath(arguments[[2]])
  run_dir <- arguments[[3]]
  report_dir <- arguments[[4]]
  Sys.setenv(RMD_RUN_DIR = run_dir, RMD_REPORT_DIR = report_dir)
  rmarkdown::render(input, output_dir = report_dir,
    output_file = paste0(tools::file_path_sans_ext(basename(input)), ".html"),
    knit_root_dir = architecture_root, envir = new.env(parent = globalenv()), quiet = FALSE)
  quit(status = 0L)
}

step <- ""
all_steps <- FALSE
include_pyscenic <- FALSE
check_only <- FALSE
run_dir <- ""
input <- ""
i <- 1L
while (i <= length(arguments)) {
  flag <- arguments[[i]]
  if (flag %in% c("--help", "-h")) { help(); quit(status = 0L) }
  if (flag %in% c("--step", "--run-dir", "--input")) {
    if (i == length(arguments)) stop("Missing value for ", flag)
    value <- arguments[[i + 1L]]
    if (flag == "--step") step <- value
    if (flag == "--run-dir") run_dir <- value
    if (flag == "--input") input <- value
    i <- i + 2L
  } else {
    if (flag == "--all") all_steps <- TRUE
    else if (flag == "--include-pyscenic") include_pyscenic <- TRUE
    else if (flag == "--check") check_only <- TRUE
    else stop("Unknown option: ", flag)
    i <- i + 1L
  }
}
if (sum(c(all_steps, nzchar(step), nzchar(input))) != 1L) stop("Select exactly one of --all, --step, or --input")
definitions <- step_definitions()
if (all_steps) {
  selected <- if (include_pyscenic) seq_len(13L) else seq_len(11L)
} else if (nzchar(step)) {
  number <- suppressWarnings(as.integer(sub("_.*$", "", basename(step))))
  if (is.na(number) || !number %in% definitions$step) stop("Unknown step: ", step)
  selected <- number
} else selected <- integer()
inputs <- if (nzchar(input)) rmd_path(input, architecture_root) else file.path(architecture_root, paste0(definitions$name[selected], ".Rmd"))
if (any(!file.exists(inputs))) stop("Missing Rmd: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
if (!requireNamespace("rmarkdown", quietly = TRUE) || !requireNamespace("knitr", quietly = TRUE)) stop("Install rmarkdown and knitr first")
if (check_only) {
  issues <- character()
  produced_by_earlier_steps <- character()
  for (path in inputs) {
    extracted <- knitr::purl(path, output = tempfile(fileext = ".R"), quiet = TRUE)
    parse(extracted)
    parameters <- read_rmd_parameters(path, architecture_root, run_dir)
    number <- suppressWarnings(as.integer(sub("_.*$", "", basename(path))))
    required_packages <- step_required_packages(number)
    missing_packages <- setdiff(required_packages, rownames(installed.packages()))
    if (length(missing_packages)) issues <- c(issues, paste(basename(path), "missing package:", missing_packages))
    required <- unlist(parameters$required_inputs)
    missing <- required[!file.exists(required) & !required %in% produced_by_earlier_steps]
    if (length(missing)) issues <- c(issues, paste(basename(path), "missing input:", missing))
    cat("Parsed ", basename(path), "\n", sep = "")
    produced_by_earlier_steps <- unique(c(produced_by_earlier_steps, unlist(parameters$checkpoint_outputs)))
  }
  if (!rmarkdown::pandoc_available()) issues <- c(issues, "Pandoc is unavailable: install it or set RSTUDIO_PANDOC")
  if (length(issues)) stop(paste(issues, collapse = "\n"), call. = FALSE)
  quit(status = 0L)
}
# Check before starting any expensive analysis; rendering must not fail only at the end.
if (!rmarkdown::pandoc_available()) stop("Pandoc is unavailable. Install it or set RSTUDIO_PANDOC before rendering.")
if (!nzchar(run_dir)) run_dir <- file.path("runs", paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_pid", Sys.getpid()))
run_dir <- rmd_path(run_dir, architecture_root)
report_dir <- file.path(run_dir, "reports")
log_dir <- file.path(run_dir, "logs")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
summary <- data.frame(step = character(), status = character(), log_file = character())
for (path in inputs) {
  name <- tools::file_path_sans_ext(basename(path))
  log_file <- file.path(log_dir, paste0(name, ".log"))
  message("Rendering ", name, "; log: ", log_file)
  status <- system2(file.path(R.home("bin"), "Rscript"),
    shQuote(c(script_path, "--worker", path, run_dir, report_dir)), stdout = log_file, stderr = log_file)
  summary <- rbind(summary, data.frame(step = name, status = if (status == 0L) "SUCCESS" else "FAILED", log_file = log_file))
  write.table(summary, file.path(run_dir, "run_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  if (status != 0L) stop("Step failed: ", name, ". See ", log_file, call. = FALSE)
}
message("Reports: ", report_dir)
