#!/usr/bin/env Rscript
# Generate stage-1/2/3 removal tables and figures using CSVs only; no Seurat/RNA load.
# Usage: Rscript scripts/plot_filtering_audits.R /path/to/downstream_run
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/plot_filtering_audits.R RUN_DIR", call. = FALSE)
run_dir <- normalizePath(args[[1L]], mustWork = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)[1L]
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
repo_dir <- dirname(dirname(script_path))
downstream_lib_dir <- file.path(repo_dir, "code", "downstream", "lib")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_utils(downstream_lib_dir, envir = environment())
table_dir <- file.path(run_dir, "table")
steps <- c("1_ReadData", "2_DataClean", "3_ClusterFiltering")
found <- FALSE
for (step in steps) {
  path <- file.path(table_dir, paste0(step, "_filter_stats_by_sample.csv"))
  if (!file.exists(path)) {
    message("[SKIP] No stage statistics: ", path)
    next
  }
  found <- TRUE
  figure_dir <- file.path(run_dir, "figures", step)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  write_filter_stats(read.csv(path, stringsAsFactors = FALSE), path, save_plot = save_plot)
  message("[SAVED] Filtering audits: ", figure_dir)
}
if (!found) stop("No step-1/2/3 filtering CSVs found under ", table_dir, call. = FALSE)
