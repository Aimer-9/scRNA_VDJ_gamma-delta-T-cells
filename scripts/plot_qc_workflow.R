#!/usr/bin/env Rscript
# Draw only cell-removal stages; no single-cell data or external packages required.
# Supply --run-dir or --stats-csv for actual removed/retained counts; otherwise draw a marked template.
# Usage examples (run from the repository root):
#   Rscript scripts/plot_qc_workflow.R
#   Rscript scripts/plot_qc_workflow.R --run-dir downstream_runs/YOUR_RUN
#   Rscript scripts/plot_qc_workflow.R --stats-csv /path/to/filtering_stage_summary.csv
#   Rscript scripts/plot_qc_workflow.R --run-dir downstream_runs/YOUR_RUN --output-dir figures/qc_workflow
#   Rscript scripts/plot_qc_workflow.R --help
#
# Editable defaults. Keep only one count source non-NULL. CLI input options
# override these count-source defaults; --output-dir overrides default_output_dir.
# NULL count sources produce a clearly marked template without invented counts.
# Example: default_run_dir <- "downstream_runs/YOUR_RUN"
default_run_dir <- NULL
default_stats_csv <- NULL
default_output_dir <- NULL
# NULL output: RUN_DIR/figures/qc_workflow when using --run-dir;
# otherwise REPOSITORY/figures/qc_workflow. Paths may be absolute or relative.
# Fixed export defaults: A4 portrait (8.27 x 11.69 in), Arial, >=12 pt,
# 300 dpi PNG, plus PDF, SVG and CSV; stem: qc_steps_workflow.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage:",
  "  Rscript scripts/plot_qc_workflow.R [--run-dir DIR | --stats-csv CSV] [--output-dir DIR]",
  "",
  "Options:",
  "  --run-dir DIR     Read DIR/table/filtering_stage_summary.csv; falls back to",
  "                    DIR/table/filtering_stats_by_sample.csv.",
  "  --stats-csv CSV   Read a combined stage-summary or sample-by-stage audit CSV.",
  "                    Cannot be combined with --run-dir.",
  "  --output-dir DIR  Choose the destination for PDF, SVG, PNG and CSV.",
  "  --help, -h        Print this help without generating figures.",
  "",
  "Defaults (editable near the top of this script):",
  paste0("  default_run_dir:    ", if (is.null(default_run_dir)) "NULL" else default_run_dir),
  paste0("  default_stats_csv:  ", if (is.null(default_stats_csv)) "NULL" else default_stats_csv),
  paste0("  default_output_dir: ", if (is.null(default_output_dir)) "NULL (automatic)" else default_output_dir),
  "  No count source: marked template; cell counts are never estimated.",
  "  Automatic output: RUN_DIR/figures/qc_workflow with --run-dir; otherwise",
  "                    REPOSITORY/figures/qc_workflow (including --stats-csv).",
  "  Files: qc_steps_workflow.pdf, .svg, .png and .csv.",
  "  Page: A4 portrait; font: Arial, >=12 pt; PNG resolution: 300 dpi.",
  "  Rechecks that remove zero cells are omitted.",
  "  Retained % uses original GEX cells; removed % uses each stage's input.",
  "",
  "Examples:",
  "  Rscript scripts/plot_qc_workflow.R",
  "  Rscript scripts/plot_qc_workflow.R --run-dir downstream_runs/YOUR_RUN",
  "  Rscript scripts/plot_qc_workflow.R --stats-csv /path/to/filtering_stage_summary.csv --output-dir figures/qc_workflow",
  sep = "\n")
if (any(args %in% c("--help", "-h"))) { cat(usage, "\n"); quit(status = 0) }
output_dir <- NULL; run_dir <- NULL; stats_csv <- NULL
while (length(args)) {
  if (length(args) < 2L || !args[1] %in% c("--output-dir", "--run-dir", "--stats-csv")) stop(usage, call. = FALSE)
  if (args[1] == "--output-dir") output_dir <- args[2]
  if (args[1] == "--run-dir") run_dir <- normalizePath(args[2], mustWork = TRUE)
  if (args[1] == "--stats-csv") stats_csv <- normalizePath(args[2], mustWork = TRUE)
  args <- args[-c(1,2)]
}
# A supplied CLI count source takes precedence over either configured default.
if (is.null(run_dir) && is.null(stats_csv)) {
  run_dir <- default_run_dir
  stats_csv <- default_stats_csv
}
if (!is.null(run_dir) && !is.null(stats_csv))
  stop("Set only one count source: --run-dir or --stats-csv (including editable defaults).", call. = FALSE)
if (!is.null(run_dir)) run_dir <- normalizePath(run_dir, mustWork = TRUE)
if (!is.null(stats_csv)) stats_csv <- normalizePath(stats_csv, mustWork = TRUE)
if (is.null(output_dir)) output_dir <- default_output_dir

script_arg <- grep("^--file=", commandArgs(), value = TRUE)[1]
repo_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)))
lib_dir <- file.path(repo_dir, "code", "downstream", "lib", "utils")
for (name in c("read_qc_workflow_setting", "read_qc_workflow_counts", "qc_workflow_stages", "plot_qc_workflow", "save_qc_workflow"))
  sys.source(file.path(lib_dir, paste0(name, ".R")), envir = environment())
if (is.null(output_dir)) output_dir <- file.path(if (is.null(run_dir)) repo_dir else run_dir, "figures", "qc_workflow")
if (requireNamespace("systemfonts", quietly = TRUE) && !"Arial" %in% systemfonts::system_fonts()$family)
  message("[FONT] Arial is not installed; the renderer may substitute another font.")
stages <- qc_workflow_stages(repo_dir, run_dir, stats_csv)
if (!all(stages$counts_available)) message("[TEMPLATE] No observed counts supplied; numbers are not estimated.")
save_qc_workflow(stages, output_dir)
