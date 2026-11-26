# Definitions only: sourcing this file never starts an analysis or attaches packages.
rmd_path <- function(path, root) {
  if (!length(path) || !nzchar(path)) return(path)
  if (!grepl("^(/|[A-Za-z]:[/\\\\])", path)) path <- file.path(root, path)
  normalizePath(path, mustWork = FALSE)
}

step_definitions <- function() {
  stems <- c("ReadData", "DataClean", "ClusterFiltering", "cellAnnotation", "VDJgene",
    "CDR3stat", "CDR3betweenSamples", "CDR3pairedSankey", "Vd1vs2", "CDR3paired",
    "MSH2", "pySCENIC", "pySCENIC_visualization")
  data.frame(step = seq_along(stems), name = sprintf("%02d_%s", seq_along(stems), stems),
    figure_subdir = paste0(seq_along(stems), "_", stems), stringsAsFactors = FALSE)
}

make_context <- function(root, step, parameters) {
  definition <- step_definitions()[step, , drop = FALSE]
  run <- rmd_path(parameters$run_dir, root)
  list(root = normalizePath(root), step = step, name = definition$name,
    run_dir = run, rds_dir = file.path(run, "rds"), table_dir = file.path(run, "table"),
    figure_dir = file.path(run, "figures", definition$figure_subdir),
    report_dir = Sys.getenv("RMD_REPORT_DIR", root),
    required_inputs = parameters$required_inputs, checkpoint_outputs = parameters$checkpoint_outputs)
}

step_required_packages <- function(step) {
  switch(as.character(step),
    "1" = c("Seurat", "readxl", "tidyverse", "patchwork", "ggpubr", "gplots", "SoupX", "Matrix"),
    "10" = c("Seurat", "SeuratExtend", "clusterProfiler", "tidyverse", "gplots", "ggpubr", "patchwork", "RColorBrewer", "ggsci", "monocle3", "SeuratWrappers", "ComplexHeatmap", "circlize", "msigdbr", "grid"),
    "11" = c("Seurat", "SeuratExtend", "tidyverse", "ggpubr", "patchwork", "ComplexHeatmap", "circlize", "grid"),
    "13" = c("hdf5r", "Seurat", "Matrix", "dplyr", "tidyr", "readr", "ggplot2", "patchwork", "ComplexHeatmap", "circlize", "grid"),
    "2" = c("Seurat", "SeuratExtend", "scDblFinder", "readxl", "tidyverse", "patchwork", "ggpubr", "gplots"),
    "3" = c("Seurat", "SeuratExtend", "genekitr", "gplots", "tidyverse", "patchwork"),
    "4" = c("Seurat", "SeuratExtend", "genekitr", "gplots", "tidyverse", "patchwork"),
    "5" = c("Seurat", "SeuratExtend", "gplots", "tidyverse", "patchwork", "ggpubr"),
    "6" = c("Seurat", "SeuratExtend", "tidyverse", "ggseqlogo", "gplots", "ggpubr", "patchwork", "ggalluvial"),
    "7" = c("Seurat", "SeuratExtend", "tidyverse", "gplots", "ggpubr", "patchwork", "circlize", "ComplexHeatmap", "grid"),
    "8" = c("tidyverse", "ggpubr", "RColorBrewer", "ggalluvial"),
    "9" = c("Seurat", "SeuratExtend", "tidyverse", "ggpubr", "patchwork", "circlize", "ComplexHeatmap", "grid"),
    "12" = c("Seurat", "Matrix")
  )
}

load_step_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  suppressPackageStartupMessages(for (package in packages) library(package, character.only = TRUE))
}

validate_step_inputs <- function(context, parameters) {
  paths <- unlist(parameters$required_inputs, use.names = FALSE)
  absent <- paths[!file.exists(paths)]
  if (length(absent)) stop("Missing inputs for ", context$name, ":\n", paste(absent, collapse = "\n"),
    "\nRun the producing upstream step in this same run directory.", call. = FALSE)
  invisible(TRUE)
}

nonempty_files <- function(paths) {
  length(paths) > 0L && all(file.exists(paths) & !dir.exists(paths) & file.info(paths)$size > 0)
}

prepare_run_directories <- function(context) {
  for (path in c(context$run_dir, context$rds_dir, context$table_dir, context$figure_dir,
      file.path(context$run_dir, "reports"), file.path(context$run_dir, "logs"),
      file.path(context$run_dir, "soupx"))) dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

new_step_scope <- function(context, parameters) {
  scope <- list2env(parameters, parent = environment(new_step_scope))
  scope$context <- context
  scope$downstream_seed <- as.integer(parameters$seed)
  if (is.na(scope$downstream_seed) || scope$downstream_seed < 0) stop("seed must be a nonnegative integer")
  scope$rds_dir <- context$rds_dir
  scope$table_dir <- context$table_dir
  scope$figure_dir <- context$figure_dir
  scope$soupx_dir <- file.path(context$run_dir, "soupx")
  # Shared utilities plus the selected step's helpers; definitions only.
  sys.source(file.path(context$root, "lib", "settings", "tcr_feature_policy_v1.R"), envir = scope)
  directories <- c(file.path(context$root, "lib", "utils"),
    file.path(context$root, "lib", "steps", context$name))
  for (directory in directories) {
    for (path in sort(list.files(directory, "\\.R$", full.names = TRUE))) sys.source(path, envir = scope)
  }
  if (!is.null(parameters$hallmark_gene_sets)) scope$hall50 <- list(human = parameters$hallmark_gene_sets)
  if (!is.null(parameters$cell_cycle_features)) scope$cc.genes <- parameters$cell_cycle_features
  if (!identical(scope$tcr_feature_policy$version, parameters$tcr_policy_version)) stop("Unsupported TCR policy version")
  scope$publication_font_size <- parameters$publication_font_size
  scope$publication_title_size <- parameters$publication_title_size
  # Function closures share this scope, populated only from explicit parameters/context.
  scope$default_save_plot <- scope$save_plot
  scope$default_save_heatmap <- scope$save_heatmap
  scope$save_plot <- function(plot, filename, width, height, ..., overwrite = parameters$redraw_figures) {
    override <- parameters$figure_overrides[[filename]]
    if (!is.null(override$width)) width <- override$width
    if (!is.null(override$height)) height <- override$height
    scope$default_save_plot(plot, filename, width, height, ..., overwrite = overwrite)
  }
  scope$save_heatmap <- function(heatmap, filename, width, height, ..., overwrite = parameters$redraw_figures) {
    override <- parameters$figure_overrides[[filename]]
    if (!is.null(override$width)) width <- override$width
    if (!is.null(override$height)) height <- override$height
    scope$default_save_heatmap(heatmap, filename, width, height, ..., overwrite = overwrite)
  }
  # Existing tables/markers are checkpoints; rebuild_data explicitly permits regeneration.
  scope$read_rds_checked <- function(path, label) {
    if (!nonempty_files(path)) stop("Missing or empty ", label, ": ", path)
    readRDS(path)
  }
  scope
}

run_analysis_stage <- function(scope, expression, label) {
  message("[", scope$context$name, "] ", label)
  tryCatch(eval(expression, envir = scope), error = function(error) {
    stop(scope$context$name, " / ", label, ": ", conditionMessage(error), call. = FALSE)
  })
  invisible(NULL)
}

collect_step_result <- function(context, parameters, reused = FALSE) {
  parameter_paths <- unlist(parameters[vapply(parameters, function(value) is.character(value) && length(value) == 1L, logical(1))], use.names = FALSE)
  tables <- unique(c(parameter_paths[grepl("\\.csv$", parameter_paths)],
    list.files(context$table_dir, paste0("^", context$step, "_.*\\.csv$"), full.names = TRUE),
    list.files(context$table_dir, "^filtering_stats_by_sample\\.csv$", full.names = TRUE)))
  if (!is.null(parameters$config$table_dir)) {
    tables <- unique(c(tables, list.files(parameters$config$table_dir, "\\.csv$", full.names = TRUE)))
  }
  list(step = context$name, reused = reused, run_dir = context$run_dir,
    tables = tables[file.exists(tables)],
    figures = list.files(context$figure_dir, "\\.(png|pdf|svg)$", full.names = TRUE),
    checkpoints = unlist(parameters$checkpoint_outputs)[file.exists(unlist(parameters$checkpoint_outputs))])
}

execute_step <- function(context, parameters, module, packages, analysis, cached_analysis = NULL) {
  if (!isTRUE(parameters$execute_analysis)) return(collect_step_result(context, parameters, reused = TRUE))
  complete <- nonempty_files(unlist(parameters$checkpoint_outputs))
  if (complete && !parameters$rebuild_data && !parameters$redraw_figures && !isTRUE(parameters$rebuild_markers)) {
    return(collect_step_result(context, parameters, reused = TRUE))
  }
  validate_step_inputs(context, parameters)
  load_step_packages(packages)
  prepare_run_directories(context)
  old_options <- options(tibble.width = Inf, print.width = Inf, max.print = 200, spe = "human")
  on.exit(options(old_options), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(parameters$seed)
  scope <- new_step_scope(context, parameters)
  eval(module, envir = scope)
  if (complete && !parameters$rebuild_data && !is.null(cached_analysis)) {
    run_analysis_stage(scope, cached_analysis, "Redraw from saved checkpoints")
    return(collect_step_result(context, parameters, reused = TRUE))
  }
  run_analysis_stage(scope, analysis, "Analysis and figure exports")
  collect_step_result(context, parameters, reused = complete && !parameters$rebuild_data)
}

relative_report_path <- function(path, report_dir) {
  target <- strsplit(normalizePath(path, mustWork = FALSE), "/", fixed = TRUE)[[1]]
  origin <- strsplit(normalizePath(report_dir, mustWork = FALSE), "/", fixed = TRUE)[[1]]
  shared <- 0L
  while (shared < min(length(target), length(origin)) && target[shared + 1L] == origin[shared + 1L]) shared <- shared + 1L
  paste(c(rep("..", length(origin) - shared), target[seq_along(target) > shared]), collapse = "/")
}

display_step_tables <- function(result, max_rows = 30L) {
  for (path in result$tables) {
    cat("\n### ", basename(path), "\n\n", sep = "")
    data <- read.csv(path, stringsAsFactors = FALSE, nrows = max_rows)
    print(knitr::kable(data))
    cat("\nPreview: up to ", max_rows, " rows. Download the CSV for all records.\n\n", sep = "")
  }
  if (!length(result$tables)) cat("No CSV tables were produced by this step.\n")
}

display_step_parameters <- function(parameters) {
  text <- paste(capture.output(dput(parameters)), collapse = "\n")
  cat("<details><summary>Effective parameter values</summary><pre>",
    htmltools::htmlEscape(text), "</pre></details>\n", sep = "")
}

display_step_figures <- function(result, report_dir) {
  paths <- result$figures[grepl("\\.png$", result$figures)]
  for (path in paths) {
    source <- utils::URLencode(relative_report_path(path, report_dir))
    title <- tools::file_path_sans_ext(basename(path))
    cat("\n### ", title, "\n\n<img src=\"", source,
      "\" alt=\"", title, "\" style=\"max-width:100%;height:auto\">\n\n", sep = "")
    for (extension in c("pdf", "svg")) {
      vector <- sub("\\.png$", paste0(".", extension), path)
      if (file.exists(vector)) cat("[", toupper(extension), "](", utils::URLencode(relative_report_path(vector, report_dir)), ") ", sep = "")
    }
    cat("\n\n")
  }
  if (!length(paths)) cat("No exported PNG figures are available for this step.\n")
}

display_step_outputs <- function(result, report_dir) {
  for (path in unique(c(result$tables, result$checkpoints))) {
    cat("- [", basename(path), "](", utils::URLencode(relative_report_path(path, report_dir)), ")\n", sep = "")
  }
}

read_rmd_parameters <- function(input, root, run_override = "") {
  lines <- readLines(input, warn = FALSE)
  start <- grep("^```\\{r parameters[,}]", lines)[1]
  if (is.na(start)) stop("Missing named parameters chunk in ", input)
  end <- which(seq_along(lines) > start & lines == "```")[1]
  scope <- new.env(parent = environment(read_rmd_parameters))
  scope$architecture_root <- root
  previous <- Sys.getenv("RMD_RUN_DIR", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("RMD_RUN_DIR") else Sys.setenv(RMD_RUN_DIR = previous), add = TRUE)
  if (nzchar(run_override)) Sys.setenv(RMD_RUN_DIR = run_override)
  eval(parse(text = lines[(start + 1L):(end - 1L)]), scope)
  scope$step_params
}
