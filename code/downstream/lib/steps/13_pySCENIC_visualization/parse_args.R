# Parse command-line options without requiring an additional CLI package.
# Paths are interpreted relative to project_dir after parsing.
parse_args <- function(args) {
  config <- pyscenic_defaults

  i <- 1L
  while (i <= length(args)) {
    flag <- args[[i]]
    if (flag %in% c("-h", "--help")) {
      cat(
        "Usage: Rscript code/downstream/13_pySCENIC_visualization.R [OPTIONS]\n\n",
        "  --project-dir DIR\n",
        "  --auc-loom PATH\n",
        "  --regulons-csv PATH\n",
        "  --adj-tsv PATH\n",
        "  --seurat-rds PATH\n",
        "  --assay NAME\n",
        "  --expr-layer NAME\n",
        "  --group-by COLUMN\n",
        "  --reduction NAME\n",
        "  --n-top-regulons INT\n",
        "  --sox4-top-targets INT\n",
        "  --figure-dir DIR\n",
        "  --table-dir DIR\n",
        "  --result-rds PATH\n",
        "  --overwrite\n",
        "  --overwrite-plots\n",
        sep = ""
      )
      quit(status = 0)
    }
    if (flag == "--overwrite") {
      config$overwrite <- TRUE
      config$overwrite_plots <- TRUE
      i <- i + 1L
      next
    }
    if (flag == "--overwrite-plots") {
      config$overwrite_plots <- TRUE
      i <- i + 1L
      next
    }
    if (i == length(args)) {
      stop("Missing value for ", flag, call. = FALSE)
    }
    value <- args[[i + 1L]]
    key <- switch(flag,
      "--project-dir" = "project_dir",
      "--auc-loom" = "auc_loom",
      "--regulons-csv" = "regulons_csv",
      "--adj-tsv" = "adj_tsv",
      "--seurat-rds" = "seurat_rds",
      "--assay" = "assay",
      "--expr-layer" = "expr_layer",
      "--group-by" = "group_by",
      "--reduction" = "reduction",
      "--n-top-regulons" = "n_top_regulons",
      "--sox4-top-targets" = "sox4_top_targets",
      "--figure-dir" = "figure_dir",
      "--table-dir" = "table_dir",
      "--result-rds" = "result_rds",
      stop("Unknown argument: ", flag, call. = FALSE)
    )
    config[[key]] <- value
    i <- i + 2L
  }

  config$n_top_regulons <- as.integer(config$n_top_regulons)
  config$sox4_top_targets <- as.integer(config$sox4_top_targets)
  if (is.na(config$n_top_regulons) || config$n_top_regulons < 1L) {
    stop("--n-top-regulons must be a positive integer.", call. = FALSE)
  }
  if (is.na(config$sox4_top_targets) || config$sox4_top_targets < 1L) {
    stop("--sox4-top-targets must be a positive integer.", call. = FALSE)
  }
  config$project_dir <- normalizePath(config$project_dir, mustWork = FALSE)
  for (path_key in c("auc_loom", "regulons_csv", "adj_tsv", "seurat_rds", "figure_dir", "table_dir", "result_rds")) {
    if (!grepl("^/", config[[path_key]])) {
      config[[path_key]] <- file.path(config$project_dir, config[[path_key]])
    }
  }
  config
}
