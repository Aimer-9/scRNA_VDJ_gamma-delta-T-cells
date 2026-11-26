# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratExtend)
  library(genekitr)
  library(gplots)
  library(tidyverse)
  library(patchwork)
})
options(tibble.width = Inf, print.width = Inf, max.print = 200)
set.seed(1234)

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("04_cellAnnotation", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "4_cellAnnotation")

table_dir <- "table"

vdj_stat_rds <- file.path(rds_dir, "VDJ_annotation_stat.rds")

seurat_4_rds <- file.path(rds_dir, "all_seurat_4.rds")

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")

# Diagnostic resolutions include the 0.4 clustering used for cell annotation.
cluster_resolutions <- seq(0.1, 0.5, by = 0.1)

cluster_dims <- 1:20

diagnostic_cluster_columns <- paste0("RNA_snn_res.", format(cluster_resolutions, trim = TRUE, scientific = FALSE))

# Use the cell-type marker panels at each resolution; edit to select a subset.
cluster_dotplot_columns <- diagnostic_cluster_columns

# Plot RNA expression before excluding any zero-expression cells from a group.
trdv_violin_features <- c("TRDV1", "TRDV2")
trdv_violin_group_columns <- c("cell_type", diagnostic_cluster_columns)

annotation_resolution <- "RNA_snn_res.0.4"

# Keep marker caches separate across resolutions.
seurat_4_marker_file <- file.path(table_dir, paste0("all_seurat_4_seurat_markers_res_",
  gsub(".", "_", sub("RNA_snn_res.", "", annotation_resolution, fixed = TRUE), fixed = TRUE), ".csv"))
# Review these labels after changing the upstream cells or clustering settings.
annotation_cluster_map <- c(
  "0" = "Memory Vd2", "1" = "ZOL Effector Vd2",
  "2" = "PAN Effector Vd2", "3" = "Effector Vd1",
  "4" = "PAN Effector Vd2", "5" = "Pre-activated Vd1",
  "6" = "Effector Vd1", "7" = "Effector Vd1", "8" = "Naive Vd1",
  "9" = "PAN Effector Vd2", "10" = "Pre-activated Vd2",
  "11" = "PAN Effector Vd2", "12" = "Pre-activated Vd1", "13" = "ZOL FOXP3+ Vd2"
)

force_cell_annotation <- TRUE

force_cell_annotation_plot <- TRUE

grouped_features <- list(
  "Naive" = c("TCF7", "LEF1", "CCR7", "SELL", "IL7R"),
  "Vd2" = c("TNF", "CD40LG"),
  "Vd1" = c("MAL", "FCER1G"),
  "Proliferating" = c("MKI67", "TOP2A"),
  "Effector" = c("IL2RA", "GZMA", "GZMB", "GZMH", "IFNG"),
  "Exhaustion" = c("PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT"),
  "Regulatory" = c("FOXP3", "IL2RA", "IL10")
)

cd4_cd8_t_cell_markers <- c(
  "CD3D", "CD3E", "CD3G", "TRAC",
  "CD4", "IL7R", "CCR7", "LTB",
  "CD8A", "CD8B", "NKG7", "GNLY",
  "GZMA", "GZMB", "GZMH", "PRF1"
)

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_04_cellAnnotation <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  if (output_files_exist(seurat_celltype_rds) && !force_cell_annotation && !force_cell_annotation_plot) {
    message("[SKIP] Existing annotated Seurat RDS: ", seurat_celltype_rds)
    quit(save = "no")
  }

  if (output_files_exist(seurat_celltype_rds) && !force_cell_annotation && force_cell_annotation_plot) {
    annotation_stat <- if (output_files_exist(vdj_stat_rds)) {
      readRDS(vdj_stat_rds)
    } else {
      message("[SKIP] Missing VDJ annotation table for optional V gene plot metadata: ", vdj_stat_rds)
      NULL
    }
    all_seurat_celltype <- readRDS(seurat_celltype_rds)
    all_seurat_celltype <- ensure_annotation_resolutions(all_seurat_celltype, cluster_resolutions,
      cluster_dims, downstream_seed, checkpoint = seurat_celltype_rds)
    all_seurat_celltype <- refresh_cell_annotation(all_seurat_celltype, checkpoint = seurat_celltype_rds)
    save_cluster_umaps(all_seurat_celltype, "all_seurat_4")
    save_cluster_marker_dotplots(all_seurat_celltype, "all_seurat_4")
    save_final_cell_annotation_outputs(
      all_seurat_celltype,
      annotation = annotation_stat,
      save_final_rds = FALSE
    )
    quit(save = "no")
  }

  if (!output_files_exist(seurat_4_rds)) {
    stop("Missing cluster-filtered Seurat RDS: ", seurat_4_rds, ". Run step 3 first.", call. = FALSE)
  }

  all_seurat_4 <- readRDS(seurat_4_rds)

  all_seurat_4 <- ensure_annotation_resolutions(all_seurat_4, cluster_resolutions, cluster_dims, downstream_seed)

  annotation_stat <- readRDS(vdj_stat_rds)

  save_group_sample_umaps(all_seurat_4, "all_seurat_4")

  save_cluster_umaps(all_seurat_4, "all_seurat_4")
  save_cluster_marker_dotplots(all_seurat_4, "all_seurat_4")

  find_markers_if_missing(all_seurat_4, annotation_resolution, seurat_4_marker_file)

  all_seurat_celltype <- save_final_cell_annotation_outputs(
    all_seurat_4,
    annotation = annotation_stat,
    save_final_rds = TRUE
  )
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("04_cellAnnotation", envir = environment())
