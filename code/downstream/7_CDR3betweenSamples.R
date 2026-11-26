# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(tidyverse)
library(gplots)
library(ggpubr)
library(patchwork)
library(circlize)
library(ComplexHeatmap)
library(grid)
})
options(
  tibble.width = Inf,
  print.width = Inf,
  max.print = 200
)

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("07_CDR3betweenSamples", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

table_dir <- "table"

figure_dir <- file.path("figures", "7_CDR3betweenSamples")

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

included_annotation_rds <- file.path(rds_dir, "all_annotation_included.rds")

# Paired clones require exactly one distinct productive CDR3 per chain in a final cell.
# Display limits affect figures only; CSVs retain every observed pair/intersection.
paired_heatmap_max_clonotypes <- 20L
paired_heatmap_min_shared_sets <- 2L
paired_upset_max_intersections <- 40L
paired_sharing_by_lineage <- TRUE

# Baseline sharing: two directional percentages of distinct paired clonotypes.
paired_baseline_group <- "Unexpanded"
paired_baseline_cultures <- c("Blank", "AB3", "ZOL", "PAN", "MSH2")
paired_baseline_bar_colors <- c(Baseline = "#0072B2", Culture = "#E69F00")
paired_baseline_selected_cultures <- list(Vd1 = c("AB3", "PAN"), Vd2 = c("ZOL", "PAN"))

top_cdr3_n <- 100

shared_heatmap_gap_cells <- 2

shared_heatmap_width_margin_in <- 5

shared_heatmap_height_margin_in <- 3

force_cdr3_between_samples <- FALSE

force_cdr3_between_samples_plot <- TRUE

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_07_CDR3betweenSamples <- function() {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Read final cell-type object and included productive VDJ annotations.
  all_seurat_celltype <- readRDS(seurat_celltype_rds)

  all_annotation_included <- readRDS(included_annotation_rds)

  normalised <- normalise_metadata_levels(all_seurat_celltype, all_annotation_included)

  all_seurat_celltype <- normalised$seurat

  all_annotation_included <- normalised$annotation

  rm(normalised)

  # Directional percentages relative to the pooled detected Unexpanded repertoire.
  baseline_paired_overlap <- save_baseline_paired_overlap(all_annotation_included,
    all_seurat_celltype[[]], baseline = paired_baseline_group,
    cultures = paired_baseline_cultures, colors = paired_baseline_bar_colors,
    overwrite = force_cdr3_between_samples_plot)

  save_selected_baseline_paired_overlap(baseline_paired_overlap,
    cultures_by_lineage = paired_baseline_selected_cultures, colors = paired_baseline_bar_colors,
    overwrite = force_cdr3_between_samples_plot)

  # Directional overlap: shared/top-N(A) and shared/top-N(B) in split cells.
  shared_cdr3_samples_percent <- save_directional_cdr3_sharing(
    all_annotation_included, overwrite = force_cdr3_between_samples_plot)

  # Additional paired-clone sharing views, restricted to final annotated cells.
  paired_clonotype_sharing <- save_paired_clonotype_sharing(
    all_annotation_included, all_seurat_celltype[[]],
    max_clonotypes = paired_heatmap_max_clonotypes,
    min_shared_sets = paired_heatmap_min_shared_sets,
    max_intersections = paired_upset_max_intersections,
    by_lineage = paired_sharing_by_lineage,
    overwrite = force_cdr3_between_samples_plot)

  # 2. Plot shared top100 CDR3s between cell types.
  shared_cdr3_cell_type <- run_shared_cdr3_heatmaps(
    all_annotation_included,
    group_column = "cell_type",
    group_levels = cell_type_levels,
    filename = "shared_cdr3_between_cell_type",
    # Eight 30 mm cells exceed an A4 panel before titles and row labels.
    cell_size_mm = 14,
    width = 9.69,
    height = 6.27,
    cell_number_font_size = 12,
    row_name_font_size = 12,
    title_font_size = 14
  )

  # 3. Plot shared top100 CDR3s between samples.
  shared_cdr3_samples <- run_shared_cdr3_heatmaps(
    all_annotation_included,
    group_column = "sample_name",
    group_levels = sample_name_levels,
    filename = "shared_cdr3_between_samples",
    # The 18-sample grid needs smaller cells and type to fit on one A4 page.
    cell_size_mm = 6,
    width = 9.69,
    height = 6.27,
    cell_number_font_size = 12,
    row_name_font_size = 12,
    title_font_size = 12
  )
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("07_CDR3betweenSamples", envir = environment())
