# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(gplots)
library(tidyverse)
library(patchwork)
library(ggpubr)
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
load_downstream_step("05_VDJgene", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "5_VDJgene")

vdj_annotation_rds <- file.path(rds_dir, "All_VDJ_annotation_filtered.rds")

vdj_stat_rds <- file.path(rds_dir, "VDJ_annotation_stat.rds")

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

included_annotation_rds <- file.path(rds_dir, "all_annotation_included.rds")

trgc_expression_groups <- c("AB3", "PAN")

# Gene-distribution bubble sizes (mm), group offset and outer grid padding.
vdj_gene_point_size_range <- c(2, 20)
vdj_gene_dodge_width <- 0.5
vdj_gene_axis_padding <- 0.8
# Compact canvases for V–J and J–C gene usage figures.
vdj_vj_plot_width <- 8
vdj_vj_plot_height <- 5
vdj_jc_plot_width <- 8
vdj_jc_plot_height <- 4.5

force_vdj_gene <- FALSE

force_vdj_gene_plot <- TRUE

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_05_VDJgene <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Read VDJ annotations and final annotated Seurat object.
  all_annotation_filter <- readRDS(vdj_annotation_rds)

  annotation_stat <- readRDS(vdj_stat_rds)

  all_seurat_celltype <- readRDS(seurat_celltype_rds)

  all_seurat_celltype <- normalise_metadata_levels(all_seurat_celltype)

  # 2. Compare TRGC expression between selected treatment groups.
  plot_vln_gc <- plot_trgc_expression(all_seurat_celltype)

  save_plot(plot_vln_gc, "VDJ_vln_GC", 8, 6, overwrite = force_vdj_gene_plot)

  # 3. Keep only productive VDJ annotations from cells present in the final object.
  all_annotation_included <- add_celltype_to_annotation(
    all_annotation_filter,
    all_seurat_celltype
  )

  save_rds_if_missing(all_annotation_included, included_annotation_rds, "included annotation RDS", overwrite = force_vdj_gene)

  # 4. Summarise TRD/TRG chain counts per cell.
  stat_ntrdg_percell <- summarise_trdg_per_cell(all_annotation_included)

  plot_ntrdg_percell <- plot_trdg_per_cell(stat_ntrdg_percell)

  save_plot(plot_ntrdg_percell, "VDJ_nTRDG_percell", 8, 6, overwrite = force_vdj_gene_plot)

  # 5. Summarise V/J and J/C gene usage by group.
  stat_vj_gene_distribution <- summarise_vj_gene_distribution(all_annotation_included)

  plot_trd_vj_gene_distribution <- plot_vj_gene_distribution(
    stat_vj_gene_distribution,
    "TRD",
    "δ V–J gene distribution"
  )

  plot_trg_vj_gene_distribution <- plot_vj_gene_distribution(
    stat_vj_gene_distribution,
    "TRG",
    "γ V–J gene distribution"
  )

  save_plot(plot_trd_vj_gene_distribution, "VDJ_TRD_VDJ_gene_distribution", vdj_vj_plot_width, vdj_vj_plot_height, overwrite = force_vdj_gene_plot)

  save_plot(plot_trg_vj_gene_distribution, "VDJ_TRG_VDJ_gene_distribution", vdj_vj_plot_width, vdj_vj_plot_height, overwrite = force_vdj_gene_plot)

  # TRGJ1 has the same sequence as TRGJ2, so alignment cannot distinguish them.
  # TRGJ2-TRGC1 likely represents TRGJ1-TRGC1 because TRGJ2 should not pair with TRGC1.
  stat_jc_gene_distribution <- summarise_jc_gene_distribution(all_annotation_included)

  plot_trg_jc_gene_distribution <- plot_trg_jc_gene_distribution(stat_jc_gene_distribution)

  save_plot(plot_trg_jc_gene_distribution, "VDJ_TRG_JC_gene_distribution", vdj_jc_plot_width, vdj_jc_plot_height, overwrite = force_vdj_gene_plot)

  # 6. Save combined VDJ summary figure.
  combined_plots <- (plot_ntrdg_percell /
    plot_trd_vj_gene_distribution /
    plot_trg_vj_gene_distribution /
    plot_trg_jc_gene_distribution) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.box = "vertical")

  save_plot(combined_plots, "VDJ_combined_plots", 8, 12,
    overwrite = force_vdj_gene_plot, orientation = "portrait"
  )
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("05_VDJgene", envir = environment())
