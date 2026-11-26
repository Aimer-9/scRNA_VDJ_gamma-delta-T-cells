# R version 4.5.2 (2025-10-31)
# Step 3: remove clusters with contaminant-lineage features from step-2 cells.
# Input: all_seurat_2.rds, after mitochondrial QC and both receptor rules.
# Round 1 removes clusters 10/11 at resolution 0.3; round 2 removes cluster 10
# at resolution 0.2 after reclustering. These are manually reviewed cluster IDs,
# not per-cell marker-expression cutoffs. Inspect the diagnostic UMAPs whenever
# upstream cells/settings change, since cluster IDs can change.
# Outputs: all_seurat_3.rds (round 1), all_seurat_4.rds (round 2), marker CSVs,
# diagnostic figures, and per-sample filter statistics for global stages 6–8.
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratExtend)
  library(genekitr) # gene annotation
  library(gplots) # balloonplot
  library(tidyverse)
  library(patchwork) # for combining ggplot
})
options(
  tibble.width = Inf,
  print.width = Inf,
  max.print = 200
)
set.seed(1234)

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("03_ClusterFiltering", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
# Run-relative input/output paths; the runner supplies the working directory.
metadata_file <- "config/samples.csv"

rds_dir <- "rds"

figure_dir <- file.path("figures", "3_ClusterFiltering")

table_dir <- "table"

filter_stats_file <- file.path(table_dir, "3_ClusterFiltering_filter_stats_by_sample.csv")

seurat_filtered_rds <- file.path(rds_dir, "all_seurat_2.rds")

seurat_3_rds <- file.path(rds_dir, "all_seurat_3.rds")

seurat_4_rds <- file.path(rds_dir, "all_seurat_4.rds")

seurat_marker_file <- file.path(table_dir, "markers.csv")

seurat_3_marker_file <- file.path(table_dir, "all_seurat_3_seurat_markers.csv")

# Match the explicit sample exclusion from step 1. This is an ID list,
# not a general rule to remove every sample with fewer than 1,000 cells.
excluded_sample_id <- c("Blank-2")

# Use the first 20 TCR-excluded PCs for neighbors; save all listed resolutions.
cluster_dims <- 1:20

cluster_resolutions <- seq(0.1, 0.3, by = 0.1)
diagnostic_cluster_columns <- paste0("RNA_snn_res.", format(cluster_resolutions, trim = TRUE, scientific = FALSE))

# First round uses step-2 cluster labels; second round uses the reclustered cells.
first_filter_resolution <- 0.3
first_filter_cluster_column <- paste0("RNA_snn_res.", first_filter_resolution)
first_remove_clusters <- c("10", "11")
second_filter_resolution <- 0.2
second_filter_cluster_column <- paste0("RNA_snn_res.", second_filter_resolution)
second_remove_clusters <- c("10")

# Optional exploratory integration on a seeded subset. Its reductions do not
# replace the unintegrated PCA used for the actual filtering decisions.
run_integration_check <- FALSE

integration_check_n_cells <- 2000

# Rebuild cluster filtering only when requested or when its output is absent.
force_cluster_filtering <- FALSE

force_cluster_filtering_plot <- TRUE # Applies when clustering runs; cached all_seurat_4.rds skips this step.

# T-cell reference markers help distinguish mixed-lineage clusters. TCR genes
# remain available in normalized RNA even though they are excluded from PCA.
t_cell_reference_markers <- c("CD3D", "CD3E", "CD247", "TRDC", "TRGC1", "TRGC2")

b_cell_contamination_markers <- c(
  "MS4A1", "CD79A", "CD79B", "CD74",
  "HLA-DRA", "BANK1", "CD37", "MZB1"
)

plasma_cell_contamination_markers <- c(
  "JCHAIN", "MZB1", "XBP1", "SDC1", "PRDM1",
  "DERL3", "HERPUD1", "FKBP11", "TNFRSF17"
)

myeloid_contamination_marker_sets <- list(
  "Monocyte markers" = c("LYZ", "LST1", "FCN1", "S100A8", "S100A9"),
  "DC markers" = c("FCER1A", "CLEC10A", "CST3", "LILRA4"),
  "Macrophage markers" = c("CD68", "CD163", "MSR1", "C1QA"),
  "Neutrophil markers" = c("FCGR3B", "CSF3R", "CXCR2", "MPO")
)

all_seurat_3_cluster10_contamination_marker_sets <- list(
  "Mast basophil eosinophil markers" = c(
    "TPSAB1", "TPSB2", "TPSD1", "CPA3", "MS4A2",
    "CTSG", "RNASE3", "RNASE2", "CLC", "PRG2", "GATA2"
  ),
  "Myeloid DC macrophage markers" = c(
    "APOE", "FCER1A", "LYZ", "CST3", "FCER1G", "IRF8",
    "MNDA", "TMEM176A", "TMEM176B", "MS4A3"
  ),
  "B plasma markers" = c(
    "JCHAIN", "BANK1", "MZB1", "XBP1",
    "CD79A", "CD79B", "MS4A1"
  )
)

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_03_ClusterFiltering <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  # A complete final checkpoint plus statistics skips clustering/marker diagnostics.
  # CSV-only removal audits can still be refreshed without loading expression data.
  # Set force_cluster_filtering to TRUE to repeat the actual clustering/filtering.
  if (output_files_exist(seurat_4_rds) && !force_cluster_filtering) {
    if (output_files_exist(filter_stats_file)) {
      message("[SKIP] Existing cluster-filtered Seurat RDS and filter statistics: ", seurat_4_rds)
      write_filter_stats(read.csv(filter_stats_file, stringsAsFactors = FALSE), filter_stats_file,
        save_plot = save_plot)
      quit(save = "no")
    }
    message("[REBUILD] Filter statistics are missing; recomputing cluster filtering: ", filter_stats_file)
    force_cluster_filtering <- TRUE
  }

  meta <- read.csv(metadata_file)

  meta$group <- factor(normalise_group_values(meta$group), levels = group_levels)

  meta$sample_name <- factor(
    paste0(meta$group, "_", meta$timepoint),
    levels = sample_name_levels
  )

  meta <- meta[!in_character_set(meta[["sample_id"]], excluded_sample_id), , drop = FALSE]

  # 1. Recheck included samples (global stage 6). Retention always uses the
  # original step-1 sample counts, not a denominator reset after earlier filters.
  all_seurat_2_input <- readRDS(seurat_filtered_rds)

  original_sample_counts <- read_original_sample_counts(table_dir)

  filter_sample_reference <- all_seurat_2_input@meta.data[, c("orig.ident", "sample_name"), drop = FALSE]

  all_seurat_2 <- filter_included_samples(all_seurat_2_input, meta)

  filter_stats <- list(filter_stats_by_sample(
    all_seurat_2_input, all_seurat_2,
    "sample_inclusion_recheck_step3",
    paste0("orig.ident in configured included sample_id AND sample_name in configured included sample_name; excluded_sample_ids={",
      paste(excluded_sample_id, collapse = ","), "}"),
    sample_reference = filter_sample_reference, stage_order = 6L,
    original_sample_counts = original_sample_counts
  ))

  rm(all_seurat_2_input)

  if (run_integration_check) {
    set.seed(downstream_seed)
    integration_check_barcodes <- get_metadata_vector(all_seurat_2, "barcode", fallback = colnames(all_seurat_2))
    selected_integration_barcodes <- sample(
      integration_check_barcodes,
      size = min(integration_check_n_cells, length(integration_check_barcodes))
    )
    all_seurat_2_sub <- subset(
      all_seurat_2,
      cells = colnames(all_seurat_2)[in_character_set(integration_check_barcodes, selected_integration_barcodes)]
    )
    all_seurat_2_sub <- SCTransform(all_seurat_2_sub, vars.to.regress = "percent.mt", seed.use = downstream_seed)
    all_seurat_2_sub <- exclude_tcr_variable_features(all_seurat_2_sub,
      stage = "step3_integration_sensitivity", assay = "SCT", audit_dir = table_dir)
    all_seurat_2_sub <- RunPCA(all_seurat_2_sub, assay = "SCT",
      features = VariableFeatures(all_seurat_2_sub[["SCT"]]), seed.use = downstream_seed)
    all_seurat_2_sub <- IntegrateLayers(
      all_seurat_2_sub,
      method = HarmonyIntegration,
      features = VariableFeatures(all_seurat_2_sub[["SCT"]]),
      new.reduction = "harmony",
      orig.reduction = "pca",
      assay = "SCT"
    )
    all_seurat_2_sub <- IntegrateLayers(
      all_seurat_2_sub,
      method = CCAIntegration,
      features = VariableFeatures(all_seurat_2_sub[["SCT"]]),
      new.reduction = "CCA",
      orig.reduction = "pca",
      assay = "SCT"
    )
  }

  # 2. Build neighbors/clusters from step-2 PCA and inspect round-1 markers.
  all_seurat_2 <- join_assay_layers_if_needed(all_seurat_2)

  all_seurat_2 <- run_resolution_clustering(all_seurat_2)

  # Reuse or calculate markers for the resolution used by this removal round.
  markers <- find_markers_if_missing(
    all_seurat_2,
    first_filter_cluster_column,
    seurat_marker_file
  )

  # 3. Round 1 (global stage 7): document B/plasma-cell marker expression and
  # remove clusters 10/11 at resolution 0.3. Save counts before/after per sample.
  all_seurat_2 <- save_all_seurat_2_filter_diagnostics(all_seurat_2)

  cluster_0_3 <- get_metadata_vector(all_seurat_2, first_filter_cluster_column)

  cells_to_remove <- colnames(all_seurat_2)[in_character_set(cluster_0_3, first_remove_clusters)]

  all_seurat_3 <- subset(all_seurat_2, cells = cells_to_remove, invert = TRUE)

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(
    all_seurat_2, all_seurat_3, paste0("remove_clusters_", paste(first_remove_clusters, collapse = "_")),
    paste0(first_filter_cluster_column, " not in {", paste(first_remove_clusters, collapse = ","), "}"),
    sample_reference = filter_sample_reference, stage_order = 7L,
    numerical_thresholds = c(cluster_resolution = first_filter_resolution), removed_cluster_ids = first_remove_clusters,
    original_sample_counts = original_sample_counts
  )

  # Refit the manifold after round 1, then save the intermediate retained cells.
  all_seurat_3 <- rerun_unintegrated_clustering(all_seurat_3, stage = "step3_all_seurat_3")

  save_rds_if_missing(all_seurat_3, seurat_3_rds, "first cluster-filtered Seurat RDS", overwrite = TRUE)

  # Reuse or calculate markers for the resolution used by this removal round.
  markers <- find_markers_if_missing(
    all_seurat_3,
    second_filter_cluster_column,
    seurat_3_marker_file
  )

  # 4. Review the reclustered cells with myeloid and other lineage marker panels.
  all_seurat_3 <- save_all_seurat_3_filter_diagnostics(all_seurat_3)

  # 5. Round 2 (global stage 8): remove cluster 10 at resolution 0.2.
  cluster_0_2 <- get_metadata_vector(all_seurat_3, second_filter_cluster_column)

  cells_to_remove_2 <- colnames(all_seurat_3)[in_character_set(cluster_0_2, second_remove_clusters)]

  all_seurat_4 <- subset(all_seurat_3, cells = cells_to_remove_2, invert = TRUE)

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(
    all_seurat_3, all_seurat_4, paste0("remove_cluster_", paste(second_remove_clusters, collapse = "_")),
    paste0(second_filter_cluster_column, " not in {", paste(second_remove_clusters, collapse = ","), "}"),
    sample_reference = filter_sample_reference, stage_order = 8L,
    numerical_thresholds = c(cluster_resolution = second_filter_resolution), removed_cluster_ids = second_remove_clusters,
    original_sample_counts = original_sample_counts
  )

  # 6. Refit the final retained-cell manifold for the following annotation step.
  # Write stage order, rules, resolution, removed IDs, counts, stage removal %,
  # and cumulative retention; refresh the combined filtering CSV through the helper.
  all_seurat_4 <- rerun_unintegrated_clustering(all_seurat_4, stage = "step3_all_seurat_4")

  save_rds_if_missing(all_seurat_4, seurat_4_rds, "cluster-filtered Seurat RDS", overwrite = force_cluster_filtering)

  write_filter_stats(dplyr::bind_rows(filter_stats), filter_stats_file, save_plot = save_plot)
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("03_ClusterFiltering", envir = environment())
