# Implementation settings are supplied by 03_ClusterFiltering.Rmd.
run_analysis <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  meta <- read.csv(metadata_file)

  meta$group <- factor(normalise_group_values(meta$group), levels = group_levels)

  meta$sample_name <- factor(paste0(meta$group, "_", meta$timepoint), levels = sample_name_levels)

  meta <- meta[!in_character_set(meta[["sample_id"]], excluded_sample_id), , drop = FALSE]

  # 1. Recheck sample inclusion (global stage 6), preserving original step-1
  # per-sample denominators for all cumulative retention calculations.
  all_seurat_2_input <- readRDS(seurat_filtered_rds)

  original_sample_counts <- read_original_sample_counts(table_dir)

  filter_sample_reference <- all_seurat_2_input@meta.data[, c("orig.ident", "sample_name"), drop = FALSE]

  all_seurat_2 <- filter_included_samples(all_seurat_2_input, meta)

  filter_stats <- list(filter_stats_by_sample(all_seurat_2_input, all_seurat_2, "sample_inclusion_recheck_step3",
      paste0("orig.ident in configured included sample_id AND sample_name in configured included sample_name; excluded_sample_ids={",
          paste(excluded_sample_id, collapse = ","), "}"), sample_reference = filter_sample_reference,
      stage_order = 6L, original_sample_counts = original_sample_counts))

  rm(all_seurat_2_input)

  # 2. Optional seeded integration sensitivity check; its reductions do not
  # replace the unintegrated PCA used for the actual cluster-removal rules.
  if (run_integration_check) {
      set.seed(downstream_seed)
      integration_check_barcodes <- get_metadata_vector(all_seurat_2, "barcode", fallback = colnames(all_seurat_2))
      selected_integration_barcodes <- sample(integration_check_barcodes, size = min(integration_check_n_cells,
          length(integration_check_barcodes)))
      all_seurat_2_sub <- subset(all_seurat_2, cells = colnames(all_seurat_2)[in_character_set(integration_check_barcodes,
          selected_integration_barcodes)])
      all_seurat_2_sub <- SCTransform(all_seurat_2_sub, vars.to.regress = "percent.mt", seed.use = downstream_seed)
      all_seurat_2_sub <- exclude_tcr_variable_features(all_seurat_2_sub, stage = "step3_integration_sensitivity",
          assay = "SCT", audit_dir = table_dir)
      all_seurat_2_sub <- RunPCA(all_seurat_2_sub, assay = "SCT", features = VariableFeatures(all_seurat_2_sub[["SCT"]]),
          seed.use = downstream_seed)
      all_seurat_2_sub <- IntegrateLayers(all_seurat_2_sub, method = HarmonyIntegration, features = VariableFeatures(all_seurat_2_sub[["SCT"]]),
          new.reduction = "harmony", orig.reduction = "pca", assay = "SCT")
      all_seurat_2_sub <- IntegrateLayers(all_seurat_2_sub, method = CCAIntegration, features = VariableFeatures(all_seurat_2_sub[["SCT"]]),
          new.reduction = "CCA", orig.reduction = "pca", assay = "SCT")
  }

  # 3. Cluster step-2 cells; the saved pre-removal object supports cached redraws.
  all_seurat_2 <- join_assay_layers_if_needed(all_seurat_2)

  all_seurat_2 <- run_resolution_clustering(all_seurat_2)

  save_rds_if_missing(all_seurat_2, file.path(rds_dir, "all_seurat_2_clustered.rds"),
    "pre-removal clustered cells", overwrite = rebuild_data)

  markers <- find_markers_if_missing(all_seurat_2, first_filter_cluster_column, seurat_marker_file)

  all_seurat_2 <- save_all_seurat_2_filter_diagnostics(all_seurat_2)

  # 4. Round 1 (global stage 7): remove the configured clusters (default 10/11
  # at resolution 0.3). Markers document the manual decision, not a cell cutoff.
  # Stop if a requested ID is absent; review IDs after upstream settings change.
  cluster_0_3 <- get_metadata_vector(all_seurat_2, first_filter_cluster_column)

  missing_first <- setdiff(first_remove_clusters, unique(cluster_0_3))

  if (length(missing_first)) stop("Review first_remove_clusters in the Rmd; absent clusters: ", paste(missing_first, collapse = ", "))

  cells_to_remove <- colnames(all_seurat_2)[in_character_set(cluster_0_3, first_remove_clusters)]

  all_seurat_3 <- if (length(cells_to_remove)) subset(all_seurat_2, cells = cells_to_remove, invert = TRUE) else all_seurat_2

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(all_seurat_2, all_seurat_3, paste0("remove_clusters_", paste(first_remove_clusters, collapse = "_")),
      paste0(first_filter_cluster_column, " not in {", paste(first_remove_clusters, collapse = ","), "}"),
      sample_reference = filter_sample_reference, stage_order = 7L, numerical_thresholds = c(cluster_resolution = first_filter_resolution),
      removed_cluster_ids = first_remove_clusters, original_sample_counts = original_sample_counts)

  # Refit on retained cells and save the intermediate checkpoint before round 2.
  all_seurat_3 <- rerun_unintegrated_clustering(all_seurat_3, stage = "step3_all_seurat_3")

  save_rds_if_missing(all_seurat_3, seurat_3_rds, "first cluster-filtered Seurat RDS", overwrite = TRUE)

  markers <- find_markers_if_missing(all_seurat_3, second_filter_cluster_column, seurat_3_marker_file)

  all_seurat_3 <- save_all_seurat_3_filter_diagnostics(all_seurat_3)

  # 5. Round 2 (global stage 8): use the reclustered object (default cluster 10
  # at resolution 0.2), supported by the myeloid/other lineage diagnostic panels.
  cluster_0_2 <- get_metadata_vector(all_seurat_3, second_filter_cluster_column)

  missing_second <- setdiff(second_remove_clusters, unique(cluster_0_2))

  if (length(missing_second)) stop("Review second_remove_clusters in the Rmd; absent clusters: ", paste(missing_second, collapse = ", "))

  cells_to_remove_2 <- colnames(all_seurat_3)[in_character_set(cluster_0_2, second_remove_clusters)]

  all_seurat_4 <- if (length(cells_to_remove_2)) subset(all_seurat_3, cells = cells_to_remove_2, invert = TRUE) else all_seurat_3

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(all_seurat_3, all_seurat_4, "remove_cluster_10",
      paste0(second_filter_cluster_column, " not in {", paste(second_remove_clusters, collapse = ","), "}"),
      sample_reference = filter_sample_reference, stage_order = 8L, numerical_thresholds = c(cluster_resolution = second_filter_resolution),
      removed_cluster_ids = second_remove_clusters, original_sample_counts = original_sample_counts)

  # 6. Refit final retained cells for the following annotation step.
  all_seurat_4 <- rerun_unintegrated_clustering(all_seurat_4, stage = "step3_all_seurat_4")

  save_rds_if_missing(all_seurat_4, seurat_4_rds, "cluster-filtered Seurat RDS", overwrite = force_cluster_filtering)

  # Save rules, resolution/IDs, before/after counts, stage removal percentages
  # and cumulative retention; refresh the combined filtering CSV as well.
  write_filter_stats(dplyr::bind_rows(filter_stats), filter_stats_file, save_plot = save_plot)
}
