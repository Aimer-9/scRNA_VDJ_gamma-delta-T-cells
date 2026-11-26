calculate_trdg_clone_dispersion <- function(seurat_obj) {
  # This table is a clone-level dictionary for measuring how dispersed each
  # exact TRD+TRG clonotype is. Dispersion is intentionally based on cell
  # position and functional pathway activity only:
  #   1. UMAP spread: mean distance of clone cells from their UMAP centroid.
  #   2. Hallmark spread: mean per-pathway AUCell standard deviation across
  #      cells in the clone.
  # Group/sample/cell-type columns are kept as descriptive annotations, but
  # they do not contribute to dispersion_score.
  reduction_name <- if ("umap.unintegrated" %in% names(seurat_obj@reductions)) {
    "umap.unintegrated"
  } else if ("umap" %in% names(seurat_obj@reductions)) {
    "umap"
  } else {
    NA_character_
  }

  clone_metadata <- seurat_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    filter(!is.na(TRD), TRD != "", !is.na(TRG), TRG != "") %>%
    mutate(
      TRDG_pair = paste(TRD, TRG, sep = "||"),
      rank_top10 = as.character(rank_top10)
    )

  if (nrow(clone_metadata) == 0) {
    return(tibble())
  }

  # Hallmark AUCell scores provide a functional-space companion to UMAP space.
  # A clone with similar UMAP positions but heterogeneous pathway activity will
  # still receive a higher functional dispersion value.
  seurat_obj <- GeneSetAnalysis(seurat_obj, genesets = hall50$human)
  hallmark_scores <- seurat_obj@misc$AUCell$genesets
  hallmark_scores <- hallmark_scores[, intersect(colnames(hallmark_scores), clone_metadata$cell_id), drop = FALSE]

  if (!is.na(reduction_name)) {
    umap_data <- Embeddings(seurat_obj, reduction_name) %>%
      as.data.frame() %>%
      rownames_to_column("cell_id") %>%
      as_tibble()
    colnames(umap_data)[2:3] <- c("UMAP_1", "UMAP_2")
    clone_metadata <- clone_metadata %>%
      left_join(umap_data %>% select(cell_id, UMAP_1, UMAP_2), by = "cell_id")
  } else {
    clone_metadata <- clone_metadata %>%
      mutate(UMAP_1 = NA_real_, UMAP_2 = NA_real_)
  }

  hallmark_dispersion <- clone_metadata %>%
    group_by(TRDG_pair) %>%
    summarise(
      hallmark_mean_pathway_sd = {
        clone_cells <- intersect(cell_id, colnames(hallmark_scores))
        if (length(clone_cells) <= 1) {
          0
        } else {
          pathway_sd <- apply(hallmark_scores[, clone_cells, drop = FALSE], 1, sd, na.rm = TRUE)
          safe_mean(pathway_sd)
        }
      },
      hallmark_median_pathway_sd = {
        clone_cells <- intersect(cell_id, colnames(hallmark_scores))
        if (length(clone_cells) <= 1) {
          0
        } else {
          pathway_sd <- apply(hallmark_scores[, clone_cells, drop = FALSE], 1, sd, na.rm = TRUE)
          safe_median(pathway_sd)
        }
      },
      hallmark_max_pathway_sd = {
        clone_cells <- intersect(cell_id, colnames(hallmark_scores))
        if (length(clone_cells) <= 1) {
          0
        } else {
          pathway_sd <- apply(hallmark_scores[, clone_cells, drop = FALSE], 1, sd, na.rm = TRUE)
          safe_max(pathway_sd)
        }
      },
      .groups = "drop"
    )

  clone_metadata %>%
    group_by(TRD, TRG, TRDG_pair) %>%
    mutate(
      clone_umap_centroid_1 = mean(UMAP_1, na.rm = TRUE),
      clone_umap_centroid_2 = mean(UMAP_2, na.rm = TRUE),
      clone_umap_distance = sqrt(
        (UMAP_1 - clone_umap_centroid_1)^2 +
          (UMAP_2 - clone_umap_centroid_2)^2
      )
    ) %>%
    summarise(
      pair_rank = summarise_rank_value(rank),
      rank_top10 = summarise_top10_label(rank_top10),
      n_cells = n_distinct(cell_id),
      n_groups = n_distinct(group),
      n_samples = n_distinct(sample_name),
      n_cell_types = n_distinct(cell_type),
      groups_present = paste(sort(unique(as.character(group))), collapse = ";"),
      samples_present = paste(sort(unique(as.character(sample_name))), collapse = ";"),
      cell_types_present = paste(sort(unique(as.character(cell_type))), collapse = ";"),
      group_entropy = calculate_entropy(group),
      group_evenness = calculate_evenness(group),
      group_simpson_dispersion = calculate_simpson_dispersion(group),
      sample_entropy = calculate_entropy(sample_name),
      sample_evenness = calculate_evenness(sample_name),
      sample_simpson_dispersion = calculate_simpson_dispersion(sample_name),
      cell_type_entropy = calculate_entropy(cell_type),
      cell_type_evenness = calculate_evenness(cell_type),
      cell_type_simpson_dispersion = calculate_simpson_dispersion(cell_type),
      umap_reduction = reduction_name,
      umap_centroid_1 = dplyr::first(clone_umap_centroid_1),
      umap_centroid_2 = dplyr::first(clone_umap_centroid_2),
      umap_mean_distance_to_centroid = safe_mean(clone_umap_distance),
      umap_median_distance_to_centroid = safe_median(clone_umap_distance),
      umap_max_distance_to_centroid = safe_max(clone_umap_distance),
      umap_radius_90 = safe_quantile(clone_umap_distance, 0.9),
      .groups = "drop"
    ) %>%
    left_join(hallmark_dispersion, by = "TRDG_pair") %>%
    mutate(
      pair_rank = ifelse(is.infinite(pair_rank), NA_integer_, pair_rank),
      is_ranked_pair = !is.na(pair_rank),
      umap_mean_distance_scaled = rescale_dispersion_metric(umap_mean_distance_to_centroid),
      hallmark_mean_pathway_sd_scaled = rescale_dispersion_metric(hallmark_mean_pathway_sd),
      dispersion_score = rowMeans(
        cbind(umap_mean_distance_scaled, hallmark_mean_pathway_sd_scaled),
        na.rm = TRUE
      ),
      dispersion_score = ifelse(is.nan(dispersion_score), NA_real_, dispersion_score)
    ) %>%
    arrange(desc(is_ranked_pair), pair_rank, desc(n_cells), TRD, TRG)
}
