calculate_umap_centroid_distances <- function(seurat_obj) {
  reduction_name <- if ("umap.unintegrated" %in% names(seurat_obj@reductions)) {
    "umap.unintegrated"
  } else if ("umap" %in% names(seurat_obj@reductions)) {
    "umap"
  } else {
    NA_character_
  }
  if (is.na(reduction_name)) {
    message("[SKIP] No UMAP reduction available for MSH2 centroid-distance analysis.")
    return(tibble())
  }

  umap_data <- Embeddings(seurat_obj, reduction_name) %>%
    as.data.frame() %>%
    rownames_to_column("cell_id") %>%
    as_tibble()
  colnames(umap_data)[2:3] <- c("UMAP_1", "UMAP_2")
  cell_data <- seurat_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    as_tibble() %>%
    left_join(umap_data, by = "cell_id") %>%
    filter(!is.na(MSH2_marker_group), is.finite(UMAP_1), is.finite(UMAP_2))

  reference_centroids <- cell_data %>%
    filter(MSH2_marker_group %in% c("Naive", "Control", "Non-Marker", "Effector")) %>%
    group_by(reference_group = as.character(MSH2_marker_group)) %>%
    summarise(
      reference_centroid_1 = mean(UMAP_1, na.rm = TRUE),
      reference_centroid_2 = mean(UMAP_2, na.rm = TRUE),
      n_reference_cells = n(),
      .groups = "drop"
    )
  marker_cells <- cell_data %>%
    filter(MSH2_marker_group == "Marker") %>%
    select(cell_id, barcode, group, sample_name, cell_type, UMAP_1, UMAP_2)
  if (nrow(reference_centroids) == 0 || nrow(marker_cells) == 0) {
    return(tibble())
  }

  marker_cells %>%
    mutate(.join_key = 1L) %>%
    full_join(reference_centroids %>% mutate(.join_key = 1L), by = ".join_key") %>%
    select(-.join_key) %>%
    mutate(
      reduction = reduction_name,
      distance_to_reference_centroid = sqrt(
        (UMAP_1 - reference_centroid_1)^2 +
          (UMAP_2 - reference_centroid_2)^2
      )
    ) %>%
    arrange(cell_id, distance_to_reference_centroid)
}
