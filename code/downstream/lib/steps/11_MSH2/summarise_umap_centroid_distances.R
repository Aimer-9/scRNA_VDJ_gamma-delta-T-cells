summarise_umap_centroid_distances <- function(distance_table) {
  if (nrow(distance_table) == 0) {
    return(tibble())
  }
  distance_table %>%
    group_by(reference_group) %>%
    summarise(
      n_marker_cells = n_distinct(cell_id),
      median_distance = median(distance_to_reference_centroid, na.rm = TRUE),
      mean_distance = mean(distance_to_reference_centroid, na.rm = TRUE),
      sd_distance = sd(distance_to_reference_centroid, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(mean_distance)
}
