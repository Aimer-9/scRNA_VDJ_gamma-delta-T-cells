calculate_tcr_diversity_metrics <- function(annotation) {
  clone_counts <- annotation %>%
    filter(!is.na(cdr3), cdr3 != "") %>%
    distinct(barcode, group, sample_name, chain, cdr3) %>%
    dplyr::count(group, sample_name, chain, cdr3, name = "clone_cells")

  if (nrow(clone_counts) == 0) {
    return(tibble())
  }

  clone_counts %>%
    group_by(group, sample_name, chain) %>%
    mutate(
      total_cells = sum(clone_cells),
      clone_fraction = clone_cells / total_cells
    ) %>%
    summarise(
      total_cells = dplyr::first(total_cells),
      richness = n(),
      shannon = -sum(clone_fraction * log(clone_fraction)),
      simpson = 1 - sum(clone_fraction^2),
      inverse_simpson = 1 / sum(clone_fraction^2),
      gini = calculate_gini(clone_cells),
      max_clone_fraction = max(clone_fraction),
      .groups = "drop"
    ) %>%
    mutate(
      group = factor(group, levels = group_levels),
      sample_name = factor(sample_name, levels = sample_name_levels),
      metric_label = paste(sample_name, chain, sep = "_")
    )
}
