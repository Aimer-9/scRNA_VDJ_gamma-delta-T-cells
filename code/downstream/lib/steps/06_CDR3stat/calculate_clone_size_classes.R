calculate_clone_size_classes <- function(annotation) {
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
      clone_fraction = clone_cells / total_cells,
      clone_size_class = case_when(
        clone_fraction < 0.001 ~ "Rare (<0.1%)",
        clone_fraction < 0.01 ~ "Large (0.1-1%)",
        TRUE ~ "Hyperexpanded (>1%)"
      )
    ) %>%
    ungroup() %>%
    mutate(
      group = factor(group, levels = group_levels),
      sample_name = factor(sample_name, levels = sample_name_levels),
      clone_size_class = factor(
        clone_size_class,
        levels = c("Rare (<0.1%)", "Large (0.1-1%)", "Hyperexpanded (>1%)")
      )
    )
}
