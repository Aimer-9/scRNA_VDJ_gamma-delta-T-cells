normalise_annotation_levels <- function(annotation) {
  annotation %>%
    dplyr::mutate(
      group = factor(normalise_group_values(group), levels = group_levels),
      sample_name = factor(normalise_sample_name_values(sample_name), levels = sample_name_levels),
      cell_type = factor(normalise_cell_type_values(cell_type), levels = cell_type_levels)
    )
}
