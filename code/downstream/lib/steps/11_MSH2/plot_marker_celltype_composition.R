plot_marker_celltype_composition <- function(marker_summary) {
  plot_data <- marker_summary %>%
    filter(
      MSH2_marker_cdr3 == "Marker" |
        (
          MSH2_marker_cdr3 %in% c("Control", "Non-Marker") &
            is_vd1_cell(cell_type)
        )
    ) %>%
    group_by(MSH2_marker_cdr3, cell_type) %>%
    summarise(n = sum(n), .groups = "drop") %>%
    group_by(MSH2_marker_cdr3) %>%
    mutate(
      percent = n / sum(n) * 100,
      MSH2_marker_cdr3 = factor(as.character(MSH2_marker_cdr3), levels = c("Control", "Non-Marker", "Marker")),
      cell_type = factor(as.character(cell_type), levels = cell_type_levels)
    ) %>%
    ungroup() %>%
    filter(!is.na(cell_type), n > 0)
  if (nrow(plot_data) == 0) {
    return(NULL)
  }

  ggplot(plot_data, aes(x = MSH2_marker_cdr3, y = percent, fill = cell_type)) +
    geom_col(width = 0.65, color = "white") +
    geom_text(aes(label = ifelse(percent >= 4, paste0(n, " (", sprintf("%.1f", percent), "%)"), "")),
      position = position_stack(vjust = 0.5),
      size = 4.23
    ) +
    scale_fill_manual(values = color_celltype, drop = FALSE) +
    theme_test() +
    theme(axis.title.x = element_blank()) +
    ylab("Percent within CDR3 group") +
    labs(fill = "Cell type", title = "Cell-type composition of dominant MSH2 CDR3 cells and Control and MSH2_3 Non-Marker cells")
}
