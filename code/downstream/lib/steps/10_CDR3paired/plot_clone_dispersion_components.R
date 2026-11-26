plot_clone_dispersion_components <- function(dispersion_table, top_n = top_rank_n) {
  # Component heatmap for interpreting whether clone dispersion comes from UMAP
  # position, Hallmark pathway activity, or both. Both values are scaled across
  # clones in the dictionary.
  plot_data <- prepare_ranked_clone_dispersion_plot_data(dispersion_table, top_n)
  if (nrow(plot_data) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = "No ranked paired clones available for dispersion components"))
  }

  component_data <- plot_data %>%
    select(
      clone_label,
      umap_mean_distance_scaled,
      hallmark_mean_pathway_sd_scaled
    ) %>%
    pivot_longer(
      cols = -clone_label,
      names_to = "component",
      values_to = "value"
    ) %>%
    mutate(
      component = recode(
        component,
        umap_mean_distance_scaled = "UMAP position",
        hallmark_mean_pathway_sd_scaled = "Hallmark score"
      ),
      component = factor(component, levels = c("UMAP position", "Hallmark score"))
    )

  ggplot(component_data, aes(x = clone_label, y = component, fill = value)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(value), "NA", sprintf("%.2f", value))), size = 4.23) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = 0.5,
      limits = c(0, 1),
      na.value = "grey85",
      name = "Dispersion"
    ) +
    theme_test() +
    theme(axis.title = element_blank()) +
    labs(title = "UMAP and Hallmark dispersion components of top paired TRD+TRG clones")
}
