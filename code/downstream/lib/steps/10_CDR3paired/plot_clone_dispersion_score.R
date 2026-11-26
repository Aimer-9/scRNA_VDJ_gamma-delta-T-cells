plot_clone_dispersion_score <- function(dispersion_table, top_n = top_rank_n) {
  # Overall dispersion_score averages two dimensions: scaled UMAP spread and
  # scaled Hallmark pathway-score spread. Higher values indicate a clone whose
  # cells are more spatially and functionally dispersed.
  plot_data <- prepare_ranked_clone_dispersion_plot_data(dispersion_table, top_n)
  if (nrow(plot_data) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = "No ranked paired clones available for dispersion plot"))
  }
  clone_label_colors <- setNames(
    colors_rank_pair[seq_len(top_n)],
    paste0("R", seq_len(top_n))
  )

  ggplot(plot_data, aes(x = clone_label, y = dispersion_score, fill = clone_label)) +
    geom_col(color = "white", width = 0.8) +
    geom_text(aes(label = paste0("n=", n_cells)), vjust = -0.35, size = 4.23) +
    scale_fill_manual(values = clone_label_colors, drop = FALSE, guide = "none") +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.12))) +
    theme_test() +
    xlab("Top paired TRD+TRG clone rank") +
    ylab("Dispersion Score") +
    labs(title = "UMAP and Hallmark dispersion of top paired TRD+TRG clones")
}
