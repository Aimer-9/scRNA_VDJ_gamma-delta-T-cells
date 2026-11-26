plot_vd2_effector_dotplot <- function(dotplot_data) {
  ggplot(dotplot_data, aes(group, tf)) +
    geom_point(aes(size = percent_active, color = mean_auc)) +
    scale_color_viridis_c(option = "plasma") +
    scale_size(range = c(1.5, 8)) +
    theme_bw() +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1),
      axis.text.y = element_text(face = "bold"),
      panel.grid = element_line(linewidth = 0.2, color = "grey90")
    ) +
    labs(
      title = "Regulon activity in ZOL/PAN effector Vd2 states",
      subtitle = "Curated TFs are prioritized, with top variable regulons added from the all-cell pySCENIC result",
      color = "Mean AUC",
      size = "% above median"
    )
}
