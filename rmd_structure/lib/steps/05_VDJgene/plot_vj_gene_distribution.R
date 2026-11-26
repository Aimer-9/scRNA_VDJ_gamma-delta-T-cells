plot_vj_gene_distribution <- function(vj_summary, chain_name, height_title) {
  data <- dplyr::filter(vj_summary, chain == chain_name) |>
    dplyr::arrange(dplyr::desc(per))
  ggplot2::ggplot(data, ggplot2::aes(x = v_gene, y = j_gene, size = per, group = group)) +
    ggplot2::geom_point(ggplot2::aes(color = group), alpha = 0.7,
      position = ggplot2::position_dodge(vdj_gene_dodge_width)) +
    vdj_bubble_size_scale(vdj_gene_point_size_range) +
    ggplot2::scale_color_manual(values = color_group) +
    ggplot2::scale_x_discrete(labels = format_vdj_segment_labels,
      expand = ggplot2::expansion(add = vdj_gene_axis_padding)) +
    ggplot2::scale_y_discrete(labels = format_vdj_segment_labels,
      expand = ggplot2::expansion(add = vdj_gene_axis_padding)) +
    ggplot2::theme_bw(base_size = 12) + vdj_bubble_legend() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(4, 4, 4, 4)) +
    ggplot2::labs(title = height_title, x = "V segment", y = "J segment",
      size = "Percentage (%)", color = "")
}
