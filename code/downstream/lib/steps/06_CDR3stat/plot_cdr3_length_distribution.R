plot_cdr3_length_distribution <- function(annotation, chain_name, group_column = "sample_name") {
  group_column <- match.arg(group_column, c("sample_name", "cell_type"))
  chain_label <- ifelse(chain_name == "TRD", "CDR3δ", "CDR3γ")
  zoom_xlim <- if (chain_name == "TRD") c(14, 20) else c(12, 18)
  dashed_lines <- if (chain_name == "TRD") c(16, 18) else 16
  solid_lines <- if (chain_name == "TRD") 19 else 13

  plot_data <- summarise_cdr3_lengths(annotation, group_column = group_column) %>%
    filter(trd_type %in% c("Vd1", "Vd2"), chain == chain_name)

  palette <- if (group_column == "sample_name") color_group else color_celltype
  plot_data$plot_group <- if (group_column == "sample_name")
    factor(as.character(plot_data$group), levels = group_levels) else
    factor(as.character(plot_data$cell_type), levels = cell_type_levels)
  plot_data$line_id <- as.character(plot_data[[group_column]])
  plot_data <- plot_data[!is.na(plot_data$plot_group), , drop = FALSE]

  if (nrow(plot_data) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = paste(chain_label, "length distribution: no data")))
  }

  peak_data <- plot_data %>%
    group_by(trd_type, line_id, plot_group) %>%
    slice_max(order_by = prop, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(
      peak_label = paste0(cdr3_length, " aa\n", sprintf("%.1f%%", prop))
    )

  base_plot <- ggplot(plot_data, aes(cdr3_length, prop, color = plot_group, group = line_id)) +
    geom_line(linewidth = 0.5, aes(linetype = trd_type)) +
    geom_point(
      data = peak_data,
      aes(cdr3_length, prop, fill = plot_group),
      inherit.aes = FALSE,
      shape = 21,
      color = "black",
      size = 2.4,
      stroke = 0.25
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "white")
    ) +
    scale_color_manual(values = palette, drop = group_column == "cell_type") +
    scale_fill_manual(values = palette, drop = group_column == "cell_type", guide = "none") +
    geom_vline(xintercept = dashed_lines, linetype = "dashed") +
    geom_vline(xintercept = solid_lines, linetype = "solid") +
    labs(
      title = paste(chain_label, if (group_column == "cell_type")
        "length distribution by cell type" else "length distribution by productive TRDV1/TRDV2 calls"),
      x = "CDR3 length (aa)",
      y = "Productive contig proportion (%)"
    )

  full_plot <- base_plot +
    facet_wrap(~trd_type, ncol = 1, scales = "free_y",
      labeller = labeller(trd_type = c(Vd1 = "Vδ1", Vd2 = "Vδ2"))) +
    labs(subtitle = if (group_column == "sample_name") "Full length range; one line per sample" else
      "Full range; matching Vδ cell types and VDJ calls; one line per cell type",
      color = if (group_column == "sample_name") "Culture" else "Cell type", linetype = "VDJ lineage")

  zoom_data <- filter(plot_data, cdr3_length >= zoom_xlim[1], cdr3_length <= zoom_xlim[2])
  zoom_peak_data <- peak_data %>%
    filter(cdr3_length >= zoom_xlim[1], cdr3_length <= zoom_xlim[2])
  zoom_plot <- ggplot(zoom_data, aes(cdr3_length, prop, color = plot_group, group = line_id)) +
    geom_line(linewidth = 0.7, aes(linetype = trd_type)) +
    geom_point(
      data = zoom_peak_data,
      aes(cdr3_length, prop, fill = plot_group),
      inherit.aes = FALSE,
      shape = 21,
      color = "black",
      size = 3,
      stroke = 0.3
    ) +
    geom_text(
      data = zoom_peak_data,
      aes(cdr3_length, prop, label = peak_label),
      inherit.aes = FALSE,
      size = 4.23,
      vjust = -0.45,
      check_overlap = TRUE
    ) +
    geom_vline(xintercept = dashed_lines, linetype = "dashed") +
    geom_vline(xintercept = solid_lines, linetype = "solid") +
    scale_color_manual(values = palette, drop = group_column == "cell_type") +
    scale_fill_manual(values = palette, drop = group_column == "cell_type", guide = "none") +
    scale_x_continuous(breaks = sort(unique(c(
      seq(zoom_xlim[1], zoom_xlim[2], by = 2), dashed_lines, solid_lines
    )))) +
    facet_wrap(~trd_type, ncol = 1, scales = "free_y",
      labeller = labeller(trd_type = c(Vd1 = "Vδ1", Vd2 = "Vδ2"))) +
    coord_cartesian(xlim = zoom_xlim) +
    theme_bw() +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "white")
    ) +
    labs(
      subtitle = paste0("Peak-focused window: ", zoom_xlim[1], "-", zoom_xlim[2], " aa"),
      x = "CDR3 length (aa)",
      y = "Productive contig proportion (%)"
    )

  full_plot <- full_plot + theme(legend.position = "right")
  full_plot / zoom_plot + plot_layout(heights = c(2, 1))
}
