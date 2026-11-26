save_productive_recovery_figures <- function(annotation, metadata, table_dir, overwrite = TRUE,
    group_colors = NULL,
    recovery_colors = c(Either = "#a5a5a5", TRD = "#1f77b4", TRG = "#ff7f0e", Both = "#2ca02c")) {
  summary <- summarise_productive_recovery(annotation, metadata)
  write.csv(summary, file.path(table_dir, "1_ReadData_productive_recovery_by_sample.csv"), row.names = FALSE)
  sample_counts <- productive_bar_counts(annotation, metadata, "sample_name")
  group_counts <- productive_bar_counts(annotation, metadata, "group")
  write.csv(sample_counts, file.path(table_dir, "1_ReadData_productivity_counts_by_sample.csv"), row.names = FALSE)
  write.csv(group_counts, file.path(table_dir, "1_ReadData_productivity_counts_by_group.csv"), row.names = FALSE)
  save_plot(make_productive_count_plot(sample_counts), "sample_productive", 16,
    max(9, length(unique(metadata$sample_name)) * 0.5), overwrite = overwrite, fit = FALSE)
  save_plot(make_productive_count_plot(group_counts), "group_productive", 16, 8,
    overwrite = overwrite, fit = FALSE)
  recovery <- tidyr::pivot_longer(summary, c("percent_TRD", "percent_TRG", "percent_either", "percent_both"),
    names_to = "type", values_to = "percent")
  recovery$type <- factor(recovery$type, levels = c("percent_either", "percent_TRD", "percent_TRG", "percent_both"),
    labels = c("Either", "TRD", "TRG", "Both"))
  p <- ggplot2::ggplot(recovery, ggplot2::aes(x = sample_name, y = percent, fill = type)) +
    ggplot2::geom_col(position = "dodge") + ggplot2::coord_flip() +
    ggplot2::facet_wrap(~group, scales = "free_y", nrow = 2, ncol = 3) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::scale_fill_manual(values = recovery_colors) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::labs(x = NULL, y = "GEX cells with productive contigs (%)", fill = "Productive chain",
      subtitle = "Denominator: all included GEX cells before receptor filtering") +
    ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  save_plot(p, "VDJ_contig_percentage_per_sample_barplot", 15, 10, overwrite = overwrite, fit = FALSE)
  invisible(summary)
}
