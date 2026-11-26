save_waterfall_plots <- function(scores, seurat_obj, comparisons) {
  present_comparisons <- get_present_comparisons(seurat_obj, comparisons)
  if (length(present_comparisons) == 0) {
    stop("None of the configured Vd1/Vd2 comparisons are present in cell_type metadata.", call. = FALSE)
  }

  plots <- imap(present_comparisons, function(comparison, comparison_name) {
    plot <- call_seuratextend_waterfall(
      seurat_obj = seurat_obj,
      scores = scores,
      comparison = comparison,
      comparison_name = comparison_name
    )
    save_plot(plot, paste0("waterfall_", comparison_name), waterfall_width, waterfall_height, overwrite = force_vd1_vs_vd2_plot)
    plot
  })

  save_combined_plots(
    plots,
    "waterfall_vd1_vd2_hallmark_comparisons",
    waterfall_width,
    waterfall_height,
    overwrite = force_vd1_vs_vd2_plot,
    orientation = "portrait"
  )
  plots
}
