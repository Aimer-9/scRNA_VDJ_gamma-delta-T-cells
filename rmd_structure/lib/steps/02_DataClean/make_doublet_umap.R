# Match class colors and score limits across the before/after receptor views.
make_doublet_umap <- function(seurat_obj, title, score_limits) {
  panels <- lapply(c("scDblFinder.class", "scDblFinder.score"), function(variable) {
    plots <- SeuratExtend::DimPlot2(seurat_obj, reduction = "umap.unintegrated",
      group.by = variable, label = FALSE, combine = FALSE, load.cols = FALSE,
      cols = stats::setNames(list(NULL), variable))
    plot <- plots[[1L]] + ggplot2::coord_fixed()
    if (variable == "scDblFinder.class") {
      plot <- plot + ggplot2::scale_colour_manual(
        values = c(singlet = "#4DAF4A", doublet = "#E41A1C"), drop = FALSE)
    } else {
      plot <- plot + ggplot2::scale_colour_viridis_c(limits = score_limits) +
        ggplot2::guides(colour = ggplot2::guide_colourbar(
          barwidth = grid::unit(5, "cm"), barheight = grid::unit(0.4, "cm")))
    }
    plot
  })
  patchwork::wrap_plots(panels, nrow = 1, guides = "keep") +
    patchwork::plot_annotation(title = title) & ggplot2::theme(legend.position = "bottom")
}
