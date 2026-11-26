# Binary receptor flags: grey negatives, bright positives drawn last in every panel.
plot_v_gene_presence_umaps <- function(seurat_obj, features = c("Vd1", "Vd2", "Vg9", "Vg4"),
    colors = c("false" = "#D3D3D3", "true" = "#FF4B1F"), ncol = 2) {
  # Relabel only this plotting copy; stored metadata keeps its true/false flags.
  display_labels <- c("false" = "Not detected", "true" = "Detected")
  display_colors <- setNames(unname(colors[names(display_labels)]), unname(display_labels))
  panel_titles <- c(Vd1 = "Vδ1", Vd2 = "Vδ2", Vg9 = "Vγ9", Vg4 = "Vγ4")
  for (feature in features) {
    values <- tolower(as.character(get_metadata_vector(seurat_obj, feature)))
    if (any(!is.na(values) & !values %in% c("false", "true")))
      stop("V-gene presence metadata must be true/false: ", feature)
    seurat_obj@meta.data[[feature]] <- factor(values, levels = names(display_labels), labels = unname(display_labels))
  }
  plots <- SeuratExtend::DimPlot2(seurat_obj, group.by = features,
    reduction = "umap.unintegrated", cols = display_colors, load.cols = FALSE,
    order = c(discrete = TRUE, continuous = TRUE),
    shuffle = c(discrete = FALSE, continuous = FALSE),
    theme = Seurat::NoAxes(), label = FALSE, box = FALSE, label.color = "black",
    repel = FALSE, ncol = ncol, combine = FALSE, na.value = colors[["false"]])
  limits <- get_umap_coordinate_limits(seurat_obj)
  plots <- lapply(seq_along(plots), function(i) {
    title <- if (features[i] %in% names(panel_titles)) panel_titles[[features[i]]] else features[i]
    add_fixed_umap_coordinates(plots[[i]], xlim = limits$xlim, ylim = limits$ylim) +
      ggplot2::labs(title = title, color = "VDJ detection")
  })
  if (length(plots) == 1L) return(plots[[1]])
  patchwork::wrap_plots(plotlist = plots, ncol = ncol)
}
