# Cluster-level diagnostic summaries; these figures do not change removal rules.
save_cluster_marker_dotplot <- function(seurat_obj, marker_sets, cluster_column,
    removed_clusters, prefix, table_dir, save_plot, overwrite = TRUE,
    output_basename = if (grepl("_marker_dotplot_res_", prefix, fixed = TRUE)) prefix else
      paste0(prefix, "_contamination_marker_dotplot")) {
  if (!cluster_column %in% colnames(seurat_obj@meta.data))
    stop("Missing diagnostic cluster column: ", cluster_column)
  # Deduplicate across panels so each gene has a unique x-axis position.
  seen <- character()
  marker_sets <- lapply(marker_sets, function(genes) {
    keep <- setdiff(unique(genes), seen)
    seen <<- union(seen, keep)
    keep
  })
  missing <- setdiff(unlist(marker_sets, use.names = FALSE), rownames(seurat_obj[["RNA"]]))
  if (length(missing)) message("[DOTPLOT] Missing genes: ", paste(missing, collapse = ", "))
  marker_sets <- lapply(marker_sets, intersect, y = rownames(seurat_obj[["RNA"]]))
  marker_sets <- marker_sets[lengths(marker_sets) > 0L]
  if (!length(marker_sets)) {
    message("[SKIP] No diagnostic dotplot markers available for ", prefix)
    return(invisible(NULL))
  }
  # DotPlot reads normalized expression, including TCR genes retained in RNA.
  # Join sample-specific layers if necessary before computing cluster summaries.
  if (inherits(seurat_obj[["RNA"]], "Assay5")) {
    layers <- SeuratObject::Layers(seurat_obj[["RNA"]])
    if (any(table(sub("\\..*$", "", layers)) > 1L))
      seurat_obj <- SeuratObject::JoinLayers(seurat_obj, assay = "RNA")
  }
  plot <- Seurat::DotPlot(seurat_obj, features = marker_sets, assay = "RNA",
    group.by = cluster_column, cols = c("grey90", "#B2182B"), dot.scale = 6) +
    ggplot2::scale_y_discrete(labels = function(ids) ifelse(ids %in% removed_clusters,
      paste0(ids, " [remove]"), ids)) +
    ggplot2::labs(x = NULL, y = paste0("Cluster (", cluster_column, ")"),
      title = paste0(prefix, ": lineage markers by cluster"),
      subtitle = paste0("Dot size: % expressing; color: scaled mean expression",
        if (length(removed_clusters)) "; [remove]: configured removal IDs" else "")) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1),
      strip.text.x = ggplot2::element_text(angle = 0, size = 12),
      legend.position = "bottom", panel.grid.major = ggplot2::element_line(colour = "grey92"))
  data <- plot$data
  data$cluster_column <- cluster_column
  data$selected_for_removal <- as.character(data$id) %in% removed_clusters
  write.csv(data, file.path(table_dir, paste0(output_basename, ".csv")), row.names = FALSE)
  save_plot(plot, output_basename,
    max(14, length(unlist(marker_sets)) * 0.34 + 4),
    max(7, length(unique(data$id)) * 0.38 + 4), overwrite = overwrite, fit = FALSE)
  invisible(data)
}
