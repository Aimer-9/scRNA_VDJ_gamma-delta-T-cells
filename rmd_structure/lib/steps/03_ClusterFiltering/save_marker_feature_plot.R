# Plot only available marker genes, with fixed coordinates and one combined
# canvas. Increase its height for extra rows instead of splitting the figure.
save_marker_feature_plot <- function(seurat_obj, features, title, filename, width, height, ncol = 4) {
    seurat_obj <- join_assay_layers_if_needed(seurat_obj)
    present_features <- unique(features[in_character_set(features, rownames(seurat_obj))])
    missing_features <- setdiff(features, present_features)
    if (length(missing_features) > 0) {
        message("[SKIP] Missing marker feature(s) for ", title, ": ", paste(missing_features, collapse = ", "))
    }
    if (length(present_features) == 0) {
        message("[SKIP] No marker features available for ", title)
        return(invisible(FALSE))
    }
    umap_limits <- get_umap_coordinate_limits(seurat_obj)
    plot_columns <- if (is.null(ncol))
        3
    else min(ncol, 3)
    marker_plots <- SeuratExtend::DimPlot2(seurat_obj, features = present_features, reduction = "umap.unintegrated",
        theme = NoAxes(), combine = FALSE)
    marker_plots <- lapply(marker_plots, function(plot) {
        add_fixed_umap_coordinates(plot, xlim = umap_limits$xlim, ylim = umap_limits$ylim)
    })
    marker_plot <- if (length(marker_plots) == 1L) {
        marker_plots[[1]]
    }
    else {
        patchwork::wrap_plots(plotlist = marker_plots, ncol = plot_columns)
    }
    if (inherits(marker_plot, "patchwork")) {
        marker_plot <- marker_plot + plot_annotation(title = title)
    }
    else {
        marker_plot <- marker_plot + labs(title = title)
    }
    plot_rows <- ceiling(length(present_features)/plot_columns)
    save_plot(marker_plot, filename, width, max(height, plot_rows * width/plot_columns), overwrite = force_cluster_filtering_plot,
        orientation = "landscape", fit = FALSE)
    invisible(TRUE)
}
