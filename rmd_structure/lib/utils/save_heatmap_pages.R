save_heatmap_pages <- function(heatmaps, filename, width, height, overwrite = FALSE, orientation = "auto") {
    if (!length(heatmaps))
        return(invisible(NULL))
    if (length(heatmaps) == 1L) {
        return(save_heatmap(heatmaps[[1]], filename, width, height, overwrite = overwrite, orientation = orientation))
    }
    if (all(vapply(heatmaps, is_ggplot_object, logical(1)))) {
        return(save_combined_plots(heatmaps, filename, width, height, overwrite = overwrite, orientation = orientation))
    }
    if (any(vapply(heatmaps, is_ggplot_object, logical(1)))) {
        stop("Cannot combine ggplot and ComplexHeatmap objects in one figure.", call. = FALSE)
    }
    size <- fit_publication_size(width, height, orientation)
    combined_heatmap <- Reduce(function(left, right) ComplexHeatmap::`%v%`(left, right), heatmaps)
    save_heatmap(combined_heatmap, filename, size[["width"]], size[["height"]] * length(heatmaps), overwrite = overwrite,
        orientation = orientation, fit = FALSE)
}
