save_heatmap <- function(heatmap, filename, width, height, overwrite = FALSE, orientation = "auto", fit = TRUE) {
    output_paths <- publication_output_paths(filename)
    if (!overwrite && skip_existing_output(output_paths, "publication heatmap")) {
        return(invisible(NULL))
    }
    if (is_ggplot_object(heatmap)) {
        save_plot(heatmap, filename, width, height, overwrite = overwrite, orientation = orientation,
            fit = fit)
        return(invisible(NULL))
    }
    size <- if (fit)
        fit_publication_size(width, height, orientation)
    else c(width = width, height = height)
    set_publication_heatmap_options()
    for (index in seq_along(output_paths)) {
        if (index == 1)
            grDevices::png(output_paths[[index]], width = size[["width"]], height = size[["height"]],
                units = "in", res = 300)
        if (index == 2)
            publication_pdf_device()(output_paths[[index]], width = size[["width"]], height = size[["height"]],
                family = publication_pdf_family())
        if (index == 3)
            grDevices::svg(output_paths[[index]], width = size[["width"]], height = size[["height"]],
                family = publication_font_family())
        ComplexHeatmap::draw(heatmap)
        grDevices::dev.off()
    }
}
