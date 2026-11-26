save_plot <- function(plot, filename, width, height, dpi = 300, overwrite = FALSE, orientation = "auto",
    fit = TRUE) {
    output_paths <- publication_output_paths(filename)
    if (!overwrite && skip_existing_output(output_paths, "publication plot")) {
        return(invisible(NULL))
    }
    size <- if (fit)
        fit_publication_size(width, height, orientation)
    else c(width = width, height = height)
    write_publication_plot(plot, output_paths, size[["width"]], size[["height"]], dpi)
}
