save_heatmap_pair <- function(trd_heatmap, trg_heatmap, filename, width, height, ht_gap_mm, overwrite = FALSE) {
    output_paths <- file.path(figure_dir, paste0(filename, c(".png", ".pdf", ".svg")))
    if (output_files_exist(output_paths) && !overwrite) {
        message("[SKIP] Existing heatmap pair: ", paste(output_paths, collapse = ", "))
        return(invisible(NULL))
    }
    else if (output_files_exist(output_paths) && overwrite) {
        message("[FORCE] Rebuilding heatmap pair: ", paste(output_paths, collapse = ", "))
    }
    size <- fit_publication_size(width, height)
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
        ComplexHeatmap::draw(trd_heatmap + trg_heatmap, ht_gap = unit(ht_gap_mm, "mm"))
        grDevices::dev.off()
    }
}
