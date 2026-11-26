publication_output_paths <- function(filename) {
    file.path(figure_dir, paste0(filename, c(".png", ".pdf", ".svg")))
}
