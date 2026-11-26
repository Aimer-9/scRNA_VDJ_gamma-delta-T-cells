save_delta_plot_if_available <- function(delta_table, filename, width, height) {
    plot <- make_delta_plot(delta_table, top_n = 10)
    if (is.null(plot)) {
        message("[SKIP] No delta plot data for: ", filename)
        return(invisible(NULL))
    }
    save_plot(plot, filename, width, height, overwrite = force_msh2_plot)
}
