is_ggplot_object <- function(plot) {
    inherits(plot, "ggplot") || inherits(plot, "ggplot2::ggplot")
}
