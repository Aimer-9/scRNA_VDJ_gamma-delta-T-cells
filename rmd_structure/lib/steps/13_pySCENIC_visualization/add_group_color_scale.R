add_group_color_scale <- function(plot, group_palette) {
    if (is.null(group_palette) || length(group_palette) == 0L) {
        return(plot)
    }
    plot + scale_color_manual(values = group_palette, drop = FALSE)
}
