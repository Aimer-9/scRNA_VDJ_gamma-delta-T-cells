get_logo_grid_height <- function(logo_set) {
    max(logo_min_height, length(logo_set$groups) * logo_height_per_group)
}
