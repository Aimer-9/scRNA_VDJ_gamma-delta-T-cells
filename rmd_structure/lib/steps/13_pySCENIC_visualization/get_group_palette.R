get_group_palette <- function(group_by, group_values) {
    group_values <- unique(as.character(group_values))
    if (group_by == "cell_type" && exists("color_celltype", inherits = TRUE)) {
        palette <- get("color_celltype", inherits = TRUE)
    }
    else if (group_by == "group" && exists("color_group", inherits = TRUE)) {
        palette <- get("color_group", inherits = TRUE)
    }
    else if (group_by == "sample_name" && exists("color_sample_name", inherits = TRUE)) {
        palette <- get("color_sample_name", inherits = TRUE)
    }
    else {
        return(NULL)
    }
    palette[intersect(names(palette), group_values)]
}
