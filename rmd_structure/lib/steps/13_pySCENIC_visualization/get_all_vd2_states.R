get_all_vd2_states <- function(cell_types, preferred_states = zol_foxp3_vd2_states) {
    all_states <- unique(as.character(cell_types))
    all_states <- all_states[!is.na(all_states) & grepl("Vd2", all_states)]
    if (length(all_states) == 0L) {
        return(character())
    }
    if (exists("cell_type_levels", inherits = TRUE)) {
        level_order <- get("cell_type_levels", inherits = TRUE)
        ordered_states <- level_order[level_order %in% all_states]
        ordered_states <- c(ordered_states, setdiff(all_states, ordered_states))
    }
    else {
        ordered_states <- sort(all_states)
    }
    c(preferred_states[preferred_states %in% ordered_states], setdiff(ordered_states, preferred_states))
}
