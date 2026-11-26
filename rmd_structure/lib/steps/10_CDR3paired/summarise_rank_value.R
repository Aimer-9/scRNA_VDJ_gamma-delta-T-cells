summarise_rank_value <- function(rank_values) {
    rank_values <- suppressWarnings(as.numeric(rank_values))
    if (all(is.na(rank_values))) {
        return(NA_integer_)
    }
    as.integer(min(rank_values, na.rm = TRUE))
}
