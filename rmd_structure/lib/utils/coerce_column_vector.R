coerce_column_vector <- function(data, column, fallback = NULL) {
    if (!in_character_set(column, colnames(data))) {
        if (is.null(fallback)) {
            stop("Missing column: ", column, call. = FALSE)
        }
        return(as_plain_character(fallback))
    }
    value <- data[[column]]
    as_plain_character(value)
}
