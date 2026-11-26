# Handle factor, list and S4 metadata consistently when matching sample/cluster IDs.
as_plain_character <- function(x) {
    if (is.null(x)) {
        return(character())
    }
    if (is.data.frame(x) || is.matrix(x)) {
        x <- x[, 1]
    }
    if (is.list(x)) {
        x <- unlist(x, use.names = FALSE)
    }
    if (isS4(x)) {
        s4_vector <- tryCatch(as.vector(x), error = function(e) NULL)
        if (!is.null(s4_vector) && !isS4(s4_vector)) {
            return(as_plain_character(s4_vector))
        }
        s4_names <- tryCatch(names(x), error = function(e) NULL)
        if (!is.null(s4_names)) {
            return(as_plain_character(s4_names))
        }
        stop("Cannot coerce S4 object of class ", paste(class(x), collapse = "/"), " to a character vector.",
            call. = FALSE)
    }
    as.character(x)
}
