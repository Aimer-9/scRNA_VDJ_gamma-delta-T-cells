validate_join_key <- function(data, key, label, require_unique = FALSE) {
    if (!key %in% colnames(data)) {
        stop(label, " is missing required join key `", key, "`. Available columns: ", paste(colnames(data),
            collapse = ", "), call. = FALSE)
    }
    if (anyNA(data[[key]]) || any(data[[key]] == "")) {
        stop(label, " contains missing or empty `", key, "` values.", call. = FALSE)
    }
    if (require_unique && anyDuplicated(data[[key]])) {
        duplicates <- unique(data[[key]][duplicated(data[[key]])])
        stop(label, " contains duplicated `", key, "` values: ", paste(duplicates, collapse = ", "),
            call. = FALSE)
    }
    invisible(data)
}
