safe_median <- function(values) {
    values <- as.numeric(values)
    values <- values[is.finite(values)]
    if (length(values) == 0) {
        return(NA_real_)
    }
    median(values)
}
