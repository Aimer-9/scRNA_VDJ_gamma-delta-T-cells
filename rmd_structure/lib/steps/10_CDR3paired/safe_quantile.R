safe_quantile <- function(values, probability) {
    values <- as.numeric(values)
    values <- values[is.finite(values)]
    if (length(values) == 0) {
        return(NA_real_)
    }
    as.numeric(quantile(values, probability, names = FALSE))
}
