rescale_dispersion_metric <- function(values) {
    values <- as.numeric(values)
    finite_values <- values[is.finite(values)]
    if (length(finite_values) == 0) {
        return(rep(NA_real_, length(values)))
    }
    value_range <- range(finite_values)
    if (value_range[1] == value_range[2]) {
        return(ifelse(is.finite(values), 0, NA_real_))
    }
    (values - value_range[1])/(value_range[2] - value_range[1])
}
