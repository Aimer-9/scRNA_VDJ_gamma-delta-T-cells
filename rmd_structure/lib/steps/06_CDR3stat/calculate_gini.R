calculate_gini <- function(x) {
    x <- sort(as.numeric(x))
    n <- length(x)
    total <- sum(x)
    if (n == 0 || total == 0) {
        return(NA_real_)
    }
    if (n == 1) {
        return(0)
    }
    sum((2 * seq_len(n) - n - 1) * x)/(n * total)
}
