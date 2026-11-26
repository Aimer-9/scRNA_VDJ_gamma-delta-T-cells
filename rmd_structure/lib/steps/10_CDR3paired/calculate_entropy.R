calculate_entropy <- function(values) {
    counts <- table(values, useNA = "no")
    if (length(counts) == 0 || sum(counts) == 0) {
        return(NA_real_)
    }
    proportions <- as.numeric(counts)/sum(counts)
    -sum(proportions * log(proportions))
}
