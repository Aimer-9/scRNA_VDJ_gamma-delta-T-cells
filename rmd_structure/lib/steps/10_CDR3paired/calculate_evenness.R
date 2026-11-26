calculate_evenness <- function(values) {
    counts <- table(values, useNA = "no")
    if (length(counts) <= 1 || sum(counts) == 0) {
        return(0)
    }
    calculate_entropy(values)/log(length(counts))
}
