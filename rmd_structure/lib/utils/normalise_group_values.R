# Definitions only. Analysis choices are supplied by the per-step scope.
normalise_group_values <- function(values) {
    values <- as.character(values)
    values[!is.na(values) & values == "Naive"] <- "Unexpanded"
    values
}
