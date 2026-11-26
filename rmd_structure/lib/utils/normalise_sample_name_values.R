normalise_sample_name_values <- function(values) {
    sub("^Naive_", "Unexpanded_", as.character(values))
}
