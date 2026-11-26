get_regulon_tf <- function(regulons) {
    sub("_extended$", "", sub("\\(.*$", "", regulons))
}
