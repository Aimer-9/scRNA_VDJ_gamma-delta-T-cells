summarise_top10_label <- function(labels) {
    labels <- as.character(labels)
    labels <- labels[!is.na(labels) & labels != "other_pair"]
    if (length(labels) == 0) {
        return("other_pair")
    }
    labels[1]
}
