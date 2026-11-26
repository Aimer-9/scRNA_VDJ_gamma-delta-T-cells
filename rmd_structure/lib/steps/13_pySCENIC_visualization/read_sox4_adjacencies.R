read_sox4_adjacencies <- function(adj_tsv) {
    if (!file.exists(adj_tsv) || file.info(adj_tsv)$size == 0) {
        return(tibble(target = character(), importance = numeric(), source = character()))
    }
    adj <- suppressMessages(readr::read_tsv(adj_tsv, show_col_types = FALSE))
    tf_col <- intersect(c("TF", "tf", "regulator", "source"), colnames(adj))[1]
    target_col <- intersect(c("target", "Target", "gene", "Gene"), colnames(adj))[1]
    importance_col <- intersect(c("importance", "weight", "score"), colnames(adj))[1]
    if (is.na(tf_col) || is.na(target_col)) {
        message("[SKIP] Could not identify TF/target columns in ", adj_tsv)
        return(tibble(target = character(), importance = numeric(), source = character()))
    }
    if (is.na(importance_col)) {
        adj$importance <- 1
        importance_col <- "importance"
    }
    adj %>% filter(.data[[tf_col]] == "SOX4") %>% transmute(target = as.character(.data[[target_col]]),
        importance = as.numeric(.data[[importance_col]]), source = "adjacencies_tsv") %>% filter(!is.na(target),
        target != "SOX4")
}
