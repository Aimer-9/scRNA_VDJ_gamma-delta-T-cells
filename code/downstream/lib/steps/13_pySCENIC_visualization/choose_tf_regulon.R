choose_tf_regulon <- function(auc_matrix, tf = "SOX4") {
  regulon_index <- tibble(
    regulon = rownames(auc_matrix),
    tf_symbol = get_regulon_tf(rownames(auc_matrix)),
    positive = grepl("\\(\\+\\)$", rownames(auc_matrix)),
    extended = grepl("_extended", rownames(auc_matrix))
  ) %>%
    filter(tf_symbol == tf) %>%
    arrange(desc(positive), extended, regulon)

  if (nrow(regulon_index) == 0L) {
    return(NA_character_)
  }
  regulon_index$regulon[[1]]
}
