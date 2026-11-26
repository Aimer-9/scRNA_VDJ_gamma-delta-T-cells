make_sequence_logo <- function(annotation, chain_name, cdr3_length, cell_types, title) {
  cdr3_values <- annotation %>%
    mutate(cdr3_length = nchar(cdr3)) %>%
    filter(
      chain == chain_name,
      cdr3_length == !!cdr3_length,
      cell_type %in% cell_types
    ) %>%
    pull(cdr3)

  if (length(cdr3_values) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = paste(title, "(no sequences)")))
  }

  ggseqlogo(cdr3_values,
    method = "bits",
    seq_type = "aa"
  ) +
    ggtitle(title)
}
