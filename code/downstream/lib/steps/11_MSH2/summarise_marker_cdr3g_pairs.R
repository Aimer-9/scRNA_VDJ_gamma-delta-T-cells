summarise_marker_cdr3g_pairs <- function(marker_pairs, marker_cdr3) {
  if (nrow(marker_pairs) == 0) {
    return(tibble(
      rank = integer(),
      CDR3g = character(),
      CDR3d = character(),
      n = integer(),
      percent = numeric()
    ))
  }
  marker_pairs %>%
    dplyr::count(CDR3g, name = "n") %>%
    arrange(desc(n), CDR3g) %>%
    mutate(
      rank = row_number(),
      percent = n / sum(n) * 100,
      CDR3d = marker_cdr3
    ) %>%
    select(rank, CDR3g, CDR3d, n, percent)
}
