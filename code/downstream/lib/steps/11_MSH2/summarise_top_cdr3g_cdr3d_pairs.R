summarise_top_cdr3g_cdr3d_pairs <- function(annotation, marker_cdr3g_summary, top_n = 10) {
  if (nrow(marker_cdr3g_summary) == 0) {
    return(tibble(
      rank = integer(),
      CDR3g = character(),
      CDR3d = character(),
      n = integer(),
      percent = numeric()
    ))
  }
  top_cdr3g <- marker_cdr3g_summary %>%
    arrange(rank) %>%
    slice_head(n = 1) %>%
    pull(CDR3g)

  pair_records <- annotation %>%
    filter(chain %in% c("TRD", "TRG"), !is.na(cdr3), cdr3 != "") %>%
    distinct(barcode, chain, cdr3) %>%
    pivot_wider(names_from = chain, values_from = cdr3, values_fn = list) %>%
    split(.$barcode) %>%
    lapply(function(record) {
      trd <- unlist(record$TRD)
      trg <- unlist(record$TRG)
      if (length(trd) == 0 || length(trg) == 0 || !top_cdr3g %in% trg) {
        return(NULL)
      }
      tibble(
        barcode = unique(record$barcode),
        CDR3g = top_cdr3g,
        CDR3d = trd
      )
    }) %>%
    bind_rows()

  if (nrow(pair_records) == 0) {
    return(tibble(
      rank = integer(),
      CDR3g = character(),
      CDR3d = character(),
      n = integer(),
      percent = numeric()
    ))
  }

  pair_records %>%
    distinct(barcode, CDR3g, CDR3d) %>%
    dplyr::count(CDR3g, CDR3d, name = "n") %>%
    arrange(desc(n), CDR3d) %>%
    mutate(
      rank = row_number(),
      percent = n / sum(n) * 100
    ) %>%
    slice_head(n = top_n)
}
