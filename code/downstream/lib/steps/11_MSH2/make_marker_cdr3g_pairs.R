make_marker_cdr3g_pairs <- function(annotation, marker_cells, marker_cdr3) {
  marker_barcodes <- unique(marker_cells$barcode)
  if (length(marker_barcodes) == 0) {
    return(tibble(
      barcode = character(),
      CDR3d = character(),
      CDR3g = character(),
      sample_name = character(),
      group = character(),
      cell_type = character()
    ))
  }
  pair_records <- annotation %>%
    filter(barcode %in% marker_barcodes, chain %in% c("TRD", "TRG")) %>%
    distinct(barcode, chain, cdr3) %>%
    pivot_wider(names_from = chain, values_from = cdr3, values_fn = list) %>%
    split(.$barcode) %>%
    lapply(function(record) {
      trd <- unlist(record$TRD)
      trg <- unlist(record$TRG)
      if (length(trd) == 0 || length(trg) == 0 || !marker_cdr3 %in% trd) {
        return(NULL)
      }
      tibble(
        barcode = unique(record$barcode),
        CDR3d = marker_cdr3,
        CDR3g = trg
      )
    }) %>%
    bind_rows()

  if (nrow(pair_records) == 0) {
    return(tibble(
      barcode = character(),
      CDR3d = character(),
      CDR3g = character(),
      sample_name = character(),
      group = character(),
      cell_type = character()
    ))
  }

  pair_records %>%
    left_join(
      marker_cells %>% distinct(barcode, sample_name, group, cell_type),
      by = "barcode"
    ) %>%
    distinct()
}
