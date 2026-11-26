make_paired_cdr3 <- function(annotation) {
  annotation %>%
    select(barcode, chain, cdr3) %>%
    distinct() %>%
    pivot_wider(names_from = chain, values_from = cdr3, values_fn = list) %>%
    split(.$barcode) %>%
    lapply(function(record) {
      trd <- unlist(record$TRD)
      trg <- unlist(record$TRG)
      if (length(trd) == 0 || length(trg) == 0) {
        return(NULL)
      }
      cbind(
        barcode = unique(record$barcode),
        expand.grid(TRD = trd, TRG = trg)
      )
    }) %>%
    bind_rows()
}
