get_noise_cdr3_pool <- function(annotation, barcodes, chain_name) {
  annotation %>%
    filter(barcode %in% barcodes & chain == chain_name) %>%
    pull(cdr3) %>%
    unique()
}
