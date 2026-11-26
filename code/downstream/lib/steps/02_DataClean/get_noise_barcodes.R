get_noise_barcodes <- function(annotation_stat) {
  list(
    trd = annotation_stat %>%
      filter(trd > max_trd_chains) %>%
      pull(barcode),
    trg = annotation_stat %>%
      filter(trg > max_trg_chains) %>%
      pull(barcode)
  )
}
