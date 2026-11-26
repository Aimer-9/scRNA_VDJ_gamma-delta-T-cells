get_single_pair_records <- function(paired_cdr3) {
    single_barcodes <- paired_cdr3 %>% distinct(barcode, TRD, TRG) %>% group_by(barcode) %>% tally() %>%
        filter(n == 1) %>% pull(barcode)
    paired_cdr3 %>% filter(barcode %in% single_barcodes) %>% distinct(barcode, TRD, TRG, .keep_all = TRUE)
}
