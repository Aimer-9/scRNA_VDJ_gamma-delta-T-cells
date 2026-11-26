get_marker_barcodes <- function(annotation, marker_cdr3) {
    annotation %>% dplyr::filter(cdr3 == marker_cdr3) %>% dplyr::distinct(barcode, sample_name, group,
        cell_type, chain, cdr3)
}
