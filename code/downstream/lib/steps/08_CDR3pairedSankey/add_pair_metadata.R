add_pair_metadata <- function(paired_cdr3, annotation) {
  cell_metadata <- annotation %>%
    select(barcode, group, sample_name, cell_type) %>%
    distinct()
  paired_cdr3 %>%
    merge(cell_metadata, by = "barcode") %>%
    distinct()
}
