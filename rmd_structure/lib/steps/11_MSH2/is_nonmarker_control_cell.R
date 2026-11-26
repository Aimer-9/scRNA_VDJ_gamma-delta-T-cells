# Control references are restricted to the configured cultures, outside the marker sample.
is_nonmarker_control_cell <- function(metadata, marker_barcodes) {
  is_vd1_cell(metadata$cell_type) &
    !(metadata$barcode %in% marker_barcodes$barcode) &
    !(as.character(metadata$sample_name) %in% msh2_same_sample_name) &
    tolower(as.character(metadata$group)) %in% tolower(nonmarker_control_groups)
}
