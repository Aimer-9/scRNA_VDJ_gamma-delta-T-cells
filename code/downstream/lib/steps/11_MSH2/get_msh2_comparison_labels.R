# Same-sample negatives override state labels; other Naive/Effector references stay separate.
get_msh2_comparison_labels <- function(metadata, marker_barcodes, annotation) {
  membership <- msh2_same_sample_membership(metadata, annotation, msh2_marker_cdr3,
    sample_name = msh2_same_sample_name)
  positive <- as.character(metadata$barcode) %in% marker_barcodes$barcode
  control <- is_nonmarker_control_cell(metadata, marker_barcodes)
  receptor_group <- ifelse(positive, "Marker", ifelse(membership$nonmarker, "Non-Marker",
    ifelse(control, "Control", NA_character_)))
  comparison_group <- ifelse(positive, "Marker", ifelse(membership$nonmarker, "Non-Marker",
    ifelse(as.character(metadata$cell_type) == "Naive Vd1", "Naive",
      ifelse(as.character(metadata$cell_type) == "Effector Vd1", "Effector",
        ifelse(control, "Control",
          ifelse(as.character(metadata$cell_type) == "Pre-activated Vd1", msh2_other_vd1_label, NA_character_))))))
  # No recovered productive TRD in the marker sample cannot establish marker-negative status.
  comparison_group[membership$unknown_TRD] <- NA_character_
  data.frame(cell_id = rownames(metadata), MSH2_marker_cdr3 = receptor_group,
    MSH2_marker_group = comparison_group, unknown_TRD = membership$unknown_TRD,
    stringsAsFactors = FALSE)
}
