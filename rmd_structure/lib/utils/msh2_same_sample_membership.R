# Same-sample control membership is independent of Naive/Effector display
# labels. Productive TRD recovery is required to classify a cell as negative.
msh2_same_sample_membership <- function(metadata, annotation, marker_sequence,
                                        sample_name = "MSH2_3") {
  if (!all(c("barcode", "sample_name", "cell_type") %in% names(metadata)) ||
      !all(c("barcode", "chain", "cdr3") %in% names(annotation)))
    stop("Missing MSH2 control cell/receptor metadata")
  trd <- annotation[annotation$chain %in% "TRD", , drop = FALSE]
  if ("productive" %in% names(trd)) {
    trd <- trd[tolower(as.character(trd$productive)) %in% c("true", "t", "1"), , drop = FALSE]
  }
  trd <- trd[!is.na(trd$cdr3) & nzchar(as.character(trd$cdr3)), , drop = FALSE]
  positive <- unique(trd$barcode[trd$cdr3 %in% marker_sequence])
  recovered <- unique(trd$barcode)
  barcode <- as.character(metadata$barcode)
  in_sample <- as.character(metadata$sample_name) %in% sample_name
  in_vd1 <- grepl("Vd1", as.character(metadata$cell_type))
  data.frame(cell_id = rownames(metadata), barcode = barcode, sample_name = as.character(metadata$sample_name),
    marker = in_sample & in_vd1 & barcode %in% positive,
    nonmarker = in_sample & in_vd1 & barcode %in% recovered & !barcode %in% positive,
    unknown_TRD = in_sample & in_vd1 & !barcode %in% recovered, stringsAsFactors = FALSE)
}
