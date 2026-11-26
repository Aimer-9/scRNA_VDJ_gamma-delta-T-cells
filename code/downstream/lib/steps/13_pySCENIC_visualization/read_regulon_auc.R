# Read the two pySCENIC loom attributes needed for downstream visualization.
# pySCENIC stores RegulonsAUC as a compound HDF5 field in common loom outputs,
# but hdf5r can expose it as a data frame, matrix, or named list depending on
# package/HDF5 versions. All supported representations are normalized here.
#
# Returned orientation is always:
#   rows    = regulons
#   columns = cells
read_regulon_auc <- function(loom_path) {
  validate_hdf5_signature(loom_path)
  loom <- H5File$new(loom_path, mode = "r")
  on.exit(loom$close_all(), add = TRUE)

  if (!loom$exists("col_attrs/CellID")) {
    stop("Loom is missing /col_attrs/CellID: ", loom_path, call. = FALSE)
  }
  if (!loom$exists("col_attrs/RegulonsAUC")) {
    stop("Loom is missing /col_attrs/RegulonsAUC: ", loom_path, call. = FALSE)
  }

  cell_ids <- decode_hdf5_strings(loom[["col_attrs/CellID"]][])
  auc_raw <- loom[["col_attrs/RegulonsAUC"]][]

  if (is.data.frame(auc_raw)) {
    auc_cells_by_regulon <- as.matrix(auc_raw)
  } else if (is.matrix(auc_raw)) {
    auc_cells_by_regulon <- auc_raw
  } else if (is.list(auc_raw) && !is.null(names(auc_raw))) {
    auc_cells_by_regulon <- do.call(cbind, auc_raw)
    colnames(auc_cells_by_regulon) <- names(auc_raw)
  } else {
    stop(
      "Unsupported /col_attrs/RegulonsAUC representation: ",
      paste(class(auc_raw), collapse = ", "),
      call. = FALSE
    )
  }

  if (nrow(auc_cells_by_regulon) != length(cell_ids) &&
    ncol(auc_cells_by_regulon) == length(cell_ids)) {
    auc_cells_by_regulon <- t(auc_cells_by_regulon)
  }
  if (nrow(auc_cells_by_regulon) != length(cell_ids)) {
    stop(
      "RegulonsAUC cell dimension does not match CellID: ",
      nrow(auc_cells_by_regulon), " versus ", length(cell_ids),
      call. = FALSE
    )
  }
  if (is.null(colnames(auc_cells_by_regulon))) {
    stop("RegulonsAUC has no regulon names in the loom compound fields.", call. = FALSE)
  }

  rownames(auc_cells_by_regulon) <- cell_ids
  auc_matrix <- t(auc_cells_by_regulon)
  storage.mode(auc_matrix) <- "numeric"
  auc_matrix
}
