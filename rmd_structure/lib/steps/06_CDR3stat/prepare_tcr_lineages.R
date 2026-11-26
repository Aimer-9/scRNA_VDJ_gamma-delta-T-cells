# Use annotated lineage identity, not treatment names, to divide cells. A sample
# reference retains zero-cell strata so absent populations are audited as absent.
prepare_tcr_lineages <- function(annotation, metadata, vd1_types, vd2_types, groups = NULL) {
  if (!all(c("sample_name", "group", "cell_type") %in% names(metadata)))
    stop("Missing lineage/sample metadata for TCR rarefaction")
  if (length(intersect(vd1_types, vd2_types))) stop("Vd1 and Vd2 cell-type lists must not overlap")
  barcode <- if ("barcode" %in% names(metadata)) as.character(metadata$barcode) else rownames(metadata)
  if (is.null(barcode) || anyNA(barcode) || any(!nzchar(barcode)) || anyDuplicated(barcode))
    stop("Lineage metadata requires unique cell barcodes")
  cell_type <- as.character(metadata$cell_type)
  lineage <- ifelse(cell_type %in% vd1_types, "Vd1", ifelse(cell_type %in% vd2_types, "Vd2", NA_character_))
  cells <- data.frame(barcode = barcode, sample_name = as.character(metadata$sample_name),
    group = as.character(metadata$group), cell_type = cell_type, lineage = lineage,
    stringsAsFactors = FALSE)
  if (anyNA(cells[, c("sample_name", "group")]) || any(!nzchar(cells$sample_name)) || any(!nzchar(cells$group)))
    stop("Lineage metadata requires nonmissing sample and condition identities")
  cells$in_condition_scope <- if (is.null(groups)) TRUE else cells$group %in% groups
  cells$included_lineage <- !is.na(cells$lineage) & cells$in_condition_scope
  cells$exclusion_reason <- ifelse(!cells$in_condition_scope, "Outside requested conditions",
    ifelse(is.na(cells$lineage), "Not an annotated Vd1/Vd2 cell type", ""))
  index <- match(annotation$barcode, cells$barcode)
  matched <- which(!is.na(index))
  if (any(as.character(annotation$sample_name[matched]) != cells$sample_name[index[matched]]) ||
      any(as.character(annotation$group[matched]) != cells$group[index[matched]]))
    stop("Annotation and lineage metadata disagree on sample/condition identity")
  reference <- unique(cells[cells$in_condition_scope, c("sample_name", "group"), drop = FALSE])
  if (!nrow(reference)) stop("No samples in requested lineage-analysis conditions")
  cell_sets <- lapply(c("Vd1", "Vd2"), function(label)
    cells$barcode[cells$included_lineage & cells$lineage %in% label])
  names(cell_sets) <- c("Vd1", "Vd2")
  list(cells = cells, sample_reference = reference, cell_sets = cell_sets)
}
