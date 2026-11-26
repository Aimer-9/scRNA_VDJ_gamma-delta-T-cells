# VDJ-defined lineages in final cells; dual TRDV1/TRDV2 calls are explicitly excluded.
prepare_vdj_lineages <- function(annotation, metadata, groups = NULL) {
  required <- c("barcode", "sample_name", "group", "chain", "v_gene", "productive")
  if (!all(required %in% names(annotation)) || !all(c("sample_name", "group") %in% names(metadata)))
    stop("Missing productive VDJ V-gene or final-cell sample metadata")
  barcode <- if ("barcode" %in% names(metadata)) as.character(metadata$barcode) else rownames(metadata)
  if (is.null(barcode) || anyNA(barcode) || any(!nzchar(barcode)) || anyDuplicated(barcode))
    stop("VDJ lineage metadata requires unique final-cell barcodes")
  cells <- data.frame(barcode = barcode, sample_name = as.character(metadata$sample_name),
    group = as.character(metadata$group), stringsAsFactors = FALSE)
  if ("cell_type" %in% names(metadata)) cells$cell_type <- as.character(metadata$cell_type)
  if (anyNA(cells[c("sample_name", "group")]) || any(!nzchar(cells$sample_name)) || any(!nzchar(cells$group)))
    stop("Missing sample/group identity for VDJ lineage classification")
  samples <- unique(cells[c("sample_name", "group")])
  if (anyDuplicated(samples$sample_name)) stop("A VDJ sample must belong to only one group")
  index <- match(annotation$barcode, cells$barcode)
  matched <- which(!is.na(index))
  if (any(as.character(annotation$sample_name[matched]) != cells$sample_name[index[matched]]) ||
      any(as.character(annotation$group[matched]) != cells$group[index[matched]]))
    stop("VDJ annotations and final-cell sample identities disagree")
  trd <- annotation[!is.na(index) & tolower(as.character(annotation$productive)) %in% c("true", "t", "1") &
    !is.na(annotation$chain) & annotation$chain == "TRD" & !is.na(annotation$v_gene), , drop = FALSE]
  d1 <- unique(trd$barcode[grepl("(^|[^[:alnum:]])TRDV1($|[^[:alnum:]])", as.character(trd$v_gene))])
  d2 <- unique(trd$barcode[grepl("(^|[^[:alnum:]])TRDV2($|[^[:alnum:]])", as.character(trd$v_gene))])
  cells$has_TRDV1 <- cells$barcode %in% d1
  cells$has_TRDV2 <- cells$barcode %in% d2
  cells$lineage <- ifelse(cells$has_TRDV1 & cells$has_TRDV2, "Both",
    ifelse(cells$has_TRDV1, "Vd1", ifelse(cells$has_TRDV2, "Vd2", "Other")))
  cells$in_condition_scope <- if (is.null(groups)) TRUE else cells$group %in% groups
  cells$included_lineage <- cells$in_condition_scope & cells$lineage %in% c("Vd1", "Vd2")
  cells$exclusion_reason <- ifelse(!cells$in_condition_scope, "Outside requested conditions",
    ifelse(cells$lineage == "Both", "Both productive TRDV1 and TRDV2 calls",
      ifelse(cells$lineage == "Other", "No productive TRDV1/TRDV2 call", "")))
  cells$classification_basis <- "Productive TRD V-gene calls; TRDV1-only or TRDV2-only; dual calls excluded"
  reference <- samples[is.null(groups) | samples$group %in% groups, , drop = FALSE]
  if (!nrow(reference)) stop("No samples in requested VDJ lineage-analysis conditions")
  cell_sets <- lapply(c("Vd1", "Vd2"), function(lineage)
    cells$barcode[cells$included_lineage & cells$lineage == lineage])
  names(cell_sets) <- c("Vd1", "Vd2")
  list(cells = cells, sample_reference = reference, cell_sets = cell_sets)
}
