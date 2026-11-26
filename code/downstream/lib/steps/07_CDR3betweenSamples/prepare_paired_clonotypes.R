# Sequence-defined pairs: exactly one distinct productive delta and gamma CDR3 per final cell.
prepare_paired_clonotypes <- function(annotation, metadata) {
  required <- c("barcode", "sample_name", "group", "chain", "cdr3", "productive")
  if (!all(required %in% names(annotation)) || !all(c("sample_name", "group") %in% names(metadata)))
    stop("Missing paired-clonotype annotation/sample columns")
  barcode <- rownames(metadata)
  if (is.null(barcode) || anyNA(barcode) || any(!nzchar(barcode)) || anyDuplicated(barcode))
    stop("Final-cell metadata must have unique barcode row names")
  cells <- data.frame(barcode = barcode, sample_name = as.character(metadata$sample_name),
    group = as.character(metadata$group), stringsAsFactors = FALSE)
  samples <- unique(cells[c("sample_name", "group")])
  if (anyNA(samples) || anyDuplicated(samples$sample_name)) stop("Invalid sample/group identities")
  index <- match(annotation$barcode, cells$barcode)
  matched <- which(!is.na(index))
  if (any(as.character(annotation$sample_name[matched]) != cells$sample_name[index[matched]]) ||
      any(as.character(annotation$group[matched]) != cells$group[index[matched]]))
    stop("VDJ annotations disagree with final-cell sample/group identities")
  data <- annotation[!is.na(index) & tolower(as.character(annotation$productive)) %in% c("true", "t", "1") &
    !is.na(annotation$chain) & annotation$chain %in% c("TRD", "TRG") &
    !is.na(annotation$cdr3) & nzchar(as.character(annotation$cdr3)), , drop = FALSE]
  delta <- split(as.character(data$cdr3[data$chain == "TRD"]), as.character(data$barcode[data$chain == "TRD"]))
  gamma <- split(as.character(data$cdr3[data$chain == "TRG"]), as.character(data$barcode[data$chain == "TRG"]))
  delta <- lapply(delta, unique); gamma <- lapply(gamma, unique)
  get_count <- function(calls) vapply(cells$barcode, function(id) length(calls[[id]]), integer(1))
  cells$distinct_TRD <- get_count(delta); cells$distinct_TRG <- get_count(gamma)
  cells$included_pair <- cells$distinct_TRD == 1L & cells$distinct_TRG == 1L
  cells$pairing_status <- ifelse(cells$included_pair, "Unambiguous pair",
    ifelse(cells$distinct_TRD > 1L | cells$distinct_TRG > 1L, "Multiple productive CDR3 sequences",
      "Missing productive chain"))
  # Receptor-defined lineages are independent of transcriptional cell-type labels.
  cells$lineage <- "Unavailable"
  if ("v_gene" %in% names(data)) {
    trd <- data[data$chain == "TRD" & !is.na(data$v_gene), , drop = FALSE]
    d1 <- unique(trd$barcode[grepl("(^|[^[:alnum:]])TRDV1($|[^[:alnum:]])", trd$v_gene)])
    d2 <- unique(trd$barcode[grepl("(^|[^[:alnum:]])TRDV2($|[^[:alnum:]])", trd$v_gene)])
    first <- cells$barcode %in% d1; second <- cells$barcode %in% d2
    cells$lineage <- ifelse(first & second, "Both", ifelse(first, "Vd1", ifelse(second, "Vd2", "Other")))
  }
  pairs <- cells[cells$included_pair, c("barcode", "sample_name", "group", "lineage"), drop = FALSE]
  pairs$CDR3_delta <- vapply(pairs$barcode, function(id) delta[[id]][1], character(1))
  pairs$CDR3_gamma <- vapply(pairs$barcode, function(id) gamma[[id]][1], character(1))
  pairs$clonotype <- paste(pairs$CDR3_delta, pairs$CDR3_gamma, sep = "|")
  list(pairs = pairs, audit = cells, samples = samples)
}
