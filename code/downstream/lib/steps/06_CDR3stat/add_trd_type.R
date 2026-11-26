# Assign receptor lineage from productive delta V genes, then carry it to gamma contigs.
add_trd_type <- function(annotation) {
  required <- c("barcode", "sample_name", "group", "chain", "v_gene", "cdr3", "productive")
  if (!all(required %in% names(annotation))) stop("Missing VDJ columns for contig-based CDR3 length analysis")
  data <- annotation[tolower(as.character(annotation$productive)) %in% c("true", "t", "1"), , drop = FALSE]
  delta <- data[!is.na(data$chain) & data$chain == "TRD" & !is.na(data$v_gene), , drop = FALSE]
  # Compound cell keys prevent barcode collisions between samples.
  key <- function(x) paste(x$sample_name, x$barcode, sep = "::")
  d1 <- unique(key(delta[grepl("(^|[^[:alnum:]])TRDV1($|[^[:alnum:]])", delta$v_gene), , drop = FALSE]))
  d2 <- unique(key(delta[grepl("(^|[^[:alnum:]])TRDV2($|[^[:alnum:]])", delta$v_gene), , drop = FALSE]))
  first <- key(data) %in% d1; second <- key(data) %in% d2
  data$trd_type <- ifelse(first & second, "Both", ifelse(first, "Vd1", ifelse(second, "Vd2", "Other")))
  id <- intersect(c("contig_id", "contig_name"), names(data))
  if (length(id)) {
    if (anyNA(data[[id[1]]]) || any(!nzchar(as.character(data[[id[1]]]))))
      stop("CDR3 lengths require nonmissing contig identifiers")
    data <- data[!duplicated(data[c("sample_name", id[1])]), , drop = FALSE]
    basis <- paste("Distinct", id[1], "per sample")
  } else {
    data <- unique(data)
    basis <- "Distinct annotation records; contig identifier unavailable"
  }
  data <- data[!is.na(data$chain) & data$chain %in% c("TRD", "TRG") &
    !is.na(data$cdr3) & nzchar(as.character(data$cdr3)), , drop = FALSE]
  data$cdr3_length <- nchar(as.character(data$cdr3))
  data$count_basis <- rep(basis, nrow(data))
  data
}
