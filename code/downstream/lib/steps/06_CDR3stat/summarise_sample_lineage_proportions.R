# Classify unique final cells using productive TRD V-gene calls, not cell types.
summarise_sample_lineage_proportions <- function(annotation, metadata) {
  required <- c("barcode", "sample_name", "group", "chain", "v_gene", "productive")
  if (!all(required %in% names(annotation))) stop("Missing productive TRD V-gene annotation columns")
  if (!all(c("sample_name", "group") %in% names(metadata))) stop("Missing sample metadata")
  barcode <- if ("barcode" %in% names(metadata)) as.character(metadata$barcode) else rownames(metadata)
  if (!length(barcode) || anyNA(barcode) || any(!nzchar(barcode)) || anyDuplicated(barcode))
    stop("VDJ proportions require unique final-cell barcodes")
  cells <- data.frame(barcode = barcode, sample_name = as.character(metadata$sample_name),
    group = as.character(metadata$group), stringsAsFactors = FALSE)
  samples <- unique(cells[c("sample_name", "group")])
  if (anyNA(samples) || anyDuplicated(samples$sample_name)) stop("Invalid sample/condition metadata")
  index <- match(annotation$barcode, cells$barcode)
  matched <- which(!is.na(index))
  if (any(as.character(annotation$sample_name[matched]) != cells$sample_name[index[matched]]) ||
      any(as.character(annotation$group[matched]) != cells$group[index[matched]]))
    stop("VDJ annotation and final-cell sample identities disagree")
  productive <- tolower(as.character(annotation$productive)) %in% c("true", "t", "1")
  calls <- annotation[productive & !is.na(annotation$chain) & annotation$chain == "TRD" &
    !is.na(annotation$v_gene) & !is.na(index), , drop = FALSE]
  # Gene boundaries preserve allele calls while avoiding matches to TRDV10, etc.
  vd1 <- unique(calls$barcode[grepl("(^|[^[:alnum:]])TRDV1($|[^[:alnum:]])", calls$v_gene)])
  vd2 <- unique(calls$barcode[grepl("(^|[^[:alnum:]])TRDV2($|[^[:alnum:]])", calls$v_gene)])
  d1 <- cells$barcode %in% vd1
  d2 <- cells$barcode %in% vd2
  cells$lineage <- ifelse(d1 & d2, "Both", ifelse(d1, "Vd1", ifelse(d2, "Vd2", "Other")))
  categories <- c("Vd1", "Vd2", "Both", "Other")
  result <- lapply(seq_len(nrow(samples)), function(i) {
    sample <- samples[i, ]
    current <- cells[cells$sample_name == sample$sample_name, , drop = FALSE]
    counts <- as.integer(table(factor(current$lineage, levels = categories)))
    total <- nrow(current)
    classified <- sum(counts[1:2])
    data.frame(sample_name = sample$sample_name, group = sample$group,
      lineage = categories, cells = counts,
      total_sample_cells = total, vd1_vd2_cells = classified,
      percent_of_sample = 100 * counts / total,
      percent_of_vd1_vd2 = ifelse(seq_along(counts) <= 2 & classified > 0,
        100 * counts / classified, NA_real_),
      classification_basis = "Productive TRD contigs: TRDV1 only, TRDV2 only, both, or neither",
      stringsAsFactors = FALSE)
  })
  do.call(rbind, result)
}
