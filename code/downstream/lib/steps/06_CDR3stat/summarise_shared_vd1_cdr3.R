# Shared means the same productive TRDV1 CDR3 amino-acid sequence in both groups.
summarise_shared_vd1_cdr3 <- function(annotation, metadata) {
  proportions <- summarise_sample_lineage_proportions(annotation, metadata)
  samples <- unique(proportions[proportions$group %in% c("Unexpanded", "AB3"),
    c("sample_name", "group", "total_sample_cells"), drop = FALSE])
  barcode <- if ("barcode" %in% names(metadata)) as.character(metadata$barcode) else rownames(metadata)
  calls <- annotation[annotation$barcode %in% barcode & annotation$group %in% c("Unexpanded", "AB3") &
    tolower(as.character(annotation$productive)) %in% c("true", "t", "1") &
    !is.na(annotation$chain) & annotation$chain == "TRD" & !is.na(annotation$v_gene) &
    grepl("(^|[^[:alnum:]])TRDV1($|[^[:alnum:]])", annotation$v_gene) &
    !is.na(annotation$cdr3) & nzchar(as.character(annotation$cdr3)), , drop = FALSE]
  id_column <- intersect(c("contig_id", "contig_name"), names(calls))
  if (length(id_column)) {
    id_column <- id_column[1]
    if (anyNA(calls[[id_column]]) || any(!nzchar(as.character(calls[[id_column]]))))
      stop("Shared Vd1 contig counts require nonmissing contig identifiers")
    calls <- calls[!duplicated(calls[c("sample_name", id_column)]), , drop = FALSE]
    count_basis <- paste("Distinct", id_column, "per sample")
  } else {
    calls <- unique(calls)
    count_basis <- "Distinct annotation records; contig identifier unavailable"
  }
  membership <- unique(calls[c("group", "cdr3")])
  shared <- intersect(as.character(membership$cdr3[membership$group == "Unexpanded"]),
    as.character(membership$cdr3[membership$group == "AB3"]))
  totals <- lapply(seq_len(nrow(samples)), function(i) {
    current <- calls[as.character(calls$sample_name) == samples$sample_name[i], , drop = FALSE]
    data.frame(samples[i, ], vd1_contigs = nrow(current), vd1_cells = length(unique(current$barcode)),
      unique_cdr3 = length(unique(current$cdr3)), shared_cdr3 = length(intersect(unique(current$cdr3), shared)),
      count_basis = count_basis, stringsAsFactors = FALSE)
  })
  totals <- if (length(totals)) do.call(rbind, totals) else data.frame()
  counts <- expand.grid(cdr3 = shared, sample_name = as.character(samples$sample_name), stringsAsFactors = FALSE)
  counts$group <- as.character(samples$group[match(counts$sample_name, samples$sample_name)])
  counts$contigs <- integer(nrow(counts)); counts$cells <- integer(nrow(counts))
  for (i in seq_len(nrow(counts))) {
    current <- calls[calls$sample_name == counts$sample_name[i] & calls$cdr3 == counts$cdr3[i], , drop = FALSE]
    counts$contigs[i] <- nrow(current)
    counts$cells[i] <- length(unique(current$barcode))
  }
  index <- match(counts$sample_name, totals$sample_name)
  counts$sample_vd1_contigs <- totals$vd1_contigs[index]
  counts$sample_vd1_cells <- totals$vd1_cells[index]
  counts$percent_vd1_contigs <- ifelse(counts$sample_vd1_contigs > 0, 100 * counts$contigs / counts$sample_vd1_contigs, NA_real_)
  counts$percent_vd1_cells <- ifelse(counts$sample_vd1_cells > 0, 100 * counts$cells / counts$sample_vd1_cells, NA_real_)
  counts$count_basis <- rep(count_basis, nrow(counts))
  list(counts = counts, samples = totals, count_basis = count_basis)
}
