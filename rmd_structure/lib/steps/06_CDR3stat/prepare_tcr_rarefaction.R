# Additional analysis only: original step-6 metrics/figures are not replaced.
# Sample unique cells without replacement, retaining each selected cell's
# distinct CDR3 memberships. Paired clones require one sequence per chain.
prepare_tcr_rarefaction <- function(annotation, sample_reference = NULL) {
  required <- c("barcode", "sample_name", "group", "chain", "cdr3")
  if (!all(required %in% names(annotation))) stop("Missing TCR rarefaction annotation columns")
  samples <- unique(data.frame(sample_name = as.character(annotation$sample_name),
    group = as.character(annotation$group), stringsAsFactors = FALSE))
  if (!is.null(sample_reference)) {
    samples <- unique(data.frame(sample_name = as.character(sample_reference$sample_name),
      group = as.character(sample_reference$group), stringsAsFactors = FALSE))
    if (!all(as.character(annotation$sample_name) %in% samples$sample_name))
      stop("Rarefaction annotations contain samples outside the sample reference")
  }
  if (anyNA(samples) || anyDuplicated(samples$sample_name)) stop("Invalid sample/condition metadata for rarefaction")
  data <- annotation
  if ("productive" %in% names(data)) data <- data[tolower(as.character(data$productive)) %in% c("true", "t", "1"), , drop = FALSE]
  data <- data[data$chain %in% c("TRD", "TRG") & !is.na(data$cdr3) & nzchar(as.character(data$cdr3)), required, drop = FALSE]
  if (anyNA(data$barcode) || any(!nzchar(as.character(data$barcode)))) stop("Missing rarefaction cell barcodes")
  data <- unique(data)
  pools <- list()
  audits <- list()
  for (i in seq_len(nrow(samples))) {
    sample <- samples$sample_name[i]
    current <- data[as.character(data$sample_name) == sample, , drop = FALSE]
    d <- split(as.character(current$cdr3[current$chain == "TRD"]), as.character(current$barcode[current$chain == "TRD"]))
    g <- split(as.character(current$cdr3[current$chain == "TRG"]), as.character(current$barcode[current$chain == "TRG"]))
    shared <- intersect(names(d), names(g))
    paired <- shared[lengths(d[shared]) == 1L & lengths(g[shared]) == 1L]
    pair_calls <- setNames(lapply(paired, function(cell) paste(d[[cell]], g[[cell]], sep = "||")), paired)
    for (type in c("TRD", "TRG", "TRD_TRG_pair")) {
      calls <- switch(type, TRD = d, TRG = g, TRD_TRG_pair = pair_calls)
      clone_names <- unique(unlist(calls, use.names = FALSE))
      codes <- lapply(calls, function(x) match(x, clone_names))
      id <- paste(sample, type, sep = "::")
      pools[[id]] <- list(sample_name = sample, group = samples$group[i], chain = type,
        calls = codes, clone_names = clone_names)
      audits[[id]] <- data.frame(sample_name = sample, group = samples$group[i], chain = type,
        unique_cells = length(codes), cell_cdr3_memberships = sum(lengths(codes)),
        multisequence_cells = sum(lengths(codes) > 1L),
        unambiguous_cells = sum(lengths(codes) == 1L),
        cells_with_both_chains = length(shared),
        ambiguous_paired_cells = length(shared) - length(paired),
        clone_definition = if (type == "TRD_TRG_pair") "Exact single-TRD/single-TRG amino-acid pair" else "CDR3 amino-acid sequence; multiple memberships retained",
        stringsAsFactors = FALSE)
    }
  }
  list(pools = pools, audit = do.call(rbind, audits))
}
