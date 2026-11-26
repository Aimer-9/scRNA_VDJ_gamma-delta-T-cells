# The dominant gamma is selected before display-sample restriction, using single pairs.
prepare_marker_cdr3_detection_panels <- function(annotation, metadata, marker_cdr3, samples) {
  if (!length(samples) || anyNA(samples) || anyDuplicated(samples)) stop("Detection samples must be distinct nonmissing names")
  pairing <- summarise_marker_pairing_counts(annotation, metadata, marker_cdr3)
  dominant <- if (nrow(pairing$pairs)) pairing$pairs[1, , drop = FALSE] else
    data.frame(CDR3d = marker_cdr3, CDR3g = NA_character_, cells_with_pair = 0L,
      percent_of_marker_cells = NA_real_, percent_of_single_pair_cells = NA_real_)
  dominant$tied_for_top <- if (nrow(pairing$pairs)) sum(pairing$pairs$cells_with_pair == dominant$cells_with_pair) else 0L
  dominant$selection_rule <- "Most cells with one productive TRD and one productive TRG; pooled final cells; lexical gamma tie-break"
  delta <- summarise_marker_cdr3_by_sample(annotation, metadata, marker_cdr3)
  gamma <- summarise_marker_cdr3_by_sample(annotation, metadata, dominant$CDR3g, chain = "TRG")
  panels <- lapply(c("TRD", "TRG"), function(chain) {
    data <- if (chain == "TRD") delta else gamma
    sequence <- if (chain == "TRD") marker_cdr3 else dominant$CDR3g
    denominator <- data[[paste0("productive_", chain, "_cells")]]
    data <- data.frame(sample_name = data$sample_name, group = data$group, chain = chain,
      sequence = sequence, target_cells = data$marker_cells, productive_chain_cells = denominator,
      percent = data[[paste0("percent_marker_of_productive_", chain, "_cells")]],
      detection_status = data$detection_status, stringsAsFactors = FALSE)
    data <- data[data$sample_name %in% samples, , drop = FALSE]
    missing <- setdiff(samples, data$sample_name)
    if (length(missing)) data <- rbind(data, data.frame(sample_name = missing, group = sub("_.*", "", missing),
      chain = chain, sequence = sequence, target_cells = NA_integer_, productive_chain_cells = NA_integer_,
      percent = NA_real_, detection_status = "Sample unavailable", stringsAsFactors = FALSE))
    if (chain == "TRG" && is.na(sequence)) {
      data$target_cells <- NA_integer_; data$percent <- NA_real_
      data$detection_status <- "No unambiguous gamma partner recovered"
    }
    data$panel <- if (chain == "TRD") paste0("Marker CDR3δ\n", sequence) else
      paste0("Most frequent paired CDR3γ\n", ifelse(is.na(sequence), "Not available", sequence))
    data
  })
  list(data = do.call(rbind, panels), dominant_gamma = dominant, delta_all_samples = delta)
}
