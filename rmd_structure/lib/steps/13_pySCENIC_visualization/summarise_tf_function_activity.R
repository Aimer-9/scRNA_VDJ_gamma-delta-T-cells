# Equal sample weight: each column represents one sample x annotated cell type.
summarise_tf_function_activity <- function(auc, metadata, selection, min_cells = 20L) {
  if (!all(colnames(auc) %in% rownames(metadata)) || !all(c("sample_name", "group", "cell_type") %in% names(metadata)))
    stop("TF function analysis requires aligned sample, culture and cell-type metadata")
  metadata <- metadata[colnames(auc), , drop = FALSE]
  if (anyNA(metadata[c("sample_name", "group", "cell_type")])) stop("Missing TF function sample/state labels")
  keys <- interaction(metadata$sample_name, metadata$cell_type, drop = TRUE, lex.order = TRUE)
  indices <- split(seq_len(nrow(metadata)), keys)
  columns <- do.call(rbind, lapply(seq_along(indices), function(i) {
    index <- indices[[i]]; row <- metadata[index[1], c("sample_name", "group", "cell_type"), drop = FALSE]
    if (length(unique(metadata$group[index])) != 1L) stop("Sample/state belongs to multiple culture groups")
    row$column_id <- sprintf("S%03d", i); row$n_cells <- length(index); row$included <- length(index) >= min_cells
    for (score in c("S.Score", "G2M.Score")) row[[score]] <- if (score %in% names(metadata)) mean(metadata[[score]][index], na.rm = TRUE) else NA_real_
    row
  }))
  rownames(columns) <- NULL
  tables <- lapply(seq_len(nrow(selection)), function(i) {
    data <- columns; data$tf <- selection$tf[i]; data$regulon <- selection$regulon[i]
    data$mean_auc <- if (is.na(selection$regulon[i])) NA_real_ else vapply(indices,
      function(index) mean(auc[selection$regulon[i], index]), numeric(1))
    data$zscore <- NA_real_
    eligible <- which(data$included & is.finite(data$mean_auc))
    if (length(eligible)) {
      values <- data$mean_auc[eligible]
      data$zscore[eligible] <- if (length(values) > 1 && sd(values) > 0) as.numeric(scale(values)) else 0
    }
    data
  })
  list(activity = do.call(rbind, tables), columns = columns, indices = indices, metadata = metadata)
}
