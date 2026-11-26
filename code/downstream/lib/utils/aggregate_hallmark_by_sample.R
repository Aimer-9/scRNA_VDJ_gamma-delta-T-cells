# Sample-level aggregation of existing per-cell AUCell scores. This is a
# descriptive pathway summary, not summed RNA-count DE or independent replicates.
aggregate_hallmark_by_sample <- function(scores, metadata, population_cols,
                                        min_cells = 20L, extra_populations = list()) {
  if (length(min_cells) != 1L || !is.finite(min_cells) || min_cells < 1 || min_cells != floor(min_cells))
    stop("Hallmark min_cells must be a positive integer")
  required <- c("sample_name", population_cols)
  if (!all(required %in% names(metadata))) stop("Missing Hallmark sample/population metadata")
  if (is.null(colnames(scores)) || anyDuplicated(colnames(scores)) || anyDuplicated(rownames(metadata)))
    stop("Hallmark cell IDs must be named and unique")
  cells <- colnames(scores)
  if (!all(cells %in% rownames(metadata))) stop("Hallmark scores contain cells absent from metadata")
  metadata <- metadata[cells, , drop = FALSE]
  population <- apply(metadata[, population_cols, drop = FALSE], 1, function(x) {
    if (anyNA(x) || any(!nzchar(x))) NA_character_ else paste(x, collapse = " | ")
  })
  entries <- data.frame(cell_id = cells, sample_name = as.character(metadata$sample_name),
    condition = if ("group" %in% names(metadata)) as.character(metadata$group) else NA_character_,
    population = population, membership = "original", stringsAsFactors = FALSE)
  base_entries <- entries
  for (label in names(extra_populations)) {
    extra <- base_entries[base_entries$cell_id %in% extra_populations[[label]], , drop = FALSE]
    extra$population <- rep(label, nrow(extra))
    extra$membership <- rep("additional_overlapping_control", nrow(extra))
    entries <- rbind(entries, extra)
  }
  entries <- entries[!is.na(entries$population) & !is.na(entries$sample_name) & nzchar(entries$sample_name), , drop = FALSE]
  if (!nrow(entries)) stop("No labelled sample/population cells for Hallmark aggregation")
  if (any(!is.finite(scores))) stop("Nonfinite Hallmark AUCell scores")
  keys <- interaction(entries$population, entries$sample_name, drop = TRUE, lex.order = TRUE)
  indices <- split(seq_len(nrow(entries)), keys, drop = TRUE)
  columns <- do.call(rbind, lapply(indices, function(i) {
    row <- entries[i[1], c("sample_name", "condition", "population", "membership"), drop = FALSE]
    row$n_cells <- length(unique(entries$cell_id[i]))
    row
  }))
  rownames(columns) <- NULL
  columns$column_id <- sprintf("PB%03d", seq_len(nrow(columns)))
  columns$included <- columns$n_cells >= min_cells
  columns$min_cells <- min_cells
  columns$method <- "Mean per-cell AUCell within sample x population; descriptive"
  means <- vapply(indices, function(i) {
    rowMeans(scores[, unique(entries$cell_id[i]), drop = FALSE])
  }, numeric(nrow(scores)))
  means <- matrix(means, nrow = nrow(scores), dimnames = list(rownames(scores), columns$column_id))
  kept <- means[, columns$included, drop = FALSE]
  zscore <- kept
  if (ncol(kept)) {
    zscore <- t(scale(t(kept)))
    zscore[!is.finite(zscore)] <- 0
  }
  list(means = means, zscore = zscore, columns = columns)
}
