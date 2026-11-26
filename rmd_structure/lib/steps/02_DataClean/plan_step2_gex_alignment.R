# Repair only a verifiable cached superset. Counts alone never decide which
# cells to discard: require every current filtered barcode, and require its
# sample count to agree exactly with the recorded original baseline first.
plan_step2_gex_alignment <- function(metadata, baseline, cellranger_dir,
                                    read_barcodes = read_filtered_gex_barcodes) {
  ids <- as.character(metadata$orig.ident)
  cells <- rownames(metadata)
  if (is.null(cells) || anyDuplicated(cells) || anyNA(ids)) stop("Invalid checkpoint cell/sample IDs")
  samples <- unique(ids)
  index <- match(samples, baseline$sample_id)
  if (anyNA(index)) stop("Checkpoint contains samples absent from the original baseline")
  counts <- vapply(samples, function(id) sum(ids == id), integer(1))
  summary <- data.frame(sample_id = samples, sample_name = baseline$sample_name[index],
    original_cells = baseline$original_cells[index], checkpoint_cells = unname(counts),
    stringsAsFactors = FALSE)
  keep <- rep(TRUE, length(cells))
  repair <- any(counts > summary$original_cells)
  if (repair) {
    for (i in seq_along(samples)) {
      id <- samples[i]
      directory <- file.path(cellranger_dir, id, "outs", "per_sample_outs", id,
        "count", "sample_filtered_feature_bc_matrix")
      raw <- read_barcodes(directory)
      if (length(raw) != summary$original_cells[i]) {
        stop("Cannot align checkpoint: current filtered GEX count for ", id,
          " differs from the recorded baseline. Rebuild step 1 from matching inputs.", call. = FALSE)
      }
      expected <- paste0(id, "_", raw)
      actual <- cells[ids == id]
      missing <- setdiff(expected, actual)
      if (length(missing)) stop("Cannot align checkpoint: ", id, " lacks ", length(missing),
        " current filtered GEX cells. Rebuild step 1; cells cannot be recovered from this checkpoint.", call. = FALSE)
      keep[ids == id] <- actual %in% expected
    }
  }
  summary$aligned_cells <- vapply(samples, function(id) sum(keep & ids == id), integer(1))
  summary$extra_checkpoint_cells <- summary$checkpoint_cells - summary$aligned_cells
  summary$percent_removed_from_checkpoint <- ifelse(summary$checkpoint_cells > 0,
    100 * summary$extra_checkpoint_cells / summary$checkpoint_cells, NA_real_)
  removed <- data.frame(barcode = cells[!keep], sample_id = ids[!keep],
    reason = rep("Not in current sample filtered GEX barcode set", sum(!keep)))
  list(cells = cells[keep], repaired = repair, samples = summary, removed = removed)
}
