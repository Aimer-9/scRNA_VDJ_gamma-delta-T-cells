filter_stats_by_sample <- function(before, after, filter_name, threshold, sample_reference = before,
    stage_order = NA_integer_, numerical_thresholds = numeric(), original_sample_counts = NULL, removed_cluster_ids = character()) {
    metadata <- function(object) {
        if (inherits(object, "Seurat"))
            object@meta.data
        else object
    }
    before_meta <- metadata(before)
    after_meta <- metadata(after)
    reference_meta <- metadata(sample_reference)
    if (!all(vapply(list(before_meta, after_meta, reference_meta), function(x) "orig.ident" %in% names(x),
        logical(1)))) {
        stop("Filter statistics require orig.ident in all cell metadata tables.", call. = FALSE)
    }
    before_ids <- as.character(before_meta$orig.ident)
    after_ids <- as.character(after_meta$orig.ident)
    reference_ids <- as.character(reference_meta$orig.ident)
    sample_ids <- unique(reference_ids)
    if (anyNA(before_ids) || anyNA(after_ids) || anyNA(reference_ids) || any(!before_ids %in% sample_ids) ||
        any(!after_ids %in% before_ids)) {
        stop("Filter statistics require valid sample IDs and an after set drawn from the before set.",
            call. = FALSE)
    }
    sample_names <- if ("sample_name" %in% names(reference_meta)) {
        normalise_sample_name_values(reference_meta$sample_name[match(sample_ids, reference_ids)])
    }
    else {
        sample_ids
    }
    before_cells <- as.integer(table(factor(before_ids, levels = sample_ids)))
    after_cells <- as.integer(table(factor(after_ids, levels = sample_ids)))
    filtered_cells <- before_cells - after_cells
    if (any(filtered_cells < 0L)) {
        stop("After-filter cell counts exceed before-filter counts.", call. = FALSE)
    }
    result <- data.frame(filter_name = filter_name, sample_id = sample_ids, sample_name = sample_names,
        threshold = as.character(threshold), before_cells = before_cells, filtered_cells = filtered_cells,
        after_cells = after_cells, percent_filtered = ifelse(before_cells > 0L, round(100 * filtered_cells/before_cells,
            2), NA_real_), percent_remaining = ifelse(before_cells > 0L, round(100 * after_cells/before_cells,
            2), NA_real_), stringsAsFactors = FALSE)
    if (is.null(original_sample_counts)) {
        original_sample_counts <- data.frame(sample_id = sample_ids, sample_name = sample_names, original_cells = as.integer(table(factor(reference_ids,
            levels = sample_ids))))
    }
    annotate_filter_stats(result, original_sample_counts, stage_order, threshold, numerical_thresholds,
        removed_cluster_ids)
}
