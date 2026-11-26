call_seuratextend_waterfall <- function(seurat_obj, scores, comparison, comparison_name) {
  if (!exists("WaterfallPlot", envir = asNamespace("SeuratExtend"), inherits = FALSE)) {
    stop("SeuratExtend::WaterfallPlot() is not available in the loaded SeuratExtend package.", call. = FALSE)
  }

  metadata <- seurat_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    select(cell_id, cell_type) %>%
    mutate(cell_type = as.character(cell_type))
  common_cells <- intersect(colnames(scores), metadata$cell_id)
  if (length(common_cells) == 0) {
    stop("No overlap between Hallmark score columns and Seurat cell IDs.", call. = FALSE)
  }

  metadata <- metadata %>%
    filter(cell_id %in% common_cells) %>%
    arrange(match(cell_id, common_cells))
  scores <- scores[, metadata$cell_id, drop = FALSE]

  SeuratExtend::WaterfallPlot(
    scores,
    f = metadata$cell_type,
    ident.1 = comparison[1],
    ident.2 = comparison[2],
    top.n = waterfall_top_n,
    style = "bar",
    length = "tscore",
    color = "p",
    title = paste(comparison[1], "vs", comparison[2])
  )
}
