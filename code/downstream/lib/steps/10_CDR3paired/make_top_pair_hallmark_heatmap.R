make_top_pair_hallmark_heatmap <- function(seurat_obj, pathways, companion_name = NULL) {
  # Build a three-dimensional clone heatmap:
  #   1. rows: Hallmark pathways,
  #   2. column_split: cell types,
  #   3. columns inside each split: top-ranked exact TRD+TRG pair labels.
  # Each column is the mean AUCell score for cells sharing both the paired clone
  # rank and cell type. The matrix is row z-scored so each pathway highlights
  # relative activity differences across pair/cell-type combinations.
  if (!"rank_top10" %in% colnames(seurat_obj@meta.data)) {
    stop("Missing paired clone metadata column: rank_top10", call. = FALSE)
  }

  # Only exact paired-clone rank labels are shown. Background cells are excluded
  # rather than plotted as an "other" column because that column would dominate
  # many heatmaps and obscure clone-specific patterns.
  clone_levels <- paste0("rank_", seq_len(top_rank_n), "_pair")
  clone_metadata <- seurat_obj$rank_top10
  selected_cells <- rownames(seurat_obj@meta.data)[
    !is.na(clone_metadata) & as.character(clone_metadata) %in% clone_levels
  ]

  if (length(selected_cells) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = "No top paired TRD+TRG clone cells available"))
  }

  clone_obj <- subset(seurat_obj, cells = selected_cells)
  clone_obj$rank_top10 <- factor(
    as.character(clone_obj$rank_top10),
    levels = clone_levels
  )
  # The interaction label defines one heatmap column per observed clone x
  # cell-type combination. Cell type and clone rank stay separate in
  # group_metadata so the visual can show cell types as column splits and clone
  # ranks as compact column labels within each cell-type block.
  clone_obj$clone_celltype_group <- interaction(
    clone_obj$rank_top10,
    clone_obj$cell_type,
    sep = " | ",
    drop = TRUE
  )

  # GeneSetAnalysis stores AUCell pathway scores in object@misc$AUCell$genesets.
  # The requested pathway vector is intersected with available rows to protect
  # against Hallmark set name changes or missing pathway scores.
  clone_obj <- GeneSetAnalysis(clone_obj, genesets = hall50$human)
  scores <- clone_obj@misc$AUCell$genesets
  present_pathways <- intersect(pathways, rownames(scores))
  if (length(present_pathways) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = "No Hallmark pathways available for top paired clones"))
  }

  if (!is.null(companion_name)) save_hallmark_pseudobulk(scores, clone_obj,
    companion_name, population_cols = c("cell_type", "rank_top10"), pathways = present_pathways,
    min_cells = hallmark_pseudobulk_min_cells, overwrite = force_ranked_plot)

  group_metadata <- clone_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    transmute(
      cell_id,
      clone_group = factor(as.character(rank_top10), levels = clone_levels),
      cell_type = factor(cell_type, levels = cell_type_levels),
      clone_celltype_group = as.character(clone_celltype_group)
    )

  score_matrix <- as.matrix(scores[present_pathways, group_metadata$cell_id, drop = FALSE])
  group_stats <- group_metadata %>%
    distinct(clone_group, cell_type, clone_celltype_group) %>%
    arrange(cell_type, clone_group)

  # Average AUCell scores across cells for every clone x cell-type combination.
  # Missing combinations are not inserted; only observed clone/cell-type columns
  # appear in the heatmap.
  heatmap_matrix <- map_dfc(group_stats$clone_celltype_group, function(group_name) {
    group_cells <- group_metadata %>%
      filter(clone_celltype_group == group_name) %>%
      pull(cell_id)
    tibble(value = rowMeans(score_matrix[, group_cells, drop = FALSE]))
  }) %>%
    as.matrix()
  rownames(heatmap_matrix) <- present_pathways
  colnames(heatmap_matrix) <- str_replace(
    as.character(group_stats$clone_group),
    "^rank_(\\d+)_pair$",
    "R\\1"
  )

  # Row z-score scaling emphasizes pathway-specific relative differences across
  # clone/cell-type columns. Constant rows become NA after scaling, so they are
  # set to 0 to render as the neutral color.
  zscore_matrix <- t(scale(t(heatmap_matrix)))
  zscore_matrix[!is.finite(zscore_matrix)] <- 0

  Heatmap(
    zscore_matrix,
    name = "z-score",
    col = colorRamp2(c(-2, 0, 2), c("#053061", "#F7F7F7", "#67001F")),
    column_split = group_stats$cell_type,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_column_names = TRUE,
    column_names_rot = 90,
    row_labels = format_hallmark_pathway_labels(rownames(zscore_matrix)),
    row_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    column_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    column_title_gp = gpar(fontsize = 14, fontface = "bold", fontfamily = publication_font_family()),
    column_gap = unit(2, "mm"),
    column_title = "%s",
    heatmap_legend_param = list(title = "z-score")
  )
}
