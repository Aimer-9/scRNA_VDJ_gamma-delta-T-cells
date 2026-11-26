plot_top_pair_clone_umap <- function(seurat_obj) {
  # Color cells by paired TRD+TRG clone rank, not by cell type. This is the
  # direct UMAP companion to plot_rank_top10_proportion().
  pair_levels <- c(paste0("rank_", seq_len(top_rank_n), "_pair"), "other_pair")
  pair_colors <- setNames(
    c(colors_rank_pair[seq_len(top_rank_n)], "grey85"),
    pair_levels
  )

  umap_plot <- DimPlot2(seurat_obj,
    group.by = "rank_top10",
    reduction = "umap.unintegrated",
    theme = NoAxes(),
    label = FALSE,
    cols = pair_colors
  )
  add_fixed_umap_coordinates(umap_plot) +
    labs(
      title = paste0("Top ", top_rank_n, " paired TRD+TRG clones"),
      color = "Paired clone rank"
    )
}
