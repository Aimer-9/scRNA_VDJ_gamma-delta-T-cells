save_group_sample_umaps <- function(seurat_obj, prefix) {
  # The 18 sample labels obscure the UMAP; the adjacent legend already names
  # every sample, so keep the sample panel unlabelled.
  umap_sample <- make_umap_plot(seurat_obj, "sample_name", cols = color_sample_name, label = FALSE) +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 3, byrow = TRUE))
  umap_group <- make_umap_plot(seurat_obj, "group", cols = color_group, label = FALSE) +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 1, byrow = TRUE))
  umap_group_sample <- patchwork::wrap_plots(umap_group, umap_sample, ncol = 2) +
    plot_annotation(title = "UMAP of all cells by group and sample") &
    theme(plot.title = element_text(hjust = 0.5, size = 20, face = "bold"))
  save_plot(
    umap_group_sample,
    paste0(prefix, "_umap_group_sample"),
    16,
    10,
    overwrite = force_cluster_filtering_plot,
    orientation = "landscape"
  )
}
