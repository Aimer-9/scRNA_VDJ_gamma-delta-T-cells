# Sensitivity analysis on identical retained cells. The primary object/reductions
# remain TCR-excluded; save only compact reductions rather than duplicating RNA.
write_tcr_pca_comparison <- function(seurat_obj, dims, seed, rds_dir, table_dir, save_plot) {
  record <- seurat_obj@misc$tcr_feature_exclusion[["step2_retained_cells"]]
  if (is.null(record$variable_features_before))
    stop("Rebuild step 2 to recover the variable features before TCR exclusion.")
  features <- record$variable_features_before
  excluded <- list(pca = seurat_obj[["pca"]], umap = seurat_obj[["umap.unintegrated"]])
  seurat_obj <- Seurat::ScaleData(seurat_obj, features = features, verbose = FALSE)
  seurat_obj <- Seurat::RunPCA(seurat_obj, features = features,
    npcs = ncol(SeuratObject::Embeddings(excluded$pca)),
    reduction.name = "pca.tcr_included", reduction.key = "PCtcr_", seed.use = seed, verbose = FALSE)
  seurat_obj <- Seurat::RunUMAP(seurat_obj, dims = dims,
    reduction = "pca.tcr_included", reduction.name = "umap.tcr_included",
    reduction.key = "UMAPtcr_", seed.use = seed, verbose = FALSE)
  included <- list(pca = seurat_obj[["pca.tcr_included"]], umap = seurat_obj[["umap.tcr_included"]])
  comparison <- list(tcr_excluded = excluded, tcr_included = included,
    metadata = seurat_obj@meta.data, seed = seed, dims = dims,
    policy = record$policy, features_before_exclusion = features,
    features_after_exclusion = record$pca_features)
  for (mode in c("tcr_excluded", "tcr_included")) {
    reductions <- comparison[[mode]]
    embedding <- data.frame(cell_id = rownames(seurat_obj@meta.data),
      SeuratObject::Embeddings(reductions$pca), SeuratObject::Embeddings(reductions$umap),
      check.names = FALSE)
    write.csv(embedding, file.path(table_dir, paste0("2_DataClean_", mode, "_embeddings.csv")), row.names = FALSE)
    loadings <- SeuratObject::Loadings(reductions$pca)
    write.csv(data.frame(gene = rownames(loadings), loadings, check.names = FALSE),
      file.path(table_dir, paste0("2_DataClean_", mode, "_PCA_loadings.csv")), row.names = FALSE)
  }
  write.csv(data.frame(gene = features, included_PCA = TRUE,
    excluded_PCA = features %in% record$pca_features,
    is_TCR = features %in% tcr_genes_in_features(features)),
    file.path(table_dir, "2_DataClean_TCR_PCA_feature_comparison.csv"), row.names = FALSE)
  for (group_by in intersect(c("group", "sample_name"), colnames(seurat_obj@meta.data))) {
    groups <- levels(factor(seurat_obj@meta.data[[group_by]]))
    colors <- stats::setNames(grDevices::hcl.colors(length(groups), "Dark 3"), groups)
    panels <- lapply(c("umap.unintegrated", "umap.tcr_included"), function(reduction) {
      plots <- SeuratExtend::DimPlot2(seurat_obj, reduction = reduction,
        group.by = group_by, cols = stats::setNames(list(NULL), group_by),
        load.cols = FALSE, label = FALSE, combine = FALSE)
      plots[[1L]] + ggplot2::scale_colour_manual(values = colors) + ggplot2::coord_fixed() + ggplot2::labs(title =
        if (reduction == "umap.unintegrated") "TCR excluded from PCA" else "TCR included in PCA")
    })
    plot <- patchwork::wrap_plots(panels, nrow = 1, guides = "collect") &
      ggplot2::theme(legend.position = "bottom")
    save_plot(plot, paste0("TCR_PCA_comparison_", group_by), 14, 9, overwrite = TRUE, fit = FALSE)
  }
  saveRDS(comparison, file.path(rds_dir, "2_DataClean_TCR_PCA_comparison.rds"))
  invisible(NULL)
}
