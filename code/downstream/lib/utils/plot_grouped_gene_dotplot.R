# Shared SeuratExtend expression summary: genes on rows, metadata groups on columns.
plot_grouped_gene_dotplot <- function(seurat_obj, gene_sets, assay = "RNA", group_by = "cell_type") {
  seurat_obj <- join_assay_layers_if_needed(seurat_obj, assay = assay)
  SeuratObject::DefaultAssay(seurat_obj) <- assay
  plot <- suppressPackageStartupMessages(SeuratExtend::DotPlot2(seurat_obj, features = unique(unlist(gene_sets, use.names = FALSE)), group.by = group_by,
    show_grid = FALSE, flip = FALSE, angle = 60, border.width = .3))
  # Compute expression once per gene, then repeat shared genes in each panel.
  # DotPlot2 otherwise removes duplicates across its named feature lists.
  membership <- do.call(rbind, lapply(names(gene_sets), function(pathway) {
    genes <- gene_sets[[pathway]]
    data.frame(Var1 = genes, FeatureGroup = pathway, feature_id = paste(pathway, genes, sep = "::"))
  }))
  plot$data <- merge(plot$data, membership, by = "Var1", sort = FALSE)
  plot$data$FeatureGroup <- factor(plot$data$FeatureGroup, levels = names(gene_sets))
  plot$data$Var1 <- factor(plot$data$feature_id, levels = rev(membership$feature_id))
  gene_labels <- stats::setNames(membership$Var1, membership$feature_id)
  plot +
    ggplot2::scale_y_discrete(labels = gene_labels) +
    ggplot2::facet_grid(rows = ggplot2::vars(FeatureGroup), scales = "free_y", space = "free_y",
      labeller = ggplot2::labeller(FeatureGroup = function(x) {
        labels <- gsub("_", " ", sub("^HALLMARK_", "", x))
        vapply(labels, function(label) paste(strwrap(label, width = 18), collapse = "\n"), character(1))
      })) +
    ggplot2::theme(axis.title = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1),
      strip.background = ggplot2::element_blank(), strip.text.y = ggplot2::element_text(angle = 0)) +
    ggplot2::labs(title = "Gene expression by cell type",
      size = "Expressing cells (%)",
      caption = "Dot size: expressing cells; color: gene expression z-score across cell types.")
}
