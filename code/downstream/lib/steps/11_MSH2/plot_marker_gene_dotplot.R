plot_marker_gene_dotplot <- function(seurat_obj, features, group_order = marker_levels, assay = "RNA") {
  if (!assay %in% SeuratObject::Assays(seurat_obj)) stop("Missing marker-dotplot assay: ", assay)
  features <- unique(features[features %in% rownames(seurat_obj[[assay]])])
  if (!length(features)) {
    message("No configured Vd1 marker genes found for MSH2 dotplot.")
    return(NULL)
  }
  groups <- as.character(seurat_obj$MSH2_marker_group)
  cells <- colnames(seurat_obj)[!is.na(groups) & groups %in% group_order]
  if (!length(cells)) return(NULL)
  plot_obj <- subset(seurat_obj, cells = cells)
  plot_obj$MSH2_marker_group <- factor(as.character(plot_obj$MSH2_marker_group), levels = group_order)
  classes <- as.character(vd1_marker_gene_classes$gene_class[match(features, vd1_marker_gene_classes$gene)])
  classes[is.na(classes)] <- "Other"
  class_order <- c(unique(as.character(vd1_marker_gene_classes$gene_class)), "Other")
  gene_sets <- lapply(class_order, function(class) features[classes == class])
  names(gene_sets) <- class_order
  gene_sets <- gene_sets[lengths(gene_sets) > 0]
  plot_grouped_gene_dotplot(plot_obj, gene_sets, assay = assay, group_by = "MSH2_marker_group") +
    ggplot2::labs(title = "Vδ1 state-associated gene expression across MSH2 comparison groups",
      caption = "Dot size: expressing cells; color: gene expression z-score across comparison groups.")
}
