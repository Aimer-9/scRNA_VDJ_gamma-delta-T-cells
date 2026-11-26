# Expression of the same genes used for the ZOL/PAN module-score violin.
save_zol_pan_module_dotplot <- function(seurat_obj, gene_sets, assay = "RNA") {
  if (!assay %in% SeuratObject::Assays(seurat_obj)) stop("Missing ZOL/PAN expression assay: ", assay)
  available <- rownames(seurat_obj[[assay]])
  gene_sets <- lapply(gene_sets, function(genes) unique(as.character(genes[!is.na(genes) & nzchar(genes)])))
  status <- do.call(rbind, lapply(names(gene_sets), function(module) {
    genes <- gene_sets[[module]]
    data.frame(module = rep(module, length(genes)), gene = genes,
      assay = rep(assay, length(genes)), present = genes %in% available)
  }))
  utils::write.csv(status, file.path(table_dir, "zol_pan_module_gene_availability.csv"), row.names = FALSE)
  features <- lapply(gene_sets, intersect, y = available)
  features <- features[lengths(features) > 0]
  if (!length(features)) {
    message("[SKIP] No ZOL/PAN module genes in ", assay, "; see gene-availability CSV.")
    return(invisible(status))
  }
  plot <- plot_grouped_gene_dotplot(seurat_obj, features, assay) +
    ggplot2::labs(title = "ZOL/PAN effector Vd2 functional gene expression",
      caption = "Genes from zol_pan_module_gene_sets.\nDot size: expressing cells; color: gene expression z-score across cell types.")
  save_plot(plot, "zol_pan_effector_vd2_module_gene_dotplot", 10,
    max(10, sum(lengths(features)) * .25 + 4), overwrite = force_vd1_vs_vd2_plot, fit = FALSE)
  invisible(status)
}
