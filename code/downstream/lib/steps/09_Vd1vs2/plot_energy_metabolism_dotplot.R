plot_energy_metabolism_dotplot <- function(seurat_obj, gene_sets, assay = "RNA") {
  plot_grouped_gene_dotplot(seurat_obj, gene_sets, assay) +
    ggplot2::labs(title = "Energy metabolism-associated gene expression by cell type",
      caption = "Representative Hallmark genes.\nDot size: expressing cells; color: gene expression z-score across cell types.")
}
