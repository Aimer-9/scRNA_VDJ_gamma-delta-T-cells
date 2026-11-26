save_energy_metabolism_dotplot <- function(seurat_obj, gene_sets = energy_metabolism_gene_sets,
    assay = energy_metabolism_assay) {
  if (!assay %in% SeuratObject::Assays(seurat_obj)) stop("Missing energy-metabolism expression assay: ", assay)
  if (!"cell_type" %in% names(seurat_obj@meta.data)) stop("Energy-metabolism dotplot requires cell_type metadata")
  if (!is.list(gene_sets) || !length(gene_sets) || is.null(names(gene_sets)) ||
      anyNA(names(gene_sets)) || any(!nzchar(names(gene_sets))) || anyDuplicated(names(gene_sets)))
    stop("Energy-metabolism gene sets must be a uniquely named list")
  available <- rownames(seurat_obj[[assay]])
  gene_sets <- lapply(gene_sets, function(genes) unique(as.character(genes[!is.na(genes) & nzchar(genes)])))
  status <- do.call(rbind, lapply(names(gene_sets), function(pathway) {
    genes <- gene_sets[[pathway]]
    data.frame(pathway = rep(pathway, length(genes)), gene = genes,
      assay = rep(assay, length(genes)), present = genes %in% available)
  }))
  utils::write.csv(status, file.path(table_dir, "energy_metabolism_gene_availability.csv"), row.names = FALSE)
  features <- lapply(gene_sets, intersect, y = available)
  features <- features[lengths(features) > 0]
  message("[ENERGY] assay=", assay, "; pathways=", length(features), "/", length(gene_sets),
    "; available gene entries=", sum(status$present), "/", nrow(status),
    "; unique genes=", length(unique(unlist(features, use.names = FALSE))))
  if (!length(features)) {
    message("[SKIP] No requested energy-metabolism genes in ", assay, "; see gene-availability CSV.")
    return(invisible(status))
  }
  save_plot(plot_energy_metabolism_dotplot(seurat_obj, features, assay),
    "energy_metabolism_gene_dotplot_celltype", 12, max(10, sum(lengths(features)) * .25 + 4),
    overwrite = force_vd1_vs_vd2_plot, fit = FALSE)
  invisible(status)
}
