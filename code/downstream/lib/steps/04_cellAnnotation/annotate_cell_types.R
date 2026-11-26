# Assign the configured cluster-to-cell-type map at the annotation resolution.
annotate_cell_types <- function(seurat_obj) {
  clusters <- get_metadata_vector(seurat_obj, annotation_resolution)
  labels <- unname(annotation_cluster_map[clusters])
  if (anyNA(labels)) stop("Unmapped annotation clusters: ", paste(unique(clusters[is.na(labels)]), collapse = ", "))
  if (any(!labels %in% cell_type_levels)) stop("Annotation labels are missing from cell_type_levels")
  seurat_obj$cell_type <- factor(labels, levels = cell_type_levels)
  SeuratObject::Idents(seurat_obj) <- "cell_type"
  seurat_obj
}
