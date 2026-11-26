normalise_msh2_metadata_levels <- function(seurat_obj, annotation) {
  list(
    seurat = normalise_metadata_levels(seurat_obj),
    annotation = normalise_annotation_levels(annotation)
  )
}
