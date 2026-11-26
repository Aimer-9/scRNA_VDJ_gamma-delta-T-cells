get_metadata_vector <- function(seurat_obj, column, fallback = NULL) {
    coerce_column_vector(seurat_obj@meta.data, column, fallback = fallback)
}
