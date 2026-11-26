prepare_expression_object <- function(seurat_obj, assay = "RNA", label = NULL) {
    if (assay %in% get_assay_names(seurat_obj)) {
        DefaultAssay(seurat_obj) <- assay
    }
    join_assay_layers_if_needed(seurat_obj, assay = DefaultAssay(seurat_obj), label = label)
}
