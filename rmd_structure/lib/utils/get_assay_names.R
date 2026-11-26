get_assay_names <- function(seurat_obj) {
    assay_names <- names(seurat_obj@assays)
    if (is.null(assay_names)) {
        assay_names <- character()
    }
    as.character(assay_names)
}
