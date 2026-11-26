get_reduction_names <- function(seurat_obj) {
    reduction_names <- names(seurat_obj@reductions)
    if (is.null(reduction_names)) {
        reduction_names <- character()
    }
    as.character(reduction_names)
}
