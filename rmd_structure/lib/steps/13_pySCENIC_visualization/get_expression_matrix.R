get_expression_matrix <- function(seurat_obj, assay, layer, features, cells) {
    if (!assay %in% names(seurat_obj@assays)) {
        stop("Expression assay not found in Seurat object: ", assay, call. = FALSE)
    }
    expression_matrix <- tryCatch(GetAssayData(seurat_obj, assay = assay, layer = layer), error = function(e) GetAssayData(seurat_obj,
        assay = assay, slot = layer))
    present_features <- intersect(features, rownames(expression_matrix))
    if (length(present_features) == 0L) {
        return(matrix(numeric(), nrow = 0L, ncol = length(cells), dimnames = list(NULL, cells)))
    }
    expression_matrix[present_features, cells, drop = FALSE]
}
