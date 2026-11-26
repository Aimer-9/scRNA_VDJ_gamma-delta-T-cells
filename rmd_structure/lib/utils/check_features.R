check_features <- function(seurat_obj, features) {
    missing_features <- setdiff(features, rownames(seurat_obj))
    if (length(missing_features) > 0) {
        stop("Missing feature(s) in Seurat object: ", paste(missing_features, collapse = ", "), call. = FALSE)
    }
    features
}
