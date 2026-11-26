add_effector_activation_score <- function(seurat_obj, features) {
    present_features <- intersect(features, rownames(seurat_obj))
    if (length(present_features) == 0) {
        message("[SKIP] No effector activation score genes found in object.")
        seurat_obj$effector_activation_score <- NA_real_
        return(seurat_obj)
    }
    seurat_obj <- AddModuleScore(seurat_obj, seed = downstream_seed, features = list(present_features),
        name = "effector_activation_score")
    seurat_obj$effector_activation_score <- seurat_obj$effector_activation_score1
    seurat_obj
}
