add_zol_pan_module_scores <- function(seurat_obj) {
    for (module_name in names(zol_pan_module_gene_sets)) {
        genes <- present_genes(seurat_obj, zol_pan_module_gene_sets[[module_name]])
        score_col <- paste0("zol_pan_", module_name, "_score")
        if (!length(genes)) {
            seurat_obj@meta.data[[score_col]] <- NA_real_
        }
        else {
            seurat_obj <- AddModuleScore(seurat_obj, features = list(genes), name = score_col, seed = downstream_seed)
            seurat_obj@meta.data[[score_col]] <- seurat_obj@meta.data[[paste0(score_col, "1")]]
        }
    }
    seurat_obj
}
