# Cluster the configured PCs at each requested resolution with the fixed seed.
# A TCR-containing PCA is rejected before neighbor construction.
run_resolution_clustering <- function(seurat_obj) {
    assert_tcr_free_pca(seurat_obj)
    seurat_obj <- FindNeighbors(seurat_obj, dims = cluster_dims, reduction = "pca")
    for (resolution in cluster_resolutions) {
        seurat_obj <- FindClusters(seurat_obj, resolution = resolution, random.seed = downstream_seed)
    }
    seurat_obj
}
