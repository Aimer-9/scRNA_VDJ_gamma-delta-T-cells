# Join split RNA layers before feature processing and Wilcoxon marker testing.
join_assay_layers_if_needed <- function(seurat_obj, assay = "RNA") {
    assay_names <- names(seurat_obj@assays)
    if (!in_character_set(assay, assay_names)) {
        return(seurat_obj)
    }
    assay_obj <- seurat_obj[[assay]]
    assay_layers <- tryCatch(Layers(assay_obj), error = function(e) character())
    layer_prefixes <- sub("\\..*$", "", assay_layers)
    has_split_layers <- length(unique(assay_layers)) > length(unique(layer_prefixes))
    has_multiple_same_type_layers <- any(table(layer_prefixes) > 1)
    if (inherits(assay_obj, "Assay5") && (has_split_layers || has_multiple_same_type_layers)) {
        message("[RUN] Joining Seurat v5 ", assay, " assay layers for layer-compatible downstream analysis.")
        seurat_obj <- JoinLayers(seurat_obj, assay = assay)
    }
    seurat_obj
}
