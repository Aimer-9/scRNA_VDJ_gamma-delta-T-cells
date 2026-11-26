join_assay_layers_if_needed <- function(seurat_obj, assay = SeuratObject::DefaultAssay(seurat_obj), label = NULL) {
    if (!assay %in% get_assay_names(seurat_obj)) {
        return(seurat_obj)
    }
    assay_obj <- seurat_obj[[assay]]
    assay_layers <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character())
    layer_prefixes <- sub("\\..*$", "", assay_layers)
    has_split_layers <- length(unique(assay_layers)) > length(unique(layer_prefixes))
    has_multiple_same_type_layers <- any(table(layer_prefixes) > 1)
    if (inherits(assay_obj, "Assay5") && (has_split_layers || has_multiple_same_type_layers)) {
        suffix <- if (!is.null(label))
            paste0(" for ", label)
        else ""
        message("[RUN] Joining Seurat v5 ", assay, " assay layers", suffix, ".")
        seurat_obj <- JoinLayers(seurat_obj, assay = assay)
    }
    seurat_obj
}
