add_v_gene_metadata <- function(seurat_obj, annotation) {
    v_gene_columns <- c("Vd1", "Vd2", "Vd3", "Vg2", "Vg3", "Vg4", "Vg5", "Vg8", "Vg9")
    missing_v_gene_columns <- setdiff(v_gene_columns, colnames(annotation))
    if (length(missing_v_gene_columns) > 0) {
        stop("Missing V gene annotation column(s): ", paste(missing_v_gene_columns, collapse = ", "),
            call. = FALSE)
    }
    seurat_barcodes <- get_metadata_vector(seurat_obj, "barcode", fallback = colnames(seurat_obj))
    annotation_barcodes <- coerce_column_vector(annotation, "barcode")
    vdj_match <- base::match(as_plain_character(seurat_barcodes), as_plain_character(annotation_barcodes))
    seurat_obj@meta.data[, v_gene_columns] <- annotation[vdj_match, v_gene_columns, drop = FALSE]
    seurat_obj
}
