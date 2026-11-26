# Use the enclosing raw sample ID even if Cell Ranger omits its sample
# column. Prefix barcodes to match Seurat's later sample-wise merge.
read_vdj_annotation <- function(filepath, sample_id) {
    annotation <- read.csv(filepath)
    if (missing(sample_id) || length(sample_id) != 1 || is.na(sample_id) || sample_id == "") {
        stop("A non-empty sample ID is required for VDJ annotation: ", filepath, call. = FALSE)
    }
    annotation$sample <- sample_id
    annotation$barcode <- paste0(annotation$sample, "_", annotation$barcode)
    annotation
}
