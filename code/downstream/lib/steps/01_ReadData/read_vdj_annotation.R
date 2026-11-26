# Prefix VDJ barcodes with the raw sample ID, matching the later Seurat merge
# and preventing identical 10x barcode sequences in different samples colliding.
read_vdj_annotation <- function(filepath, sample_id) {
  annotation <- read.csv(filepath)
  if (missing(sample_id) || length(sample_id) != 1 || is.na(sample_id) || sample_id == "") {
    stop("A non-empty sample ID is required for VDJ annotation: ", filepath, call. = FALSE)
  }
  # `all_contig_annotations.csv` differs across Cell Ranger releases: some
  # versions include `sample`, while others do not. The enclosing directory is
  # authoritative because this function reads one file per known sample.
  annotation$sample <- sample_id
  annotation$barcode <- paste0(annotation$sample, "_", annotation$barcode)
  annotation
}
