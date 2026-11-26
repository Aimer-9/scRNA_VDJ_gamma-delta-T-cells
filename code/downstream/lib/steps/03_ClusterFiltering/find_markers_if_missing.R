# Existing CSVs are reused even when cluster filtering is forced. For new tables,
# FindAllMarkers uses its default Wilcoxon test; genekitr adds gene annotations,
# then retain |avg_log2FC| > 1 and adjusted P < 0.05. fold.pct is pct.1 / pct.2.
find_markers_if_missing <- function(seurat_obj, ident_column, output_file) {
  if (output_files_exist(output_file)) {
    message("[SKIP] Reusing existing marker table; Wilcoxon marker testing will not be rerun: ", output_file)
    return(read.csv(output_file))
  }

  seurat_obj <- join_assay_layers_if_needed(seurat_obj)
  Idents(seurat_obj) <- ident_column
  markers <- FindAllMarkers(seurat_obj)
  geneinfo <- genekitr::genInfo(markers$gene) %>%
    unique()
  markers <- merge(markers, geneinfo,
    by.x = "gene",
    by.y = "symbol", all.x = TRUE
  )
  markers <- markers %>%
    mutate(fold.pct = pct.1 / pct.2, .before = 2) %>%
    filter(abs(avg_log2FC) > 1 & p_val_adj < 0.05)
  write.csv(markers, row.names = FALSE, file = output_file)
  markers
}
