make_hallmark_celltype_stats <- function(scores, seurat_obj) {
  celltype_stats <- CalcStats(scores, f = seurat_obj$cell_type)
  write_csv_if_missing(
    as.data.frame(celltype_stats) %>% rownames_to_column("pathway"),
    hallmark_stats_csv,
    "Vd1/Vd2 Hallmark cell-type stats CSV",
    overwrite = force_vd1_vs_vd2
  )
  celltype_stats
}
