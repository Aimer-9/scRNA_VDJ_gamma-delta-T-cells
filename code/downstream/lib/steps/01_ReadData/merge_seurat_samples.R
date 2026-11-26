merge_seurat_samples <- function(seurat_list, sample_ids) {
  if (length(seurat_list) == 1) {
    return(RenameCells(seurat_list[[1]], add.cell.id = sample_ids[1]))
  }

  merge(seurat_list[[1]],
    seurat_list[2:length(seurat_list)],
    add.cell.ids = sample_ids
  )
}
