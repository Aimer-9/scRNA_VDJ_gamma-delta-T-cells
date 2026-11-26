make_marker_summary <- function(seurat_obj) {
  seurat_obj@meta.data %>%
    filter(!is.na(MSH2_marker_cdr3)) %>%
    dplyr::count(group, sample_name, cell_type, MSH2_marker_cdr3, name = "n") %>%
    dplyr::group_by(group, sample_name, cell_type) %>%
    dplyr::mutate(percent = n / sum(n) * 100) %>%
    dplyr::ungroup()
}
