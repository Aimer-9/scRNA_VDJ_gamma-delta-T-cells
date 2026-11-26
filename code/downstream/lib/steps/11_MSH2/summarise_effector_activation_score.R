summarise_effector_activation_score <- function(seurat_obj) {
  seurat_obj@meta.data %>%
    filter(!is.na(MSH2_marker_group), !is.na(effector_activation_score)) %>%
    group_by(MSH2_marker_group) %>%
    summarise(
      n = n(),
      mean_score = mean(effector_activation_score, na.rm = TRUE),
      median_score = median(effector_activation_score, na.rm = TRUE),
      sd_score = sd(effector_activation_score, na.rm = TRUE),
      .groups = "drop"
    )
}
