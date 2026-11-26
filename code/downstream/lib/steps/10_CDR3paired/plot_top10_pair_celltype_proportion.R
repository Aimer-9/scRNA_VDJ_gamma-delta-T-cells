plot_top10_pair_celltype_proportion <- function(seurat_obj) {
  # For each top paired TRD+TRG clone, show which annotated cell types contain
  # its cells. This answers whether an expanded clone is concentrated in one
  # state or spread across multiple Vd1/Vd2 states. The first bar is a reference
  # distribution from all paired TRD+TRG Vd2 clone cells, so ranked clones can
  # be compared against the overall Vd2-clone background.
  plot_metadata <- seurat_obj@meta.data %>%
    mutate(
      rank_top10 = factor(
        as.character(rank_top10),
        levels = paste0("rank_", seq_len(top_rank_n), "_pair")
      ),
      cell_type = factor(cell_type, levels = cell_type_levels)
    )

  ranked_clone_data <- plot_metadata %>%
    filter(!is.na(rank_top10), !is.na(cell_type)) %>%
    group_by(rank_top10, cell_type) %>%
    summarise(n = dplyr::n(), .groups = "drop") %>%
    group_by(rank_top10) %>%
    mutate(celltype_percent = n / sum(n) * 100) %>%
    ungroup() %>%
    transmute(
      clone_group = as.character(rank_top10),
      cell_type,
      n,
      celltype_percent
    )

  all_vd2_clone_data <- plot_metadata %>%
    filter(
      !is.na(cell_type),
      str_detect(as.character(cell_type), "Vd2"),
      !is.na(TRD), TRD != "",
      !is.na(TRG), TRG != ""
    ) %>%
    group_by(cell_type) %>%
    summarise(n = dplyr::n(), .groups = "drop") %>%
    mutate(
      clone_group = "All Vd2 clones",
      celltype_percent = n / sum(n) * 100
    ) %>%
    select(clone_group, cell_type, n, celltype_percent)

  bind_rows(all_vd2_clone_data, ranked_clone_data) %>%
    mutate(
      clone_group = factor(
        clone_group,
        levels = c("All Vd2 clones", paste0("rank_", seq_len(top_rank_n), "_pair"))
      )
    ) %>%
    ungroup() %>%
    ggplot(aes(x = clone_group, y = celltype_percent, fill = cell_type)) +
    geom_col(color = "white", width = 0.8) +
    scale_fill_manual(values = color_celltype, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
    theme_test() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    xlab("Paired TRD+TRG clone group") +
    ylab("Percentage of Clone Cells (%)") +
    labs(fill = "Cell Type")
}
