plot_retained_trdv_violin <- function(seurat_obj) {
    plot_obj <- subset_retained_vd1_vd2(seurat_obj)
    genes <- present_genes(plot_obj, c("TRDV1", "TRDV2"))
    if (!length(genes))
        return(plot_empty("TRDV1/TRDV2 genes not found in object"))
    FetchData(plot_obj, vars = genes) %>% rownames_to_column("cell_id") %>% as_tibble() %>% left_join(plot_obj@meta.data %>%
        rownames_to_column("cell_id") %>% select(cell_id, cell_type), by = "cell_id") %>% pivot_longer(cols = all_of(genes),
        names_to = "gene", values_to = "expression") %>% mutate(cell_type = factor(as.character(cell_type),
        levels = retained_vd1_vd2_cell_types)) %>% ggplot(aes(cell_type, expression, fill = cell_type)) +
        geom_violin(scale = "width", trim = TRUE) + geom_boxplot(width = 0.08, outlier.shape = NA) +
        facet_wrap(~gene, scales = "free_y", ncol = 1) + scale_fill_manual(values = color_celltype, guide = "none") +
        theme_test() + theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1))
}
