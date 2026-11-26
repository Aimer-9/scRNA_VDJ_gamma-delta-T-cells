plot_effector_activation_score <- function(seurat_obj) {
    plot_data <- seurat_obj@meta.data %>% filter(!is.na(MSH2_marker_group), !is.na(effector_activation_score)) %>%
        mutate(MSH2_marker_group = factor(as.character(MSH2_marker_group), levels = marker_levels))
    if (nrow(plot_data) == 0) {
        return(NULL)
    }
    present_levels <- levels(droplevels(plot_data$MSH2_marker_group))
    comparisons <- list(c("Marker", "Control"),
    c("Marker", "Non-Marker"), c("Marker", "Naive"), c("Marker", "Effector"))
    comparisons <- comparisons[vapply(comparisons, function(x) all(x %in% present_levels), logical(1))]
    score_plot <- ggplot(plot_data, aes(x = MSH2_marker_group, y = effector_activation_score, fill = MSH2_marker_group)) +
        geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) + geom_jitter(width = 0.18, size = 0.25,
        alpha = 0.25) + scale_fill_manual(values = marker_colors, drop = FALSE) + theme_test() + theme(legend.position = "none") +
        xlab(NULL) + ylab("Effector activation module score") + labs(title = "Dominant CDR3-bearing Vd1 cells show effector activation score")
    if (length(comparisons) > 0) {
        score_plot <- score_plot + stat_compare_means(comparisons = comparisons, method = "wilcox.test",
            label = "p.format", hide.ns = FALSE, size = 4.23)
    }
    score_plot
}
