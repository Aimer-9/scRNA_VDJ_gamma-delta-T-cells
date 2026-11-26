plot_umap_centroid_distances <- function(distance_table) {
    if (nrow(distance_table) == 0) {
        return(NULL)
    }
    plot_data <- distance_table %>% mutate(reference_group = factor(reference_group, levels = marker_levels))
    ggplot(plot_data, aes(x = reference_group, y = distance_to_reference_centroid, fill = reference_group)) +
        geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) + geom_jitter(width = 0.18, size = 0.35,
        alpha = 0.35) + scale_fill_manual(values = marker_colors, drop = FALSE) + theme_test() + theme(legend.position = "none") +
        xlab("Reference Vd1 state centroid") + ylab("Marker-cell UMAP distance to centroid") + labs(title = "Dominant CDR3 cells are compared to Vd1 state centroids")
}
