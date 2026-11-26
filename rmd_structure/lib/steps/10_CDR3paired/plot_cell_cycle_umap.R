plot_cell_cycle_umap <- function(cds) {
    umap <- reducedDims(cds)$UMAP
    if (is.null(umap)) {
        stop("Missing UMAP reducedDims(cds)$UMAP for cell-cycle plotting.", call. = FALSE)
    }
    if (!"Phase" %in% colnames(colData(cds))) {
        stop("Missing Phase column in Monocle3 colData for cell-cycle plotting.", call. = FALSE)
    }
    plot_data <- tibble(cell_id = colnames(cds), UMAP_1 = umap[, 1], UMAP_2 = umap[, 2], Phase = factor(as.character(colData(cds)$Phase),
        levels = names(color_cellcycle)))
    umap_plot <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2, color = Phase)) + geom_point(size = 0.8,
        alpha = 0.85) + scale_color_manual(values = color_cellcycle, na.value = "grey80", drop = FALSE) +
        theme(legend.position = "right") + NoAxes()
    add_fixed_umap_coordinates(umap_plot)
}
