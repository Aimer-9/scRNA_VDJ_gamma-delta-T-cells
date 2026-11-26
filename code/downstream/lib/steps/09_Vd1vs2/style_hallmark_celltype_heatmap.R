style_hallmark_celltype_heatmap <- function(plot) {
  plot +
    coord_fixed() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5)
    )
}
