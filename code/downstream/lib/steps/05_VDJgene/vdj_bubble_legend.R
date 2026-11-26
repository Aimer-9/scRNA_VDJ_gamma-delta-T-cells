vdj_bubble_legend <- function() {
  list(
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical"),
    ggplot2::guides(size = ggplot2::guide_legend(nrow = 1), color = ggplot2::guide_legend(nrow = 1))
  )
}
