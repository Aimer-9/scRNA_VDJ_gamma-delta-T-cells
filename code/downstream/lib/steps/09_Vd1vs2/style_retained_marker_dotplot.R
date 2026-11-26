style_retained_marker_dotplot <- function(plot) {
  plot + theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
  )
}
