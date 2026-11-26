plot_empty <- function(title, subtitle = NULL) {
  ggplot2::ggplot() +
    ggplot2::theme_void() +
    ggplot2::labs(title = title, subtitle = subtitle)
}
