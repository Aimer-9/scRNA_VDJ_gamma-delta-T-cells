vdj_bubble_size_scale <- function(size_range = c(1, 15)) {
  ggplot2::scale_size_continuous(limits = c(0, 100), breaks = c(25, 50, 75), range = size_range)
}
