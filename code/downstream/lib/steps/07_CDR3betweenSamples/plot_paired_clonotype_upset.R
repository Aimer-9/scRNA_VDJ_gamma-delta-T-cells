plot_paired_clonotype_upset <- function(summary, intersections, set_order,
    max_intersections = 40L, title = "Paired-clonotype intersections") {
  if (!nrow(intersections)) return(ggplot2::ggplot() + ggplot2::theme_void(base_size = 14) +
    ggplot2::labs(title = paste(title, "— no eligible pairs")))
  shown <- if (is.null(max_intersections)) intersections else head(intersections, max_intersections)
  shown$x <- seq_len(nrow(shown))
  sets <- c(intersect(set_order, summary$totals$set), setdiff(summary$totals$set, set_order))
  size <- table(summary$membership$set)
  set_labels <- setNames(paste0(sets, " (", as.integer(size[sets]), ")"), sets)
  set_labels[is.na(size[sets])] <- paste0(sets[is.na(size[sets])], " (0)")
  dots <- expand.grid(x = shown$x, set = sets, stringsAsFactors = FALSE)
  dots$active <- mapply(function(x, set) set %in% strsplit(shown$members[x], ";", fixed = TRUE)[[1]], dots$x, dots$set)
  dots$set <- factor(dots$set, levels = rev(sets))
  active <- dots[dots$active, , drop = FALSE]
  connected <- active[shown$degree[match(active$x, shown$x)] > 1L, , drop = FALSE]
  theme <- ggplot2::theme(text = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 12), axis.title = ggplot2::element_text(size = 13),
    plot.caption = ggplot2::element_text(size = 12), panel.grid = ggplot2::element_blank())
  top <- ggplot2::ggplot(shown, ggplot2::aes(x, clonotypes)) +
    ggplot2::geom_col(width = .7, fill = "#0072B2") +
    ggplot2::geom_text(ggplot2::aes(label = clonotypes), vjust = -.4, size = 4.3) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .15))) +
    ggplot2::scale_x_continuous(limits = c(.5, nrow(shown) + .5), expand = c(0, 0)) +
    ggplot2::theme_bw(base_size = 14) + theme +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) +
    ggplot2::labs(x = NULL, y = "Distinct paired clonotypes")
  bottom <- ggplot2::ggplot(dots, ggplot2::aes(x, set)) +
    ggplot2::geom_point(color = "grey85", size = 2.8) +
    ggplot2::geom_line(data = connected, ggplot2::aes(group = x), orientation = "y", color = "black", linewidth = .5) +
    ggplot2::geom_point(data = active, size = 3) +
    ggplot2::scale_y_discrete(labels = set_labels, drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = shown$x, labels = shown$intersection,
      limits = c(.5, nrow(shown) + .5), expand = c(0, 0)) +
    ggplot2::theme_bw(base_size = 14) + theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)) +
    ggplot2::labs(x = "Exact intersection", y = NULL)
  plot <- patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(3, max(2, length(sets) * .3))) +
    patchwork::plot_annotation(title = title,
      caption = paste0("Showing ", nrow(shown), " of ", nrow(intersections),
        " exact intersections; all in CSV. Set labels give distinct paired-clonotype totals."))
  attr(plot, "publication_theme_override") <- theme
  plot
}
