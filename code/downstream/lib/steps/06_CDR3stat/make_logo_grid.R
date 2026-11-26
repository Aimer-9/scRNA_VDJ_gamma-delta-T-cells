make_logo_grid <- function(annotation, logo_set) {
  logo_plots <- imap(logo_set$groups, function(cell_types, group_name) {
    cell_type_title <- paste(cell_types, collapse = ", ")
    make_sequence_logo(
      annotation,
      logo_set$chain,
      logo_set$length,
      cell_types,
      paste0(logo_set$title, " Sequence Logo\nCell type: ", cell_type_title)
    )
  })
  wrap_plots(logo_plots, ncol = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}
