# One A4 page: retained cells form the central flow; removals branch to the right.
plot_qc_workflow <- function(stages, family = "Arial") {
  if (!nrow(stages)) stop("No cell-filtering stages available")
  grid::grid.newpage()
  at <- function(x) grid::unit(x, "inches")
  text <- function(label, x, y, size = 12, face = "plain", color = "#202020", just = "centre") {
    grid::grid.text(label, at(x), at(y), just = just,
      gp = grid::gpar(fontfamily = family, fontsize = max(12, size), fontface = face, col = color, lineheight = 1))
  }
  count <- function(x) if (is.finite(x)) format(x, big.mark = ",", trim = TRUE, scientific = FALSE) else "—"
  percent <- function(x) if (is.finite(x)) sprintf("%.1f%%", x) else "—"
  box <- function(x, y, width, height, fill, border) {
    grid::grid.roundrect(at(x), at(y), width = at(width), height = at(height), r = at(.06),
      gp = grid::gpar(fill = fill, col = border, lwd = .8))
  }
  arrow <- function(x, y) grid::grid.lines(at(x), at(y),
    arrow = grid::arrow(length = at(.08), type = "closed"), gp = grid::gpar(col = "#7B858E", lwd = .9))
  text("Cell filtering workflow", .5, 11.12, 18, "bold", just = "left")
  text("Sequential cell exclusion and retention", .5, 10.75, just = "left")
  box(2.85, 10.08, 4.7, .7, "#F3F5F7", "#9CA6AF")
  text("Initial GEX cells", 2.85, 10.22, 13, "bold")
  text(paste0("n = ", count(stages$before_cells[1])), 2.85, 9.96, 14)
  text("EXCLUDED CELLS", 6.6, 10.08, 12, "bold", color = "#A54B45")
  y <- seq(9.0, 2.05, length.out = nrow(stages))
  height <- if (nrow(stages) <= 6) .95 else .78
  arrow(c(2.85,2.85), c(9.73, y[1] + height/2 + .03))
  for (i in seq_len(nrow(stages))) {
    if (i > 1) arrow(c(2.85,2.85), c(y[i-1] - height/2 - .02, y[i] + height/2 + .03))
    box(2.85, y[i], 4.7, height, "#EFF5FA", "#6991AE")
    text(stages$title[i], 2.85, y[i] + .23, 13, "bold")
    text(stages$rule[i], 2.85, y[i], 12)
    retained <- paste0("Retained: ", count(stages$after_cells[i]), "  (", percent(stages$cumulative_retention_percent[i]), ")")
    text(retained, 2.85, y[i] - .23, 14, "bold", "#245577")
    arrow(c(5.23,5.37), c(y[i],y[i]))
    box(6.6, y[i], 2.42, .72, "#FCF3F1", "#D4A6A1")
    text(paste0("Removed: ", count(stages$filtered_cells[i])), 6.6, y[i] + .12, 12, "bold", "#A54B45")
    text(paste0(percent(stages$percent_removed[i]), " of stage input"), 6.6, y[i] - .13, 12)
  }
  if (!all(stages$counts_available))
    text("Template: observed cell counts were not supplied.", .5, 1.25, 12, "bold", "#A54B45", just = "left")
  text("Retained percentages: fraction of initial GEX cells.", .5, .98, just = "left")
  text("Removed percentages: fraction of cells entering each filter.", .5, .73, just = "left")
  text("Sample rechecks are shown only when they remove cells.", .5, .48, just = "left")
  invisible(NULL)
}
