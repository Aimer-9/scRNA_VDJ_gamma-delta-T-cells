add_fixed_umap_coordinates <- function(plot, xlim = NULL, ylim = NULL) {
  # UMAP panels must keep identical x/y scaling. Patchwork grids need the
  # coordinate system applied to every child plot, not just the last panel.
  if (inherits(plot, "patchwork")) {
    return(plot & coord_fixed(xlim = xlim, ylim = ylim) & theme_umap_arrows())
  }
  plot + coord_fixed(xlim = xlim, ylim = ylim) + theme_umap_arrows()
}
