add_fixed_umap_coordinates <- function(plot, xlim = NULL, ylim = NULL) {
    if (inherits(plot, "patchwork")) {
        return(plot & coord_fixed(xlim = xlim, ylim = ylim) & theme_umap_arrows())
    }
    plot + coord_fixed(xlim = xlim, ylim = ylim) + theme_umap_arrows()
}
