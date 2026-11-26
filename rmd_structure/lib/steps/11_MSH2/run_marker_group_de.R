run_marker_group_de <- function(seurat_obj, comparisons) {
    seurat_obj <- join_assay_layers_if_needed(seurat_obj)
    Idents(seurat_obj) <- "MSH2_marker_group"
    present_groups <- levels(droplevels(seurat_obj$MSH2_marker_group))
    group_counts <- table(seurat_obj$MSH2_marker_group)
    purrr::imap_dfr(comparisons, function(comparison, comparison_name) {
        ident_1 <- comparison[[1]]
        ident_2 <- comparison[[2]]
        if (!all(c(ident_1, ident_2) %in% present_groups)) {
            message("[SKIP] Missing cells for DE comparison: ", ident_1, " vs ", ident_2)
            return(tibble())
        }
        if (unname(group_counts[[ident_1]]) < 3 || unname(group_counts[[ident_2]]) < 3) {
            message("[SKIP] Too few cells for DE comparison: ", ident_1, " vs ", ident_2)
            return(tibble())
        }
        markers <- FindMarkers(seurat_obj, ident.1 = ident_1, ident.2 = ident_2, logfc.threshold = 0,
            min.pct = 0.05)
        markers %>% rownames_to_column("gene") %>% mutate(comparison = comparison_name, ident_1 = ident_1,
            ident_2 = ident_2, .before = 1)
    })
}
