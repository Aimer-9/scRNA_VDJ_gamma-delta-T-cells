summarise_regulons <- function(auc_matrix, groups) {
    group_levels <- unique(groups)
    mean_matrix <- vapply(group_levels, function(group_name) rowMeans(auc_matrix[, groups == group_name,
        drop = FALSE]), numeric(nrow(auc_matrix)))
    if (is.null(dim(mean_matrix))) {
        mean_matrix <- matrix(mean_matrix, ncol = 1L)
    }
    rownames(mean_matrix) <- rownames(auc_matrix)
    colnames(mean_matrix) <- group_levels
    row_sd <- apply(mean_matrix, 1, sd)
    row_sd[is.na(row_sd) | row_sd == 0] <- 1
    z_matrix <- sweep(mean_matrix, 1, rowMeans(mean_matrix), "-")
    z_matrix <- sweep(z_matrix, 1, row_sd, "/")
    specificity <- apply(z_matrix, 1, function(x) max(x) - min(x))
    top_regulons <- names(sort(specificity, decreasing = TRUE))
    mean_stats <- as.data.frame(mean_matrix) %>% tibble::rownames_to_column("regulon") %>% pivot_longer(-regulon,
        names_to = "group", values_to = "mean_auc")
    z_stats <- as.data.frame(z_matrix) %>% tibble::rownames_to_column("regulon") %>% pivot_longer(-regulon,
        names_to = "group", values_to = "zscore")
    stats <- mean_stats %>% left_join(z_stats, by = c("regulon", "group")) %>% mutate(specificity = specificity[regulon])
    list(mean = mean_matrix, zscore = z_matrix, specificity = specificity, top_regulons = top_regulons,
        stats = stats)
}
