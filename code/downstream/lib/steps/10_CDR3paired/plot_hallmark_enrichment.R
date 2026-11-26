plot_hallmark_enrichment <- function(hallmark_enrichment, top_n = 10) {
  if (is.null(hallmark_enrichment) || nrow(as.data.frame(hallmark_enrichment)) == 0) {
    return(NULL)
  }
  parse_ratio <- function(ratio_str) {
    sapply(
      strsplit(as.character(ratio_str), "/"),
      function(x) as.numeric(x[1]) / as.numeric(x[2])
    )
  }
  plot_data <- as.data.frame(hallmark_enrichment) %>%
    mutate(
      Ratio = parse_ratio(GeneRatio),
      Description = str_replace(ID, "HALLMARK_", "")
    ) %>%
    slice_min(p.adjust, n = top_n)

  ggplot(plot_data, aes(x = Ratio, y = reorder(Description, Ratio), fill = p.adjust)) +
    geom_col(width = 0.75, color = "white", linewidth = 0.3) +
    scale_fill_gradient2(
      low = "#8B0000",
      mid = "#F2F2F2",
      high = "#003366",
      midpoint = 0.05
    ) +
    scale_x_continuous(labels = abs, expand = expansion(mult = c(0.3, 0.3))) +
    theme_test() +
    theme(axis.title.y = element_blank()) +
    labs(x = "Gene Ratio", title = "MSigDB Hallmark Enrichment") +
    geom_vline(xintercept = 0, color = "black")
}
