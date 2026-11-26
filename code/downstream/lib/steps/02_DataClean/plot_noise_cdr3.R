plot_noise_cdr3 <- function(annotation, chain_name, noise_pool, legend_position) {
  summarise_cdr3_by_sample(annotation) %>%
    mutate(is_noise = ifelse(cdr3 %in% noise_pool, TRUE, FALSE)) %>%
    filter(chain == chain_name) %>%
    ggplot(aes(x = rank, y = percent, color = is_noise)) +
    geom_point(size = 0.5, alpha = 0.5) +
    facet_wrap(~sample_name, scales = "free_y", nrow = 6) +
    theme_test() +
    scale_color_manual(values = noise_colors) +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = legend_position
    ) +
    labs(title = paste(chain_name, "CDR3 Noise Marking"))
}
