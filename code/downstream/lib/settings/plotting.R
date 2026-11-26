# Shared palettes and fixed random seed. Per-step settings override these defaults.
publication_font_size <- 12
publication_title_size <- 14
publication_font_family_name <- "Arial"
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
if (is.na(downstream_seed) || downstream_seed < 0L) stop("Invalid TCR_RANDOM_SEED")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(downstream_seed)
group_levels <- c("Unexpanded", "Blank", "AB3", "ZOL", "PAN", "MSH2")
sample_name_levels <- c(
  "Unexpanded_4", "Unexpanded_5", "Unexpanded_7", "Blank_3",
  "Blank_4", "Blank_5", "AB3_1", "AB3_2", "AB3_3",
  "ZOL_6", "ZOL_7", "ZOL_8", "PAN_1", "PAN_2", "PAN_3",
  "MSH2_3", "MSH2_4", "MSH2_5"
)
cell_type_levels <- c(
  "Memory Vd2",
  "Pre-activated Vd2",
  "ZOL Effector Vd2",
  "ZOL FOXP3+ Vd2",
  "PAN Effector Vd2",
  "Naive Vd1",
  "Pre-activated Vd1",
  "Effector Vd1"
)

color_group <- c(
  "Unexpanded" = "#1f77b4",
  "Blank" = "#ff7f0e",
  "AB3" = "#2ca02c",
  "ZOL" = "#17becf",
  "PAN" = "#d62728",
  "MSH2" = "#9467bd"
)
color_sample_name <- c(
  "Unexpanded_4" = "#6BAED6",
  "Unexpanded_5" = "#3182BD",
  "Unexpanded_7" = "#08519C",
  "Blank_2" = "#BDBDBD", # Excluded sample retained in filtering audits.
  "Blank_3" = "#FDBF6F",
  "Blank_4" = "#FF7F00",
  "Blank_5" = "#B15928",
  "AB3_1" = "#A1D99B",
  "AB3_2" = "#31A354",
  "AB3_3" = "#006D2C",
  "ZOL_6" = "#9EDAE5",
  "ZOL_7" = "#17BECF",
  "ZOL_8" = "#087E8B",
  "PAN_1" = "#FB9A99",
  "PAN_2" = "#E31A1C",
  "PAN_3" = "#A50F15",
  "MSH2_3" = "#BCBDDC",
  "MSH2_4" = "#756BB1",
  "MSH2_5" = "#54278F"
)
color_celltype <- c(
  "Memory Vd2" = "#D55E00",
  "Pre-activated Vd2" = "#E69F00",
  "ZOL Effector Vd2" = "#CC79A7",
  "ZOL FOXP3+ Vd2" = "#7F3C8D",
  "PAN Effector Vd2" = "#E15759",
  "Naive Vd1" = "#009E73",
  "Pre-activated Vd1" = "#56B4E9",
  "Effector Vd1" = "#0072B2"
)
color_cellcycle <- c(
  "G1" = "#4E79A7",
  "S" = "#F28E2B",
  "G2M" = "#59A14F"
)
