# Setup ------------------------------------------------------------------
library(tidyverse)
library(here)
library(fs)
library(patchwork)
library(scales)
library(legendry)

# global variables
data <- here::here(
  "data",
  "community_assembly_invitro"
)

figs <- here::here(
  "figs",
  "community_assembly_invitro"
)

# make processed data directory if it doesn't exist
fs::dir_create(data)
fs::dir_create(figs)

# Plotting functions -----------------------------------------------------

barplot_fun <- function(df, x, facetformula) {
  ggplot(df) +
    geom_bar(
      aes(y = f, x = {{ x }}, fill = strainID),
      color = "black",
      linewidth = 0.25,
      stat = "identity"
    ) +
    facet_grid(as.formula(facetformula)) +
    scale_fill_manual(values = hambi_colors) +
    scale_y_continuous(
      limits = c(0, 1.01),
      expand = c(0, 0),
      labels = percent
    ) +
    labs(x = "", y = "", fill = "") +
    guides(x = legendry::guide_axis_nested(type = "box")) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      panel.background = element_blank(),
      axis.line.x = element_line(color = "grey20"),
      axis.line.y = element_line(color = "grey20"),
      legend.title = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}
no_y_strip <- function() {
  theme(strip.background.y = element_blank(), strip.text.y = element_blank())
}

# different species colors - can modify as needed
hambi_colors <- c(
  `HAMBI_1287` = "#6DA3EE",
  `HAMBI_1977` = "#F1C82E",
  `HAMBI_0403` = "#FB8A5C",
  `HAMBI_2659` = "#624090",
  `HAMBI_1972` = "#26818E",
  `HAMBI_1292` = "#32702C",
  `HAMBI_1923` = "#FC2EDB",
  `HAMBI_1279` = "#FE1C35",
  `HAMBI_1299` = "#BEEF60",
  `HAMBI_1896` = "#1C26FB",
  `HAMBI_0097` = "#F0DACB",
  `HAMBI_1988` = "#D71C76",
  `HAMBI_0006` = "#870DAE",
  `HAMBI_2792` = "#0DFE32",
  `HAMBI_3031` = "#FC94D1",
  `HAMBI_2160` = "#16EEA5",
  `HAMBI_0105` = "#00F5F7",
  `HAMBI_3237` = "#956616",
  `HAMBI_2494` = "#DABBF3",
  `HAMBI_2164` = "#DF26FD",
  `HAMBI_0262` = "#8D324F",
  `HAMBI_2443` = "#9DE0C5",
  `HAMBI_2159` = "#92950D",
  `HAMBI_1842` = "#F489FD"
)

# Read and format data ---------------------------------------------------
df01 <- read_tsv(here::here(data, "species_abundances.tsv")) %>%
  mutate(
    # this is to make the name more informative when plotting
    strep_conc_ugml_fct = factor(
      paste0(strep_conc_ugml, "μg/ml"),
      levels = c("0μg/ml", "5μg/ml", "50μg/ml", "500μg/ml", "5000μg/ml"),
      ordered = TRUE
    ),
    # this is to make the name more informative when plotting
    c_elegans_fct = factor(
      paste0("Ce", stringr::str_to_title(c_elegans)),
      levels = c("CeNo", "CeYes")
    ),
    # this is to make the name more informative when plotting
    bacteria_anc_evo_rename = factor(
      if_else(bacteria_anc_evo == "anc", "BacSensitive", "BacResistant"),
      levels = c("BacSensitive", "BacResistant")
    ),
    strainID = factor(strainID, levels = names(hambi_colors))
  )

counts_f <- df01 %>%
  group_by(sample) %>%
  mutate(f = count_correct / sum(count_correct)) %>%
  ungroup()


p01 <- counts_f %>%
  filter(c_elegans == "init") %>%
  barplot_fun(
    df = .,
    x = replicate,
    facetformula = "bacteria_anc_evo_rename ~ ."
  ) +
  no_y_strip() +
  labs(title = NULL, subtitle = "Starting inoculum")

p03 <- counts_f %>%
  filter(c_elegans != "init") %>%
  filter(strep_conc_ugml_fct != 0) %>%
  barplot_fun(
    df = .,
    x = interaction(replicate, c_elegans_fct),
    facetformula = "bacteria_anc_evo_rename ~ strep_conc_ugml_fct"
  ) +
  labs(title = NULL, subtitle = "Streptomycin treatments")

pfinal_bac <- p01 +
  p03 +
  plot_annotation(title = "Bacterial community composition") +
  plot_layout(guides = 'collect', widths = c(1, 6)) &
  theme(legend.position = 'bottom')


# save
ggsave(
  here::here(figs, "community_barplots.svg"),
  plot = pfinal_bac,
  device = "svg",
  width = 8,
  height = 6,
  units = "in"
)
