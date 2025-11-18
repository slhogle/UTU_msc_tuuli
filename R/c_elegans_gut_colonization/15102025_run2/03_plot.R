# Setup ------------------------------------------------------------------

# libraries
library(here)
library(tidyverse)

# global variables
data_raw <- here::here(
  "_data_raw",
  "c_elegans_gut_colonization",
  "15102025_run2"
)

data <- here::here(
  "data",
  "c_elegans_gut_colonization",
  "15102025_run2"
)

figs <- here::here(
  "figs",
  "c_elegans_gut_colonization",
  "15102025_run2"
)

# make processed data and figs directory if it doesn't exist
fs::dir_create(data)
fs::dir_create(figs)

# Read data --------------------------------------------------------------

species_cfus_liquid <- readr::read_tsv(here::here(
  data,
  "species_cfus_liquid.tsv"
)) %>%
  mutate(replicate = factor(replicate), day = factor(day)) %>%
  filter(type == "ML_estimator")

species_cfus_worm <- readr::read_tsv(here::here(
  data,
  "species_cfus_worm.tsv"
)) %>%
  mutate(replicate = factor(replicate), day = factor(day)) %>%
  filter(type == "ML_estimator")

species_ratios_liquid <- readr::read_tsv(here::here(
  data,
  "species_ratios_liquid.tsv"
)) %>%
  mutate(replicate = factor(replicate), day = factor(day)) %>%
  filter(type == "ML_estimator")

species_ratios_worm <- readr::read_tsv(here::here(
  data,
  "species_ratios_worm.tsv"
)) %>%
  mutate(replicate = factor(replicate), day = factor(day)) %>%
  filter(type == "ML_estimator")


# Plot  ------------------------------------------------------------------

p1 <- species_ratios_liquid %>%
  ggplot(aes(x = day, y = r, shape = replicate)) +
  geom_pointrange(
    aes(ymin = r - r_stderr, ymax = r + r_stderr),
    color = "orangered",
    size = 0.75,
    position = position_dodge(width = 0.3)
  ) +
  geom_pointrange(
    data = species_ratios_worm,
    aes(ymin = r - r_stderr, ymax = r + r_stderr),
    color = "dodgerblue",
    size = 1,
    position = position_dodge(width = 0.3)
  ) +
  geom_line(
    aes(x = day, y = r, group = replicate),
    color = "orangered",
    position = position_dodge(width = 0.3)
  ) +
  facet_wrap(~ strain_pair + strainID, ncol = 3) +
  labs(
    y = "Percent strain",
    x = "Experiment day",
    shape = "Replicate",
  ) +
  scale_y_continuous(labels = scales::percent) +
  theme_bw()

# save
ggsave(
  here::here(figs, "cfu_counts.svg"),
  plot = p1,
  device = "svg",
  width = 7,
  height = 5,
  units = "in"
)
