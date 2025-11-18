# Setup ------------------------------------------------------------------
library(tidyverse)
library(here)
library(growthrates)

# global variables
data <- here::here(
  "data",
  "strain_growthcurves"
)

figs <- here::here(
  "figs",
  "strain_growthcurves"
)

# make processed data directory if it doesn't exist
fs::dir_create(data)
fs::dir_create(figs)

# Read growth curves -----------------------------------------------------

# raw data from the Bioscreen has been already processed and tidied into a more
# usable format

gcurves_thin_sm <- readr::read_tsv(here::here(
  data,
  "gcurves_combined_formatted_smoothed.tsv"
))

# Plot growth curves -----------------------------------------------------

# some simple plots of growth curves for each strain

pgrowth_curves <- gcurves_thin_sm %>%
  ggplot(
    aes(
      x = hours,
      y = OD600_rollmean,
      group = interaction(bioscreen_plate, bioscreen_well),
      color = bacteria_anc_evo
    )
  ) +
  geom_line() +
  facet_grid(strep_conc_ugml ~ strainID)

# save
ggsave(
  here::here(figs, "growth_curves.svg"),
  plot = pgrowth_curves,
  device = "svg",
  width = 8,
  height = 6,
  units = "in"
)

# Analysis of growth rates -----------------------------------------------

# here you can work on some of your own analysis!

# Microbiologists calculate a malthusean fitness parameter for a particular
# mutation as the simple ratio of growth rates of a strain and a mutant in the
# absence of antibiotic selection. A fitness value < 1 indicates a "cost of
# resistance. How does the evolution of streptomycin resistance affect the
# species in this study?
