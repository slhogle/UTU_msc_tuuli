# Setup ------------------------------------------------------------------

# libraries
library(here)
library(tidyverse)
library(errors)
library(readxl)
library(fs)
source(here::here("R", "utils_cfus.R"))

# global variables
data_raw <- here::here(
  "_data_raw",
  "c_elegans_gut_colonization",
  "10102025_run1_aborted"
)
data <- here::here(
  "data",
  "c_elegans_gut_colonization",
  "10102025_run1_aborted"
)

figs <- here::here(
  "figs",
  "c_elegans_gut_colonization",
  "10102025_run1_aborted"
)

# make processed data directory if it doesn't exist
fs::dir_create(data)
fs::dir_create(figs)

# Load data --------------------------------------------------------------

cfus <- map(
  fs::dir_ls(data_raw, regexp = "*.xlsx"),
  readxl::read_excel
) %>%
  purrr::list_rbind() %>%
  rename(well = 'Well ID', count = "Count")

# Set global parameteline rs for Maximum likelihood estimator -----------------

# set the poisson threshold N. This should be a value over which you don't trust
# the counts for the 20 ul spotting assay a good value for this is 50
N <- 50

# set the MLE threshold NMLE. A good starting estimate is the ratio of the total
# area of the plate/spot to the average colony size. Used for calculating MPN.
# For a 100 mm petri dish a good value is 5000. For a 20 ul spot, a decent value
# is 500
NMLE <- 500

# the output will be expressed in terms of absolute CFU in the amount that was
# plated or spotted. It is very important that the same spotting/plating volume
# be used for all dilutions. To convert to CFU/ml divide R by the spot/plating
# volume. E.g., if these are counts from the 13-well spot assay the value is
# usually 20 ul or 0.02 mL
sampling_vol <- 0.02

# these are dilutions that are spotted in each well
dilution_table <- read_tsv(here::here(data_raw, "dilution_table.tsv"))

# Maximum likehood estimators --------------------------------------------

# We also use a censored Poisson estimator. In practice they are almost the
# same...

# calculate CFU estimates after 5 days growth
cfus_ml_estimates <- cfus %>%
  left_join(dilution_table, by = join_by(well)) %>%
  filter(usethiswell == 1) %>%
  filter(count > 0) %>%
  nest(.by = c(strain_pair:plate)) %>%
  mutate(
    r = map(data, \(x) find_estimators(x$count, x$dilution, N = N, NMLE = NMLE))
  ) %>%
  unnest(r) %>%
  mutate(CFU_ml = r / sampling_vol, CFU_ml_stderr = stderr / sampling_vol)

# these are the cell densities used to inoculate the experiment. It was based on
# using cell concentrations (CFU/ml) from a past overnight growth of these
# species
cfu_ml_day0 <- read_tsv(here::here(data_raw, "2025-10-12_day0_allsamples.tsv"))

# combine day 0 with the other days and set some variables as factors
cfus_ml_estimates_full <- bind_rows(cfus_ml_estimates, cfu_ml_day0) %>%
  dplyr::select(
    strain_pair,
    strainID,
    day,
    replicate,
    strep_ugml,
    type,
    CFU_ml,
    CFU_ml_stderr
  ) %>%
  arrange(strain_pair, strainID, replicate, type, day) %>%
  mutate(
    replicate = factor(replicate),
    day = factor(day),
    strep_ugml = factor(strep_ugml)
  )

# determine the ratios
cfus_estimates_ratio <- cfus_ml_estimates_full %>%
  mutate(y = errors::set_errors(CFU_ml, CFU_ml_stderr)) %>%
  reframe(
    r = y[strainID != "total"] / y[strainID == "total"],
    .by = c(strain_pair, strep_ugml, day, replicate, type)
  ) %>%
  mutate(r_e = errors::errors(r)) %>%
  mutate(r = errors::drop_errors(r))

cfus_estimates_ratio <-
  left_join(
    cfus_estimates_ratio,
    cfus_ml_estimates_full %>%
      dplyr::select(strain_pair, strainID) %>%
      distinct() %>%
      filter(strainID != "total") %>%
      rename(r_strain = strainID),
    by = join_by(strain_pair)
  ) %>%
  rename(strainID = r_strain, r_stderr = r_e)


# Plots ------------------------------------------------------------------

pratio <- cfus_estimates_ratio %>%
  filter(type == "ML_estimator") %>%
  ggplot(aes(x = day, y = r, shape = replicate)) +
  geom_pointrange(
    aes(ymin = r - r_stderr, ymax = r + r_stderr, color = strainID),
    size = 0.75,
    position = position_dodge(width = 0.3)
  ) +
  geom_line(
    aes(x = day, y = r, group = replicate, color = strainID),
    position = position_dodge(width = 0.3)
  ) +
  facet_grid(strep_ugml ~ strain_pair) +
  labs(
    y = "Percent strain",
    x = "Experiment day",
    shape = "Replicate",
    color = "Species"
  ) +
  scale_y_continuous(labels = scales::percent)

ggsave(
  here::here(figs, "liquid_ratios.svg"),
  plot = pratio,
  device = "svg",
  width = 7,
  height = 4
)

pcfu <- cfus_ml_estimates_full %>%
  filter(type == "ML_estimator") %>%
  ggplot(aes(x = day, y = CFU_ml, color = strainID, shape = replicate)) +
  geom_line(
    aes(
      x = day,
      y = CFU_ml,
      group = interaction(replicate, strainID),
      color = strainID
    ),
    position = position_dodge(width = 0.3),
    na.rm = TRUE
  ) +
  geom_pointrange(
    aes(ymin = CFU_ml - CFU_ml_stderr, ymax = CFU_ml + CFU_ml_stderr),
    size = 0.5,
    position = position_dodge(width = 0.3),
    na.rm = TRUE
  ) +
  facet_grid(strep_ugml ~ strain_pair) +
  labs(
    y = "CFU/ml",
    x = "Experiment day",
    shape = "Replicate",
    color = "Species"
  ) +
  scale_y_log10(labels = scales::label_log(), breaks = c(1E7, 1E8, 1E9, 1E10))

ggsave(
  here::here(figs, "liquid_cfus.svg"),
  plot = pcfu,
  device = "svg",
  width = 7,
  height = 4
)

# write output for others ------------------------------------------------

cfus_ml_estimates_full %>%
  write_tsv(here::here(data, "species_cfus_liquid.tsv"))

cfus_estimates_ratio %>%
  write_tsv(here::here(data, "species_ratios_liquid.tsv"))
