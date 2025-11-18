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
  "15102025_run2"
)

data <- here::here(
  "data",
  "c_elegans_gut_colonization",
  "15102025_run2"
)

# make processed data directory if it doesn't exist
fs::dir_create(data)

# Load data --------------------------------------------------------------

cfusT0mc <- readxl::read_excel(here::here(
  data_raw,
  "2025-10-15_overnight_monocultures.xlsx"
)) %>%
  rename(well = 'Well ID', count = "Count")

cfus <- map(
  fs::dir_ls(data_raw, regexp = "2025-10-20_sample"),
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

# estimates for T0 monocultures
cfus_ml_estimates_T0mc <- cfusT0mc %>%
  left_join(dilution_table, by = join_by(well)) %>%
  filter(usethiswell == 1) %>%
  filter(count > 0) %>%
  nest(.by = c(strainID:plate)) %>%
  mutate(
    r = map(data, \(x) find_estimators(x$count, x$dilution, N = N, NMLE = NMLE))
  ) %>%
  unnest(r) %>%
  mutate(CFU_ml = r / sampling_vol, CFU_ml_stderr = stderr / sampling_vol)

# starting concentrations of each species used to inoculate the experiment
cfus_ml_estimates_T0 <- cfus_ml_estimates_T0mc %>%
  left_join(tibble(
    strainID = c(
      "A0403",
      "E0403",
      "A1287",
      "E1287",
      "A1977",
      "E1977"
    ),
    vol_added = c(45, 37, 8, 20, 5, 17)
  )) %>%
  mutate(
    starting_conc_CFU_ml = CFU_ml * (vol_added / 1000) / 1,
    starting_conc_CFU_ml_stderr = CFU_ml_stderr * (vol_added / 1000) / 1
  ) %>%
  dplyr::select(
    strainID,
    type,
    starting_conc_CFU_ml,
    starting_conc_CFU_ml_stderr,
    CFU_ml,
    CFU_ml_stderr
  )

# this calculates the volume to add to hit approximately 1E7 of each species
# (for next time)
cfus_ml_estimates_T0 %>%
  filter(type == "ML_estimator") %>%
  mutate(toadd_ul = (2E7 * 1000) / CFU_ml) %>%
  mutate(across(starting_conc_CFU_ml:CFU_ml_stderr, scales::scientific))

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

# format the T0 counts so they are compatible with the T5 counts
cfus_ml_estimates_T0_fmt <- cfus_ml_estimates %>%
  dplyr::select(strain_pair) %>%
  distinct() %>%
  mutate(
    strain1 = str_split_i(strain_pair, pattern = "_", 1),
    strain2 = str_split_i(strain_pair, pattern = "_", 2)
  ) %>%
  pivot_longer(-strain_pair, values_to = "strainID") %>%
  dplyr::select(-name) %>%
  left_join(cfus_ml_estimates_T0, relationship = "many-to-many") %>%
  dplyr::select(
    strain_pair,
    strainID,
    type,
    CFU_ml = starting_conc_CFU_ml,
    CFU_ml_stderr = starting_conc_CFU_ml_stderr
  )

# now join fill in all the necessary experiment info so that
# data is compatible
cfus_ml_estimates_T0_fmt01 <- cfus_ml_estimates_T0_fmt %>%
  summarize(
    CFU_ml = sum(CFU_ml),
    CFU_ml_stderr = sum(CFU_ml_stderr),
    .by = c(strain_pair, type)
  ) %>%
  mutate(strainID = "total") %>%
  bind_rows(cfus_ml_estimates_T0_fmt) %>%
  mutate(day = 0) %>%
  expand_grid(replicate = c("A", "B", "C"))

# filter so that strain_pair and strainID are consistent between T0 and T5 dataframes
cfus_ml_estimates_T0_fmt02 <- cfus_ml_estimates %>%
  dplyr::select(strain_pair, strainID) %>%
  distinct() %>%
  semi_join(cfus_ml_estimates_T0_fmt01, .)

# combine day 0 with the other days and set some variables as factors
cfus_ml_estimates_full <- bind_rows(
  cfus_ml_estimates,
  cfus_ml_estimates_T0_fmt02
) %>%
  mutate(
    replicate = factor(replicate),
    day = factor(day)
  ) %>%
  dplyr::select(
    strain_pair,
    strainID,
    day,
    replicate,
    type,
    CFU_ml,
    CFU_ml_stderr
  ) %>%
  arrange(strain_pair, strainID, replicate, type, day)

# determine the ratios
cfus_estimates_ratio <- cfus_ml_estimates_full %>%
  mutate(y = errors::set_errors(CFU_ml, CFU_ml_stderr)) %>%
  summarize(
    r = y[strainID != "total"] / y[strainID == "total"],
    .by = c(strain_pair, day, replicate, type)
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
  )

# write output for others ------------------------------------------------

cfus_ml_estimates_full %>%
  write_tsv(here::here(data, "species_cfus_liquid.tsv"))

cfus_estimates_ratio %>%
  rename(strainID = r_strain, r_stderr = r_e) %>%
  write_tsv(here::here(data, "species_ratios_liquid.tsv"))
