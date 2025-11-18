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

cfus_worm <- readxl::read_excel(here::here(
  data_raw,
  "2025-10-20_gut_cfu.xlsx"
)) %>%
  rename(well = 'Well ID', count = "Count") %>%
  mutate(dilution = 10^dilution)

# Set global parameteline rs for Maximum likelihood estimator -----------------

# set the poisson threshold N. This should be a value over which you don't trust
# the counts. For a 90 mm peti dish a good value is
N <- 900

# set the MLE threshold NMLE. A good starting estimate is the ratio of the total
# area of the plate/spot to the average colony size. Used for calculating MPN.
# For a 100 mm petri dish a good value is 5000. For a 20 ul spot, a decent value
# is 500
NMLE <- 5000

# the output will be expressed in terms of absolute CFU in the amount that was
# plated or spotted. It is very important that the same spotting/plating volume
# be used for all dilutions. To convert to CFU/ml divide R by the spot/plating
# volume.
sampling_vol <- 0.08

# Maximum likehood estimators --------------------------------------------

# calculate CFU estimates in worm gut.
cfus_ml_estimates <- cfus_worm %>%
  filter(usethiswell == 1) %>%
  filter(count > 0) %>%
  nest(.by = c(strain_pair:plate)) %>%
  mutate(
    r = map(data, \(x) find_estimators(x$count, x$dilution, N = N, NMLE = NMLE))
  ) %>%
  unnest(r) %>%
  mutate(CFU_ml = r / sampling_vol, CFU_ml_stderr = stderr / sampling_vol)

# this now gives esimates of worm density in CFU/ml from the original 1000 ul
# that was extracted from the worms in step 3.4 of the main protocol. To get
# densities in terms of CFU/worm we need to know how many worms were in the
# samples that we extracted values in terms of worms

worm_density <- tibble::tribble(
  ~strain_pair  , ~mean_worm_count ,
  "A1287_A1977" ,             9500 , #1
  "E1287_E1977" ,             8550 , #2
  "A0403_A1287" ,              950 , #3
  "E0403_E1287" ,             3800 , #4
  "A0403_A1977" ,            12000 , #5
  "E0403_E1977" ,             9500 #6
)

# calculate CFUs per worm
cfus_worm_estimates <- left_join(
  cfus_ml_estimates,
  worm_density,
  by = join_by(strain_pair)
) %>%
  mutate(
    CFU_worm = CFU_ml / mean_worm_count,
    CFU_worm_stderr = CFU_ml_stderr / mean_worm_count
  )

# determine the ratios. This throws an error because data for some pairs do not
# exist due to plating the wrong dilutions
cfus_estimates_ratio <- cfus_ml_estimates %>%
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
    cfus_ml_estimates %>%
      dplyr::select(strain_pair, strainID) %>%
      distinct() %>%
      filter(strainID != "total") %>%
      rename(r_strain = strainID),
    by = join_by(strain_pair)
  )

# write output for others ------------------------------------------------
cfus_worm_estimates %>%
  dplyr::select(strain_pair:replicate, type, CFU_ml:CFU_worm_stderr) %>%
  write_tsv(here::here(data, "species_cfus_worm.tsv"))

cfus_estimates_ratio %>%
  rename(strainID = r_strain, r_stderr = r_e) %>%
  write_tsv(here::here(data, "species_ratios_worm.tsv"))
