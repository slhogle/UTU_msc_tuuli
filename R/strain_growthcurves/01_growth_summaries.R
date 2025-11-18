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


# Estimate growth rates --------------------------------------------------

# We use a spline based estimate to estimate growth rates. See notebooks for
# additional details

gcurves_thin_sm <- gcurves_thin_sm %>%
  # make uniq id
  mutate(id = paste0(batch, "|", bioscreen_plate, "|", bioscreen_well))

set.seed(45278)
many_spline <- growthrates::all_splines(
  OD600_rollmean ~ hours | id,
  data = gcurves_thin_sm,
  spar = 0.5
)
# get results from the spline fit objects
many_spline_res <- growthrates::results(many_spline)

# attach metadata back

many_spline_res_md <- left_join(
  many_spline_res,
  distinct(
    dplyr::select(
      gcurves_thin_sm,
      id,
      strainID,
      bacteria_anc_evo,
      strep_conc_ugml,
      batch,
      bioscreen_plate,
      bioscreen_well
    )
  )
) %>%
  dplyr::select(-id)


# Get maximum carrying capacity ------------------------------------------

# Here we will just collect the maximum observed density for each growth curve which is the same as the carrying capactiy K

many_k_res_md <- gcurves_thin_sm %>%
  summarize(
    K = max(OD600),
    .by = c(
      strainID,
      bacteria_anc_evo,
      strep_conc_ugml,
      batch,
      bioscreen_plate,
      bioscreen_well
    )
  )

# Combine mu and K estimates ---------------------------------------------

left_join(many_k_res_md, many_spline_res_md) %>%
  # some rearranging and removing uneeded columns
  dplyr::select(strainID, bacteria_anc_evo, strep_conc_ugml, K, mumax) %>%
  # combine files and save for later
  write_tsv(here::here(data, "growth_summaries.tsv"))
