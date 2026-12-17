# Food habits database
# Run code line-by-line.

library(dplyr)
library(here)

# From Manon Cassista-Da-Ros from January 2025
# updated by Jamie C. Tam September 10, 2025
# updated by inSileco team February 2026
# updated by inSileco team December 2026: datasets are ea_data objects, built
#   with the package's food habits estimators (R/food-habits.R).

# Citation:
# @article{CookandBundy2010,
# author = {Adam M. Cook, Alida Bundy},
# city = {Dartmouth, Nova Scotia},
# institution = {Fisheries and Oceans Canada, Bedford Institute of Oceanography},
# journal = {Canadian Technical Report of Fisheries and Aquatic Science},
# pages = {1-140},
# title = {The Food Habits Database: an update, determination of sampling adequacy and estimation of diet for key species},
# volume = {2884},
# year = {2010}
# }

# Datasets created by this script:
# - food_habits_stomach (ea_data): standardized stomach/prey records with species names.
# - food_habits_species (data.frame): species code dictionary for predator/prey lookups.
# - food_habits_sampling (ea_data): sampling effort by year and predator.
# - food_habits_mean_diet_stratified (ea_data): mean diet by year, stratum and predator.
# - food_habits_dominant_prey_timeseries (ea_data): dominant prey by year and predator.
# - food_habits_prey_predation (ea_data): predator contributions to focal prey consumption.

# ------------------- Load functions -------------------
# The estimators are part of marea (R/food-habits.R). Load the development
# version of the package so the datasets are built with the code in this
# repository (this also gives access to the internal fh_*() helpers).
devtools::load_all(here())
# Raw-data loading and standardization helpers (data-raw only).
source(here("data-raw", "food-habits", "food-habits-utils.R"))


# ------------------- User-configurable settings -------------------

# Set source_mode to "mar_datawrangling" when client credentials/code are available.
# TODO: Implementation should be done in function `load_food_habits_inputs()` in food-habits-utils.R
source_mode <- "local_rdata"

# Priority species discussed with managers/assessment leads.
# Use species codes as stable identifiers; comments are for readability.
priority_predator_codes <- c(
  10, # COD(ATLANTIC)
  11, # HADDOCK
  16, # POLLOCK
  14, # SILVER HAKE
  23, # REDFISH UNSEPARATED -- redfish stomachs are recorded under 23
      # (Sebastes sp.); code 20 (REDFISH, S. marinus) has no stomach records.
  40 # AMERICAN PLAICE
)
priority_prey_codes <- c(
  60, # HERRING(ATLANTIC)
  2211, # PANDALUS BOREALIS
  6411, # SEA URCHIN (GREEN)
  6400 # SEA URCHINS
)

# Optional predator/prey grouping (code-based): a table of the codes to
# recode (`code`), with their new code and label. NULL for no grouping.
# Example:
# prey_groups <- data.frame(
#   code = c(2210, 2211),     # PANDALUS SP. + PANDALUS BOREALIS
#   new_code = 2211,          # keep canonical code
#   new_label = "PANDALUS SPP"
# )
predator_groups <- NULL
prey_groups <- NULL

# Grouping controls for summary products.
# Add/remove fields based on desired output granularity.
mean_diet_group_vars <- c("year", "strat", "pred_code")
dominant_prey_group_vars <- c("year", "pred_code")
# NAFO areas are grouped as recorded in nafo_zone, which mixes divisions and
# subdivisions (e.g. 4VN, 4VS, 4XP, 5ZE), as in the first contract. To group
# by division instead, use "nafo_division" (pending DFO's decision).
prey_predation_group_vars <- c("year", "nafo_zone", "prey_code")
sampling_group_vars <- c("year", "pred_code")

# Predator length classes (cm) used by the mean diet estimates.
mean_diet_length_breaks <- seq(0, 150, by = 5)

# Prey codes excluded from diet products (parasites, digested remains,
# artefacts). Set to NULL to retain all prey codes.
excluded_prey_codes <- fh_excluded_prey_codes()

# Denominator mode for mean-diet metrics:
# - "usable_predators": only predators with at least one usable prey row after
#   prey/weight/exclusion filters (historical behavior).
# - "all_sampled_predators": all sampled predators with non-missing
#   pred_seq/strat/length-bin, even if no usable prey row remains.
mean_diet_denominator_mode <- "usable_predators"

# Dominance/predation reporting thresholds.
dominant_prey_top_n <- 5
dominant_prey_min_prop <- NULL
dominant_prey_min_occurrence <- NULL
prey_predation_top_n_predators <- NULL
prey_predation_min_contribution <- NULL

# Data sources of the indicators: the stomach table mixes several sampling
# programs (datasource GS: ecosystem (RV) survey, with survey strata; SS, SCS,
# ILS, GPS, LPM, HS: other programs, mostly without strata). NULL keeps all
# programs, as in the first contract. Note that the mean diet still uses only
# stomachs with a survey stratum, while sampling and predator contributions
# use all of them. Set to "GS" to build every indicator from the RV survey
# only (pending DFO's decision).
indicator_datasources <- NULL

# Metadata shared by the ea_data objects.
food_habits_region <- "Maritimes"
food_habits_location <- "DFO Maritimes stomach sampling (RV survey and other programs), NAFO Divisions 3 to 5"
indicator_location <- "Ecosystem (RV) survey, NAFO Divisions 4VWX and 5YZ"
# Short form, as for the other marea datasets; full reference in the help pages.
food_habits_citation <- "Cook and Bundy 2010"

# ------------------- Build data products -------------------

inputs <- load_food_habits_inputs(source_mode = source_mode)
std <- standardize_food_habits(
  stomach_raw = inputs$STOMACH_DATA_VW,
  species_raw = inputs$GSSPECIES
)

food_habits_species <- std$species_lookup

# Stomach records as ea_data; prey weight (g) is the value column.
food_habits_stomach <- ea_data(
  data = std$stomach,
  value_col = "pwt",
  data_type = "Stomach contents",
  region = food_habits_region,
  location_descriptor = food_habits_location,
  units = "g",
  source_citation = food_habits_citation
)

# Stomachs used by the indicators (see indicator_datasources).
if (is.null(indicator_datasources)) {
  food_habits_input <- food_habits_stomach
  indicator_location <- food_habits_location
} else {
  food_habits_input <- ea.subset(food_habits_stomach, "datasource", indicator_datasources)
  food_habits_input@meta$location_descriptor <- indicator_location
}

# Sampling effort, all predators.
food_habits_sampling <- ea_data(
  data = fh_sampling(food_habits_input@data, group_vars = sampling_group_vars),
  value_col = c("n_stomachs", "n_empty", "prop_empty", "n_with_usable_prey", "n_unweighed"),
  data_type = "Food habits sampling effort",
  region = food_habits_region,
  location_descriptor = indicator_location,
  units = "count or proportion",
  source_citation = food_habits_citation
)

# Single processed table for the diet products:
# - stomachs of the priority predators only
# - optional prey/predator grouping
food_habits_processed <- ea.subset(food_habits_input, "pred_code", priority_predator_codes)
food_habits_processed@data <- food_habits_processed@data |>
  fh_group_codes(prey_groups, code_var = "prey_code", label_var = "prey_common") |>
  fh_group_codes(predator_groups, code_var = "pred_code", label_var = "pred_common")
priority_prey_codes_processed <- fh_map_grouped_codes(priority_prey_codes, prey_groups)

# Output 1 (stratified mean diet): year + survey stratum + predator, with
# length-stratified estimation inside estimate_mean_diet().
food_habits_mean_diet_stratified <- estimate_mean_diet(
  food_habits_processed,
  group_vars = mean_diet_group_vars,
  length_breaks = mean_diet_length_breaks,
  excluded_prey_codes = excluded_prey_codes,
  denominator_mode = mean_diet_denominator_mode
)

# Output 2 (dominant prey): year + predator, keeping dominant prey only.
food_habits_dominant_prey_timeseries <- estimate_mean_diet(
  food_habits_processed,
  group_vars = dominant_prey_group_vars,
  length_breaks = mean_diet_length_breaks,
  excluded_prey_codes = excluded_prey_codes,
  denominator_mode = mean_diet_denominator_mode,
  top_n = dominant_prey_top_n,
  min_diet_prop = dominant_prey_min_prop,
  min_occurrence_prop = dominant_prey_min_occurrence
)

# Output 3 (predator contribution on focal prey): year + NAFO division + prey.
food_habits_prey_predation <- estimate_predator_contribution(
  ea.subset(food_habits_processed, "prey_code", priority_prey_codes_processed),
  group_vars = prey_predation_group_vars,
  excluded_prey_codes = excluded_prey_codes,
  top_n_predators = prey_predation_top_n_predators,
  min_predator_contribution = prey_predation_min_contribution
)

usethis::use_data(
  food_habits_stomach,
  food_habits_species,
  food_habits_sampling,
  food_habits_mean_diet_stratified,
  food_habits_dominant_prey_timeseries,
  food_habits_prey_predation,
  overwrite = TRUE
)

# Figures and tables of these datasets are shown in the vignette
# vignettes/food-habits.Rmd ("Exploring the Food Habits data").
