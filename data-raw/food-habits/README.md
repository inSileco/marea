# Food Habits Documentation

This folder contains the food-habits processing workflow used to generate data products related to the food habits database for use in the MAREA package.

This README file document provides details on the processing steps and output formats.

For more specific documentation, refer to in-line comments of the processing script (`food-habits.R`) and to the package help of the methods implemented (`?estimate_mean_diet`, `?estimate_predator_contribution`). The estimators are part of `marea` (`R/food-habits.R`); see also the *Exploring the Food Habits data* vignette.

## Recommended dataset to use for exploration

Use `food_habits_stomach` as the complete stomach/prey table.


## 1) Code documentation

Documentation is available in:

- `food-habits.R` documents the end-to-end workflow and output tables.
- `food-habits-utils.R` holds the data-raw-only helpers: loading and standardizing the raw DFO extracts.
- `R/food-habits.R` (package) holds the estimators: `estimate_mean_diet()` (which also selects dominant prey with `top_n`) and `estimate_predator_contribution()`, documented in their help pages, and the internal helpers (`fh_*()`) for exclusions, code grouping and sampling effort.

Refer to these files for detailed documentation on methods, their implementation and their outputs.

## 2) Processing overview

Main script: `data-raw/food-habits/food-habits.R`

Pipeline steps:

1. Load source `.RData` inputs (`GROUNDFISH_STOMACH_DATA_VW.RData`, `GROUNDFISH_GSSPECIES.RData`).
2. Standardize and join species labels (predator + prey), and convert the stomach table to an `ea_data` object (value: prey weight, `pwt_value`).
3. Summarise sampling effort by year and predator.
4. Filter to configured priority predators (`ea.subset()`) and optional grouped codes.
5. Build three indicator outputs with the package estimators, returned as `ea_data` objects:
   - mean diet by stratum (`estimate_mean_diet()`),
   - dominant prey time series (`estimate_mean_diet(top_n = 5)`),
   - predator contribution on focal prey (`estimate_predator_contribution()`).
6. Save the package data with `usethis::use_data(...)`.

## 3) Key configuration defaults (from `food-habits.R`)

- Priority predators (`priority_predator_codes`): 10, 11, 16, 14, 23, 40 (redfish are recorded as 23, REDFISH UNSEPARATED).
- Priority prey (`priority_prey_codes`): 60, 2211, 6411, 6400.
- Mean-diet grouping: `c("year", "strat", "pred_code")`.
- Dominant-prey grouping: `c("year", "pred_code")`.
- Predator-contribution grouping: `c("year", "nafo_zone", "prey_code")`.
- Length breaks: `seq(0, 150, by = 5)`.
- Excluded prey codes (`excluded_prey_codes`): parasites, digested remains and non-food items; `NULL` keeps all prey.
- Mean-diet denominator mode default: `"usable_predators"` (see note below).

## 4) Output datasets

The datasets, their columns and metadata are documented in the package help: `?food_habits_stomach`, `?food_habits_species`, `?food_habits_sampling`, `?food_habits_mean_diet_stratified`, `?food_habits_dominant_prey_timeseries` and `?food_habits_prey_predation`. All but `food_habits_species` are `ea_data` objects; their value columns end in `_value` (e.g. `mean_diet_prop_value`).

## 5) Note on `denominator mode`

We add a note on the `denominator_mode` argument in `estimate_mean_diet()`, which also applies to the dominant prey dataset. 

Options:

- `"usable_predators"` (default): denominator includes predators with at least one usable prey row after filtering. This means that predators without usable prey data (prey removed or stomach empty) are removed from the calculations. 
- `"all_sampled_predators"`: denominator includes all sampled predators with valid predator ID/stratum/length-bin fields, including predators without usable prey rows.

Why this matters:

- It changes `n_predators`, and therefore changes `mean_diet_weight`, `mean_diet_prop`, and `mean_occurrence_prop`.
- In datasets with many empty or unusable stomach records, `"all_sampled_predators"` usually produces lower prey means/proportions/occurrence than `"usable_predators"` because the denominator is larger.
- `"usable_predators"` is a conditional estimate (among predators with usable prey information), while `"all_sampled_predators"` is closer to a whole-sampled-predator estimate.

The `mean_diet_denominator_mode` configuration object controls this option globally in the `food-habits.R` processing script.

***Careful consideration should be given to this before generating the outputs.***

## 6) Reproducibility

To regenerate outputs, run:

```r
source("data-raw/food-habits/food-habits.R")
```

The script refreshes the package `data/` objects via `usethis::use_data(...)`. See also the *How to: Update Datasets* vignette.
