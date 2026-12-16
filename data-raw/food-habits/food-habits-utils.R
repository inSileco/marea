# data-raw-only helpers for the food habits pipeline (food-habits.R):
# loading and standardizing the raw DFO extracts. The estimators are part of
# marea (R/food-habits.R).

# Resolve the location of an input .RData file from installed package data
# or local project files.
resolve_food_habits_path <- function(file_name) {
  pkg_path <- system.file("data-raw", "food-habits", file_name, package = "marea")
  if (nzchar(pkg_path) && file.exists(pkg_path)) {
    return(pkg_path)
  }

  local_path <- file.path("data-raw", "food-habits", file_name)
  if (file.exists(local_path)) {
    return(local_path)
  }

  stop("Could not locate file: ", file_name, call. = FALSE)
}

# Load raw food-habits inputs from local .RData files, with a placeholder
# branch for authenticated Mar.datawrangling retrieval.
load_food_habits_inputs <- function(source_mode = c("local_rdata", "mar_datawrangling")) {
  source_mode <- match.arg(source_mode)

  if (identical(source_mode, "mar_datawrangling")) {
    # TODO(client): Replace this placeholder with authenticated Mar.datawrangling code.
    stop(
      "source_mode = 'mar_datawrangling' is a placeholder. ",
      "Client-provided authenticated retrieval code is still required.",
      call. = FALSE
    )
  }


  stomach_fp <- resolve_food_habits_path("GROUNDFISH_STOMACH_DATA_VW.RData")
  species_fp <- resolve_food_habits_path("GROUNDFISH_GSSPECIES.RData")

  load(stomach_fp)
  load(species_fp)

  if (!exists("STOMACH_DATA_VW") || !exists("GSSPECIES")) {
    stop("Loaded files do not contain STOMACH_DATA_VW and/or GSSPECIES.", call. = FALSE)
  }

  list(
    STOMACH_DATA_VW = STOMACH_DATA_VW,
    GSSPECIES = GSSPECIES
  )
}

# Standardize raw stomach and species data into analysis-ready tables,
# including predator/prey species-name joins.
standardize_food_habits <- function(stomach_raw, species_raw) {
  species_lookup <- species_raw |>
    dplyr::mutate(
      species_code = as.integer(CODE),
      common_name = stringr::str_squish(as.character(COMM)),
      latin_name = stringr::str_squish(as.character(SPEC))
    ) |>
    dplyr::select(species_code, common_name, latin_name)

  pred_species <- species_lookup |>
    dplyr::rename(
      pred_code = species_code,
      pred_common = common_name,
      pred_latin = latin_name
    )

  prey_species <- species_lookup |>
    dplyr::rename(
      prey_code = species_code,
      prey_common = common_name,
      prey_latin = latin_name
    )

  food_habits_stomach <- stomach_raw |>
    dplyr::mutate(
      SDATE = as.Date(SDATE),
      year = as.integer(format(SDATE, "%Y")),
      month = as.integer(format(SDATE, "%m")),
      pred_code = as.integer(SPEC),
      prey_code = as.integer(PREYSPECCD)
    ) |>
    dplyr::left_join(pred_species, by = "pred_code") |>
    dplyr::left_join(prey_species, by = "prey_code") |>
    dplyr::mutate(
      stomach_content_wt = dplyr::if_else(!is.na(STOWGT) & !is.na(EMPTYWGT), STOWGT - EMPTYWGT, NA_real_),
      has_prey_record = !is.na(prey_code)
    ) |>
    janitor::clean_names() |>
    dplyr::select(
      !c("stime", "spec", "preyspeccd")
    )

  list(
    stomach = food_habits_stomach,
    species_lookup = species_lookup
  )
}
