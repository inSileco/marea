# Food habits: diet estimators
#
# `estimate_mean_diet()` and `estimate_predator_contribution()` compute the
# food habits indicators shipped with marea (`food_habits_*` datasets) from
# `food_habits_stomach`, and return `ea_data` objects. The internal `fh_*()`
# functions below were first developed in data-raw/food-habits/ during the
# first MAREA contract, and rewritten for the package.

#' Estimate mean diet from food habits data
#'
#' Estimates the diet composition of predators from stomach contents, by
#' predator length class and survey stratum of the ecosystem (RV) surveys. Use it to recompute
#' [food_habits_mean_diet_stratified] or [food_habits_dominant_prey_timeseries]
#' for other predators, prey, groupings or settings.
#'
#' @details
#' For each predator stomach, the weight of each prey and its proportion of
#' the stomach contents are computed. These are averaged within predator
#' length classes and survey strata, then combined across length classes and
#' across strata, weighted by the number of predators sampled (or by
#' `length_weights` and `strata_weights` when supplied). Missing prey are
#' counted as zeros, so that means are taken over all predators in the
#' denominator.
#'
#' With the default weights, the estimate equals the plain mean over the
#' predators in the denominator: length classes and strata only change the
#' estimate when other weights are supplied, such as survey abundance by
#' length class or stratum area. Such weights are not supplied for the
#' `marea` datasets, so they are sample means, not survey-weighted estimates.
#'
#' `denominator_mode` sets which predators count in the denominators:
#' `"usable_predators"` (default) keeps predators with at least one usable
#' prey record after exclusions, which gives the diet of feeding predators;
#' `"all_sampled_predators"` also counts empty stomachs and stomachs with only
#' excluded prey, which gives lower means. Stomachs whose prey records have no
#' weight carry no information on the diet by weight: they are left out of
#' both denominators. They are common outside the ecosystem (RV) survey (see
#' [food_habits_stomach]).
#'
#' By default, `excluded_prey_codes` removes parasites, highly digested or
#' unidentified remains and non-food items (codes 1099, 7000, 7100, 7101,
#' 7110, 7111, 7113, 7116, 9000-9003, 9100, 9200, 9500, 9600, 9650, 9700 and
#' 9800).
#'
#' Prey are ranked within each group by descending `mean_diet_weight`; prey
#' with equal weights share a rank. `top_n`, `min_diet_prop` and
#' `min_occurrence_prop` keep only the dominant prey, as in
#' [food_habits_dominant_prey_timeseries]. With ties, `top_n` can keep more
#' than `top_n` prey.
#'
#' @param x Stomach contents: [food_habits_stomach], or a subset of it made
#'   with [ea.subset()].
#' @param group_vars Columns that define each estimate, e.g. `c("year",
#'   "pred_code")` for one diet per predator and year. Readable labels
#'   (`pred_common`, `prey_common`) are added for code columns.
#' @param length_breaks Breaks of the predator length classes (cm). Predators
#'   outside the breaks are dropped.
#' @param denominator_mode `"usable_predators"` or `"all_sampled_predators"`;
#'   see Details.
#' @param retain_strata,retain_length_bins Logical; keep survey strata or
#'   predator length classes separate in the output instead of combining them.
#' @param top_n Optional; keep the prey ranked `top_n` or better in each
#'   group (ties share a rank).
#' @param min_diet_prop,min_occurrence_prop Optional; keep prey whose mean
#'   diet proportion or occurrence is at least this value.
#' @param excluded_prey_codes Prey codes removed before estimation; see
#'   Details. Use `NULL` to keep all prey.
#' @param length_weights,strata_weights Optional data frames of weights for
#'   length classes and strata: a `weight` column, and the columns the weights
#'   vary with, among the grouping columns, `strat` and `length_bin` (as
#'   `"[30,35)"`). Every length class or stratum in the data needs a weight.
#'   By default, the number of predators sampled, which makes the estimate a
#'   plain mean over the predators in the denominator.
#' @param weight_var Name of the prey weight column.
#'
#' @return An `ea_data` object (a tibble if `group_vars` has no `year`), with
#'   one row per prey within each group, and the value columns
#'   `mean_diet_weight_value` (mean prey weight per predator, g),
#'   `mean_diet_prop_value` (mean proportion of the prey in the stomach
#'   contents, by weight) and `mean_occurrence_prop_value` (proportion of
#'   predators with the prey), along with `n_predators`, `n_strata` and
#'   `prey_rank`.
#'
#' @seealso [food_habits_mean_diet_stratified],
#'   [food_habits_dominant_prey_timeseries], [estimate_predator_contribution()]
#' @export
#' @examples
#' data("food_habits_stomach", package = "marea")
#' cod <- ea.subset(food_habits_stomach, "pred_code", 10)
#' cod <- ea.subset(cod, "year", 2010:2024)
#'
#' # Mean diet of Atlantic cod by year
#' cod_diet <- estimate_mean_diet(cod, group_vars = c("year", "pred_code"))
#' cod_diet
#'
#' # Share of herring in the diet of cod
#' plot(ea.subset(cod_diet, "prey_code", 60), value_col = "mean_diet_prop_value")
#'
#' # The three dominant prey of each year
#' estimate_mean_diet(cod, group_vars = c("year", "pred_code"), top_n = 3)
#'
#' # Prey making up at least 10% of the diet by weight
#' estimate_mean_diet(cod, group_vars = c("year", "pred_code"), min_diet_prop = 0.1)
#'
#' # Diet by survey stratum, with 10 cm predator length classes
#' estimate_mean_diet(
#'   cod,
#'   group_vars = c("year", "pred_code"),
#'   retain_strata = TRUE,
#'   length_breaks = seq(0, 150, by = 10)
#' )
#'
#' # Count empty stomachs too: the diet of all sampled predators
#' estimate_mean_diet(
#'   cod,
#'   group_vars = c("year", "pred_code"),
#'   denominator_mode = "all_sampled_predators"
#' )
#'
#' # Keep every prey code, including parasites and digested remains
#' estimate_mean_diet(cod, group_vars = c("year", "pred_code"), excluded_prey_codes = NULL)
#'
#' # Custom strata weights, such as stratum areas: a `weight` column and the
#' # columns the weights vary with. Here every stratum counts the same.
#' strata <- data.frame(strat = sort(unique(stats::na.omit(cod@data$strat))), weight = 1)
#' estimate_mean_diet(cod, group_vars = c("year", "pred_code"), strata_weights = strata)
estimate_mean_diet <- function(
    x,
    group_vars = c("year", "strat", "pred_code"),
    length_breaks = seq(0, 150, by = 5),
    denominator_mode = c("usable_predators", "all_sampled_predators"),
    retain_strata = FALSE,
    retain_length_bins = FALSE,
    top_n = NULL,
    min_diet_prop = NULL,
    min_occurrence_prop = NULL,
    excluded_prey_codes = fh_excluded_prey_codes(),
    length_weights = NULL,
    strata_weights = NULL,
    weight_var = "pwt_value") {
  denominator_mode <- match.arg(denominator_mode)
  dat <- fh_as_data(x, weight_var)

  diet <- fh_mean_diet(
    dat,
    group_vars = group_vars,
    weight_var = weight_var,
    length_breaks = length_breaks,
    length_weights = length_weights,
    strata_weights = strata_weights,
    excluded_prey_codes = excluded_prey_codes,
    denominator_mode = denominator_mode,
    retain_strata = retain_strata,
    retain_length_bins = retain_length_bins
  )

  # Dominant prey filters (formerly estimate_dominant_prey()).
  filtered <- !is.null(top_n) || !is.null(min_diet_prop) || !is.null(min_occurrence_prop)
  if (!is.null(min_diet_prop)) {
    diet <- dplyr::filter(diet, mean_diet_prop >= min_diet_prop)
  }
  if (!is.null(min_occurrence_prop)) {
    diet <- dplyr::filter(diet, mean_occurrence_prop >= min_occurrence_prop)
  }
  if (!is.null(top_n)) {
    diet <- dplyr::filter(diet, prey_rank <= top_n)
  }
  if (filtered) {
    diet <- dplyr::arrange(
      diet,
      dplyr::across(dplyr::all_of(group_vars)),
      prey_rank
    )
  }

  fh_as_ea_data(
    diet,
    value_col = c("mean_diet_weight", "mean_diet_prop", "mean_occurrence_prop"),
    x = x,
    data_type = if (filtered) "Dominant prey" else "Mean diet",
    units = "g or proportion",
    denominator_mode = denominator_mode
  )
}

#' Estimate predator contributions to the consumption of prey
#'
#' Takes the prey's point of view: for each group, the weight of prey found in
#' the stomachs of each predator, and each predator's share of the total. Use
#' it to recompute [food_habits_prey_predation] for other prey, predators or
#' groupings.
#'
#' Prey codes in `excluded_prey_codes` are removed first (see
#' [estimate_mean_diet()]). Predators are ranked within each group by
#' descending prey weight.
#'
#' Shares are among the predators in `x` only: subset `x` to some predators
#' and the shares are among those predators, not all species that eat the
#' prey. They are sums of the prey weight found in the stomachs sampled, not
#' survey-stratified estimates of consumption: they depend on how many
#' stomachs of each predator were sampled, and are not corrected for predator
#' abundance or consumption rates.
#'
#' @inheritParams estimate_mean_diet
#' @param x Stomach contents: [food_habits_stomach], or a subset of it made
#'   with [ea.subset()], usually restricted to the prey of interest.
#' @param group_vars Columns that define each group, e.g. `c("year",
#'   "nafo_zone", "prey_code")`. The predator is always added. `nafo_zone`
#'   holds the NAFO area as recorded (a division or a subdivision); use
#'   `nafo_division` to group subdivisions into their division.
#' @param top_n_predators Optional; keep the `top_n_predators` predators of
#'   each group.
#' @param min_predator_contribution Optional; keep predators whose share of
#'   the group's consumed weight is at least this value.
#'
#' @return An `ea_data` object (a tibble if `group_vars` has no `year`), with
#'   one row per predator within each group, and the value columns
#'   `prey_weight_total_value` (prey weight found in the predator's stomachs,
#'   g) and `predator_weight_prop_value` (the predator's share of the prey
#'   weight found in the stomachs of the predators in `x`), along with `n_prey_records`, `n_stomachs` and `predator_rank`.
#'
#' @seealso [food_habits_prey_predation], [estimate_mean_diet()]
#' @export
#' @examples
#' data("food_habits_stomach", package = "marea")
#' herring <- ea.subset(food_habits_stomach, "prey_code", 60)
#'
#' contrib <- estimate_predator_contribution(
#'   herring,
#'   group_vars = c("year", "prey_code"),
#'   top_n_predators = 3
#' )
#' contrib
#'
#' # Predators eating at least a quarter of the herring found in stomachs,
#' # by NAFO division
#' estimate_predator_contribution(
#'   herring,
#'   group_vars = c("year", "nafo_zone", "prey_code"),
#'   min_predator_contribution = 0.25
#' )
estimate_predator_contribution <- function(
    x,
    group_vars = c("year", "nafo_zone", "prey_code"),
    top_n_predators = NULL,
    min_predator_contribution = NULL,
    excluded_prey_codes = fh_excluded_prey_codes(),
    weight_var = "pwt_value") {
  dat <- fh_as_data(x, weight_var)

  out <- fh_prey_pressure(
    dat,
    group_vars = group_vars,
    weight_var = weight_var,
    excluded_prey_codes = excluded_prey_codes
  )
  if (!is.null(min_predator_contribution)) {
    out <- dplyr::filter(out, predator_weight_prop >= min_predator_contribution)
  }
  if (!is.null(top_n_predators)) {
    out <- dplyr::filter(out, predator_rank <= top_n_predators)
  }

  fh_as_ea_data(
    out,
    value_col = c("prey_weight_total", "predator_weight_prop"),
    x = x,
    data_type = "Predator contribution to prey consumption",
    units = "g or proportion"
  )
}

# ---- internal: ea_data input and output -------------------------------------

# Data frame behind `x` (an ea_data object or a data frame), checked for the
# prey weight column.
fh_as_data <- function(x, weight_var) {
  dat <- if (methods::is(x, "ea_data")) {
    x@data
  } else if (is.data.frame(x)) {
    x
  } else {
    stop("x must be an ea_data object such as food_habits_stomach, or a data frame.", call. = FALSE)
  }
  if (!(weight_var %in% names(dat))) {
    stop("Prey weight column '", weight_var, "' not found in x.", call. = FALSE)
  }
  dat
}

# Wrap an estimator output as ea_data, carrying the input's metadata. Outputs
# without a year column (estimates pooled across years) stay tibbles, as
# ea_data requires a year.
fh_as_ea_data <- function(out, value_col, x, data_type, units, ...) {
  if (!("year" %in% names(out))) {
    return(out)
  }
  meta <- if (methods::is(x, "ea_data")) x@meta else list()
  species <- if ("pred_common" %in% names(out)) {
    paste(sort(unique(stats::na.omit(out$pred_common))), collapse = ", ")
  } else {
    NA_character_
  }
  ea_data(
    data = out,
    value_col = value_col,
    data_type = data_type,
    region = meta$region %||% "Maritimes",
    location_descriptor = meta$location_descriptor %||% "Not specified",
    units = units,
    species = species,
    source_citation = meta$source_citation %||% "No citation provided",
    ...
  )
}

# ---- internal: diet composition figure ----------------------------------------

# Stacked bars of diet composition by year, used by
# plot(<ea_data>, style = "diet_composition") (R/plot-ea_data.R). `df` is the
# data slot with the plotted column already renamed to `value`; `value_col` is
# its original name, used for the axis label. Returns the plot and its labels.
fh_plot_diet_composition <- function(df, value_col, top_n = 8, ...) {
  # Predator contributions: split bars by predator, one panel per prey.
  # Diet: split bars by prey, one panel per predator.
  by_predator <- "predator_rank" %in% names(df)
  fill_var <- if (by_predator) "pred_common" else "prey_common"
  facet_var <- if (by_predator) "prey_common" else "pred_common"
  if (!(fill_var %in% names(df))) {
    stop("Style 'diet_composition' requires a food habits indicator with a '", fill_var, "' column.", call. = FALSE)
  }

  # Bars stack values within a year, so other dimensions must be single-valued.
  for (v in intersect(c("strat", "nafo_division", "nafo_zone", "length_bin"), names(df))) {
    if (dplyr::n_distinct(df[[v]]) > 1) {
      stop(
        "Style 'diet_composition' shows one bar per year: select a single '", v,
        "' with ea.subset() first.",
        call. = FALSE
      )
    }
  }

  keep <- df |>
    dplyr::group_by(.data[[fill_var]]) |>
    dplyr::summarise(total = sum(.data$value, na.rm = TRUE), .groups = "drop") |>
    dplyr::slice_max(.data$total, n = top_n, with_ties = FALSE) |>
    dplyr::pull(.data[[fill_var]])

  facet_cols <- intersect(facet_var, names(df))
  has_other <- any(!(df[[fill_var]] %in% keep))
  levels <- c(keep, if (has_other) "Other")
  plot_dat <- df |>
    dplyr::mutate(
      .fill = dplyr::if_else(.data[[fill_var]] %in% keep, .data[[fill_var]], "Other"),
      .fill = factor(.data$.fill, levels = levels)
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("year", ".fill", facet_cols)))) |>
    dplyr::summarise(value = sum(.data$value, na.rm = TRUE), .groups = "drop")

  # Distinct colours for the main categories, grey for "Other".
  colours <- stats::setNames(
    c(grDevices::hcl.colors(length(keep), "Dark 3"), if (has_other) "grey75"),
    levels
  )
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = .data$year, y = .data$value, fill = .data$.fill)) +
    ggplot2::geom_col(position = "stack", ...) +
    ggplot2::scale_fill_manual(values = colours)
  if (length(facet_cols) == 1 && dplyr::n_distinct(plot_dat[[facet_cols]]) > 1) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_cols)), ncol = 1)
  }

  value_labels <- c(
    mean_diet_weight_value = "Mean prey weight per predator (g)",
    mean_diet_prop_value = "Mean proportion of the diet (by weight)",
    mean_occurrence_prop_value = "Proportion of predators with the prey",
    prey_weight_total_value = "Prey weight in stomachs (g)",
    predator_weight_prop_value = "Share of the prey weight in stomachs"
  )
  y_lab <- if (value_col %in% names(value_labels)) value_labels[[value_col]] else value_col

  list(
    plot = p,
    labs = list(y = y_lab, fill = if (by_predator) "Predator" else "Prey")
  )
}

# ---- internal: estimators ---------------------------------------------------

# Mean diet. Survey cells are group x stratum x predator length class. In each
# cell, the mean of each prey over the predators counted (a prey not eaten
# counts as zero). Cell means are combined over length classes within strata
# with `length_weights`, then over strata with `strata_weights`. Both default
# to the number of predators counted, which makes the result the plain mean
# over the predators counted.
#
# Returns one row per prey eaten in each group, for every reported unit of the
# group (the group, and its strata or length classes when retained), with
# zeros where the prey was not eaten in that unit.
fh_mean_diet <- function(
    data,
    group_vars = c("year", "strat", "pred_code"),
    weight_var = "pwt",
    prey_var = "prey_code",
    predator_id_var = "pred_seq",
    strata_var = "strat",
    length_var = "flen",
    length_breaks = seq(0, 150, by = 5),
    excluded_prey_codes = fh_excluded_prey_codes(),
    denominator_mode = c("usable_predators", "all_sampled_predators"),
    retain_strata = FALSE,
    retain_length_bins = FALSE,
    length_weights = NULL,
    strata_weights = NULL) {
  denominator_mode <- match.arg(denominator_mode)
  if (length(group_vars) == 0) {
    stop("group_vars must name at least one column.", call. = FALSE)
  }
  if (length(length_breaks) < 2) {
    stop("length_breaks must give at least two breaks.", call. = FALSE)
  }
  fh_check_cols(data, group_vars, "group_vars")
  fh_check_cols(data, c(weight_var, prey_var, predator_id_var, strata_var, length_var), "x")

  retain_strata <- isTRUE(retain_strata) || strata_var %in% group_vars
  retain_length_bins <- isTRUE(retain_length_bins)
  groups <- fh_with_labels(data, group_vars)
  prey <- fh_with_labels(data, prey_var)
  cell <- unique(c(groups, strata_var, "length_bin"))
  # Strata are weighted at this level; estimates are reported by unit.
  level <- unique(c(groups, strata_var, if (retain_length_bins) "length_bin"))
  unit <- unique(c(groups, if (retain_strata) strata_var, if (retain_length_bins) "length_bin"))

  sampled <- data |>
    dplyr::mutate(length_bin = fh_length_bins(.data[[length_var]], length_breaks)) |>
    dplyr::filter(
      !is.na(.data[[predator_id_var]]),
      !is.na(.data[[strata_var]]),
      !is.na(.data$length_bin)
    )
  usable <- fh_exclude_prey(sampled, prey_var, excluded_prey_codes) |>
    dplyr::filter(
      !is.na(.data[[prey_var]]),
      !is.na(.data[[weight_var]]),
      .data[[weight_var]] >= 0
    )

  # Predators counted in each cell. Stomachs whose usable prey have no weight
  # carry no information on the diet by weight: they are counted in neither
  # mode.
  if (denominator_mode == "usable_predators") {
    counted <- usable
  } else {
    unweighed <- fh_exclude_prey(sampled, prey_var, excluded_prey_codes) |>
      dplyr::filter(!is.na(.data[[prey_var]])) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(predator_id_var))) |>
      dplyr::summarise(
        .weighed = any(!is.na(.data[[weight_var]]) & .data[[weight_var]] >= 0),
        .groups = "drop"
      ) |>
      dplyr::filter(!.data$.weighed)
    counted <- dplyr::anti_join(sampled, unweighed, by = predator_id_var)
  }
  cells <- counted |>
    dplyr::distinct(dplyr::across(dplyr::all_of(c(cell, predator_id_var)))) |>
    dplyr::count(dplyr::across(dplyr::all_of(cell)), name = "n_predators")

  # Mean of each prey per cell: sums over predators, divided by the predators
  # counted in the cell.
  cell_means <- usable |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(cell, predator_id_var, prey)))) |>
    dplyr::summarise(prey_weight = sum(.data[[weight_var]]), .groups = "drop") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(cell, predator_id_var)))) |>
    dplyr::mutate(
      .total = sum(.data$prey_weight),
      prey_prop = dplyr::if_else(.data$.total > 0, .data$prey_weight / .data$.total, 0)
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(cell, prey)))) |>
    dplyr::summarise(
      weight = sum(.data$prey_weight),
      prop = sum(.data$prey_prop),
      occurrence = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::inner_join(cells, by = cell) |>
    dplyr::mutate(
      weight = .data$weight / .data$n_predators,
      prop = .data$prop / .data$n_predators,
      occurrence = .data$occurrence / .data$n_predators
    ) |>
    dplyr::select(-"n_predators")

  # Combine length classes within strata, unless they are retained.
  if (retain_length_bins) {
    level_means <- cell_means
    levels <- cells
  } else {
    cells <- fh_join_weights(cells, length_weights, cell, "length_weights")
    levels <- cells |>
      dplyr::group_by(dplyr::across(dplyr::all_of(level))) |>
      dplyr::summarise(
        n_predators = sum(.data$n_predators),
        .weights = sum(.data$.weight),
        .groups = "drop"
      )
    level_means <- fh_combine(cell_means, cells, levels, by = cell, to = c(level, prey))
  }

  # Combine strata, unless they are retained.
  if (retain_strata) {
    unit_means <- level_means
    units <- dplyr::mutate(levels, n_strata = 1L)
  } else {
    levels <- fh_join_weights(levels, strata_weights, level, "strata_weights")
    units <- levels |>
      dplyr::group_by(dplyr::across(dplyr::all_of(unit))) |>
      dplyr::summarise(
        n_predators = sum(.data$n_predators),
        n_strata = dplyr::n_distinct(.data[[strata_var]]),
        .weights = sum(.data$.weight),
        .groups = "drop"
      )
    unit_means <- fh_combine(level_means, levels, units, by = level, to = c(unit, prey))
  }

  # Every prey eaten in a group, in every unit of the group.
  prey_by_group <- dplyr::distinct(unit_means, dplyr::across(dplyr::all_of(c(groups, prey))))
  out <- units |>
    dplyr::select(dplyr::all_of(c(unit, "n_predators", "n_strata"))) |>
    dplyr::inner_join(prey_by_group, by = groups, relationship = "many-to-many") |>
    dplyr::left_join(dplyr::mutate(unit_means, .found = TRUE), by = c(unit, prey)) |>
    dplyr::mutate(
      dplyr::across(c("weight", "prop", "occurrence"), ~ dplyr::if_else(is.na(.data$.found), 0, .x))
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(unit))) |>
    dplyr::mutate(prey_rank = dplyr::dense_rank(dplyr::desc(.data$weight))) |>
    dplyr::ungroup() |>
    dplyr::select(
      dplyr::all_of(c(unit, prey)),
      mean_diet_weight = "weight",
      mean_diet_prop = "prop",
      mean_occurrence_prop = "occurrence",
      "n_predators", "n_strata", "prey_rank"
    )
  if (retain_length_bins) {
    out$length_bin <- factor(out$length_bin, levels = fh_length_levels(length_breaks))
  }
  dplyr::arrange(out, dplyr::across(dplyr::all_of(c(unit, prey))))
}

# Weighted mean of `means` (weights in `weights$.weight`, joined `by`), summed
# to the `to` keys and divided by the total weight of each target row in
# `totals$.weights`.
fh_combine <- function(means, weights, totals, by, to) {
  target <- intersect(to, names(totals))
  means |>
    dplyr::left_join(dplyr::select(weights, dplyr::all_of(c(by, ".weight"))), by = by) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(to))) |>
    dplyr::summarise(
      weight = sum(.data$weight * .data$.weight),
      prop = sum(.data$prop * .data$.weight),
      occurrence = sum(.data$occurrence * .data$.weight),
      .groups = "drop"
    ) |>
    dplyr::left_join(dplyr::select(totals, dplyr::all_of(c(target, ".weights"))), by = target) |>
    dplyr::mutate(
      dplyr::across(
        c("weight", "prop", "occurrence"),
        ~ dplyr::if_else(.data$.weights > 0, .x / .data$.weights, NA_real_)
      )
    ) |>
    dplyr::select(-".weights")
}

# Add the weights of `tbl`'s rows as `.weight`: the number of predators by
# default, or the `weight` column of a user table joined on the key columns
# it has.
fh_join_weights <- function(tbl, weights, keys, arg) {
  if (is.null(weights)) {
    tbl$.weight <- tbl$n_predators
    return(tbl)
  }
  if (!is.data.frame(weights) || !("weight" %in% names(weights))) {
    stop(arg, " must be a data frame with a 'weight' column.", call. = FALSE)
  }
  by <- intersect(keys, names(weights))
  if (length(by) == 0) {
    stop(arg, " must have at least one of the columns: ", paste(keys, collapse = ", "), call. = FALSE)
  }
  if ("length_bin" %in% by) {
    weights$length_bin <- as.character(weights$length_bin)
  }
  out <- dplyr::left_join(
    tbl,
    dplyr::select(weights, dplyr::all_of(by), .weight = "weight"),
    by = by,
    relationship = "many-to-one"
  )
  if (anyNA(out$.weight)) {
    stop(arg, " has no weight for some ", paste(by, collapse = " x "), " combinations in the data.", call. = FALSE)
  }
  out
}

# Predator contributions to the consumption of each prey: the prey weight
# found in each predator's stomachs, its share of the group total, and the
# predator's rank.
fh_prey_pressure <- function(
    data,
    group_vars = c("year", "nafo_zone", "prey_code"),
    weight_var = "pwt",
    prey_var = "prey_code",
    predator_var = "pred_code",
    stomach_id_var = "pred_seq",
    excluded_prey_codes = fh_excluded_prey_codes()) {
  fh_check_cols(data, group_vars, "group_vars")
  fh_check_cols(data, c(weight_var, prey_var, predator_var, stomach_id_var), "x")
  groups <- fh_with_labels(data, group_vars)
  predator <- fh_with_labels(data, predator_var)

  fh_exclude_prey(data, prey_var, excluded_prey_codes) |>
    dplyr::filter(
      !is.na(.data[[predator_var]]),
      !is.na(.data[[weight_var]]),
      .data[[weight_var]] >= 0
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(unique(c(groups, predator))))) |>
    dplyr::summarise(
      prey_weight_total = sum(.data[[weight_var]]),
      n_prey_records = dplyr::n(),
      n_stomachs = dplyr::n_distinct(.data[[stomach_id_var]]),
      .groups = "drop"
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::mutate(
      predator_weight_prop = .data$prey_weight_total / sum(.data$prey_weight_total),
      predator_rank = dplyr::dense_rank(dplyr::desc(.data$prey_weight_total))
    ) |>
    dplyr::ungroup()
}

# Sampling effort: sets, stomachs, empty stomachs, stomachs with usable prey
# (at least one weighed prey record that is not excluded) and stomachs whose
# prey records have no weight, by group.
fh_sampling <- function(
    data,
    group_vars = c("year", "pred_code"),
    weight_var = "pwt_value",
    predator_id_var = "pred_seq",
    set_id_var = "set_seq",
    prey_var = "prey_code",
    excluded_prey_codes = fh_excluded_prey_codes()) {
  fh_check_cols(data, group_vars, "group_vars")
  fh_check_cols(data, c(weight_var, predator_id_var, set_id_var, prey_var), "data")
  groups <- fh_with_labels(data, group_vars)

  # One row per stomach first, so that stomach-level flags are counted once.
  data |>
    dplyr::mutate(
      .has_prey = !is.na(.data[[prey_var]]),
      .listed_prey = .data$.has_prey & !(.data[[prey_var]] %in% excluded_prey_codes),
      .weighed_prey = .data$.listed_prey & !is.na(.data[[weight_var]]) & .data[[weight_var]] >= 0
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(unique(c(groups, set_id_var, predator_id_var))))) |>
    dplyr::summarise(
      .empty = !any(.data$.has_prey),
      .usable = any(.data$.weighed_prey),
      .unweighed = any(.data$.listed_prey) & !any(.data$.weighed_prey),
      .n_prey = sum(.data$.has_prey),
      .groups = "drop"
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(
      n_sets = dplyr::n_distinct(.data[[set_id_var]]),
      n_stomachs = dplyr::n_distinct(.data[[predator_id_var]]),
      n_empty = sum(.data$.empty),
      prop_empty = .data$n_empty / .data$n_stomachs,
      n_with_usable_prey = sum(.data$.usable),
      n_unweighed = sum(.data$.unweighed),
      n_prey_records = sum(.data$.n_prey),
      .groups = "drop"
    )
}

# ---- internal: helpers ------------------------------------------------------

# Prey codes excluded by default: parasites, highly digested or unidentified
# remains, and non-food items.
fh_excluded_prey_codes <- function() {
  as.integer(c(
    1099,
    7000, 7100, 7101, 7110, 7111, 7113, 7116,
    9000, 9001, 9002, 9003,
    9100, 9200, 9500, 9600, 9650, 9700, 9800
  ))
}

# Drop excluded prey records; records without prey (empty stomachs) are kept.
fh_exclude_prey <- function(data, prey_var = "prey_code", excluded_prey_codes = fh_excluded_prey_codes()) {
  if (length(excluded_prey_codes) == 0) {
    return(data)
  }
  dplyr::filter(data, is.na(.data[[prey_var]]) | !(.data[[prey_var]] %in% excluded_prey_codes))
}

# Recode species codes into groups. `groups` is a data frame with columns
# `code` (the original codes), `new_code` and `new_label`; codes not in it
# are left unchanged.
fh_group_codes <- function(data, groups, code_var = "prey_code", label_var = "prey_common") {
  if (is.null(groups) || nrow(groups) == 0) {
    return(data)
  }
  fh_check_groups(groups)
  fh_check_cols(data, c(code_var, label_var), "data")
  i <- match(data[[code_var]], groups$code)
  hit <- !is.na(i)
  new_code <- groups$new_code[i[hit]]
  storage.mode(new_code) <- typeof(data[[code_var]])
  data[[code_var]][hit] <- new_code
  data[[label_var]][hit] <- as.character(groups$new_label[i[hit]])
  data
}

# Codes after grouping with fh_group_codes(), sorted and unique.
fh_map_grouped_codes <- function(codes, groups = NULL) {
  if (!is.null(groups) && nrow(groups) > 0) {
    fh_check_groups(groups)
    i <- match(codes, groups$code)
    codes[!is.na(i)] <- groups$new_code[i[!is.na(i)]]
  }
  sort(unique(as.integer(codes)))
}

fh_check_groups <- function(groups) {
  fh_check_cols(groups, c("code", "new_code", "new_label"), "groups")
  dup <- unique(groups$code[duplicated(groups$code)])
  if (length(dup) > 0) {
    stop("A code is assigned to more than one group: ", paste(dup, collapse = ", "), call. = FALSE)
  }
}

# Stop if columns are missing.
fh_check_cols <- function(data, cols, what) {
  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols) > 0) {
    stop(what, " column(s) not found: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
}

# Add the name columns of code columns (pred_common for pred_code, prey_common
# for prey_code) when the data have them.
fh_with_labels <- function(data, cols) {
  labels <- c(pred_code = "pred_common", prey_code = "prey_common")
  extra <- unname(labels[intersect(cols, names(labels))])
  unique(c(cols, intersect(extra, names(data))))
}

# Predator length classes, as text such as "[30,35)"; NA outside the breaks.
fh_length_bins <- function(x, breaks) {
  as.character(cut(x, breaks = breaks, include.lowest = TRUE, right = FALSE))
}

fh_length_levels <- function(breaks) {
  levels(cut(numeric(0), breaks = breaks, include.lowest = TRUE, right = FALSE))
}

utils::globalVariables(c(
  "mean_diet_weight", "mean_diet_prop", "mean_occurrence_prop", "prey_rank",
  "predator_weight_prop", "predator_rank"
))
