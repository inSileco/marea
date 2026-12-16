# Small food habits table with hand-computable results, as ea_data like
# food_habits_stomach. All cod (10) are in the same length bin [30,35) and year.
# - stratum A: pred 1 eats herring 2 + shrimp 2; pred 2 eats herring 4
# - stratum B: pred 3 eats shrimp 1; pred 4 is empty; pred 5 only has
#   digested remains (9002, excluded by default); pred 7 has herring with no
#   weight (no diet information: counted in no denominator)
# - stratum A: haddock (11) pred 6 eats herring 2
fh_fixture <- function() {
  ea_data(
    data = data.frame(
      year = 2020L,
      set_seq = c(1L, 1L, 1L, 2L, 2L, 2L, 1L, 2L),
      pred_seq = c(1L, 1L, 2L, 3L, 4L, 5L, 6L, 7L),
      strat = c("A", "A", "A", "B", "B", "B", "A", "B"),
      nafo_zone = "4X",
      nafo_division = "4X",
      flen = c(32, 32, 33, 31, 34, 30, 40, 33),
      pred_code = c(10L, 10L, 10L, 10L, 10L, 10L, 11L, 10L),
      pred_common = c(rep("COD", 6), "HADDOCK", "COD"),
      prey_code = c(60L, 2211L, 60L, 2211L, NA, 9002L, 60L, 60L),
      prey_common = c("HERRING", "SHRIMP", "HERRING", "SHRIMP", NA, "REMAINS", "HERRING", "HERRING"),
      pwt = c(2, 2, 4, 1, NA, 1, 2, NA)
    ),
    value_col = "pwt",
    data_type = "Stomach contents",
    region = "Test region",
    location_descriptor = "Test survey",
    units = "g",
    source_citation = "Test citation"
  )
}
fh_cod <- function() ea.subset(fh_fixture(), "pred_code", 10)

test_that("estimate_mean_diet() returns ea_data carrying the input metadata", {
  out <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"))
  expect_s4_class(out, "ea_data")
  expect_true(validObject(out))
  expect_equal(out[["region"]], "Test region")
  expect_equal(out[["source_citation"]], "Test citation")
  expect_equal(out[["data_type"]], "Mean diet")
  expect_equal(out[["species"]], "COD")
  expect_true(all(
    c("mean_diet_weight_value", "mean_diet_prop_value", "mean_occurrence_prop_value") %in% names(out@data)
  ))
})

test_that("estimate_mean_diet() gives the stratified means computed by hand", {
  out <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"))@data
  herring <- out[out$prey_code == 60, ]
  shrimp <- out[out$prey_code == 2211, ]

  # Stratum A (2 usable predators): herring 3 / 0.75 / 1; shrimp 1 / 0.25 / 0.5
  # Stratum B (1 usable predator): herring 0; shrimp 1 / 1 / 1
  # Strata weighted 2:1
  expect_equal(herring$mean_diet_weight_value, 2)
  expect_equal(herring$mean_diet_prop_value, 0.5)
  expect_equal(herring$mean_occurrence_prop_value, 2 / 3)
  expect_equal(shrimp$mean_diet_weight_value, 1)
  expect_equal(shrimp$mean_diet_prop_value, 0.5)
  expect_equal(herring$prey_rank, 1L)
  expect_equal(shrimp$prey_rank, 2L)
  expect_equal(herring$n_strata, 2L)
  expect_false(9002L %in% out$prey_code)
})

test_that("estimate_mean_diet() options change the estimate as documented", {
  # All sampled predators: stratum B has 3 predators (pred 7, unweighed, is
  # not counted); strata weighted 2:3
  all_sampled <- estimate_mean_diet(
    fh_cod(),
    group_vars = c("year", "pred_code"),
    denominator_mode = "all_sampled_predators"
  )@data
  expect_equal(all_sampled$mean_diet_weight_value[all_sampled$prey_code == 60], 6 / 5)

  # No exclusions: digested remains become a prey
  no_excl <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), excluded_prey_codes = NULL)@data
  expect_true(9002L %in% no_excl$prey_code)

  by_strata <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), retain_strata = TRUE)@data
  expect_equal(by_strata$mean_diet_weight_value[by_strata$strat == "A" & by_strata$prey_code == 60], 3)
})

# One year and stratum, cod in two length classes:
# - [30,35): pred 1 eats herring 4; pred 2 eats shrimp 2
# - [50,55): pred 3 eats herring 1 and shrimp 3
fh_lengths <- function() {
  ea_data(
    data = data.frame(
      year = 2020L,
      set_seq = 1L,
      pred_seq = c(1L, 2L, 3L, 3L),
      strat = "A",
      nafo_zone = "4X",
      nafo_division = "4X",
      flen = c(31, 33, 52, 52),
      pred_code = 10L,
      pred_common = "COD",
      prey_code = c(60L, 2211L, 60L, 2211L),
      prey_common = c("HERRING", "SHRIMP", "HERRING", "SHRIMP"),
      pwt = c(4, 2, 1, 3)
    ),
    value_col = "pwt",
    data_type = "Stomach contents",
    region = "Test region",
    location_descriptor = "Test survey",
    units = "g",
    source_citation = "Test citation"
  )
}

test_that("estimate_mean_diet() with default weights is the plain mean over the predators counted", {
  out <- estimate_mean_diet(fh_lengths(), group_vars = c("year", "pred_code"))@data
  herring <- out[out$prey_code == 60, ]
  expect_equal(herring$mean_diet_weight_value, 5 / 3)
  expect_equal(herring$mean_diet_prop_value, (1 + 0 + 0.25) / 3)
  expect_equal(herring$mean_occurrence_prop_value, 2 / 3)
  expect_equal(herring$n_predators, 3L)
})

test_that("estimate_mean_diet() applies custom length weights", {
  # Length class means: [30,35) herring 2 / 0.5 / 0.5; [50,55) herring 1 / 0.25 / 1
  # Weighted 1:3
  lw <- data.frame(
    year = 2020L, strat = "A", pred_code = 10L, pred_common = "COD",
    length_bin = c("[30,35)", "[50,55)"), weight = c(1, 3)
  )
  out <- estimate_mean_diet(fh_lengths(), group_vars = c("year", "pred_code"), length_weights = lw)@data
  herring <- out[out$prey_code == 60, ]
  expect_equal(herring$mean_diet_weight_value, (1 * 2 + 3 * 1) / 4)
  expect_equal(herring$mean_diet_prop_value, (1 * 0.5 + 3 * 0.25) / 4)
  expect_equal(herring$mean_occurrence_prop_value, (1 * 0.5 + 3 * 1) / 4)
  # Weights do not change the predator counts
  expect_equal(herring$n_predators, 3L)
})

test_that("estimate_mean_diet() applies custom strata weights", {
  # Stratum means: A herring 3 / 0.75 / 1; B herring 0. Weighted 1:1, keyed
  # by stratum only
  sw <- data.frame(strat = c("A", "B"), weight = 1)
  out <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), strata_weights = sw)@data
  herring <- out[out$prey_code == 60, ]
  expect_equal(herring$mean_diet_weight_value, 1.5)
  expect_equal(herring$mean_diet_prop_value, 0.375)
  expect_equal(herring$mean_occurrence_prop_value, 0.5)
  expect_equal(herring$n_strata, 2L)
  expect_equal(herring$n_predators, 3L)

  # A stratum without a weight is an error, not silently dropped
  expect_error(
    estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), strata_weights = sw[1, ]),
    "no weight"
  )
  expect_error(
    estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), strata_weights = sw["strat"]),
    "weight"
  )
})

test_that("estimate_mean_diet() keeps strata and length classes separate together", {
  out <- estimate_mean_diet(
    fh_lengths(),
    group_vars = c("year", "pred_code"),
    retain_strata = TRUE,
    retain_length_bins = TRUE
  )@data
  expect_equal(nrow(out), 4)
  cell <- out[as.character(out$length_bin) == "[30,35)" & out$prey_code == 60, ]
  expect_equal(cell$mean_diet_weight_value, 2)
  expect_equal(cell$n_predators, 2L)
  expect_equal(cell$n_strata, 1L)
  # Ranked within each length class
  expect_equal(out$prey_rank[as.character(out$length_bin) == "[50,55)" & out$prey_code == 2211], 1L)
})

test_that("estimate_mean_diet() keeps dominant prey", {
  top <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), top_n = 1)
  expect_equal(top@data$prey_code, 60L)
  expect_equal(top[["data_type"]], "Dominant prey")
  expect_equal(
    nrow(estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"), min_occurrence_prop = 0.9)@data),
    0
  )
  # Herring (1 + 0 + 0.25) / 3; shrimp (0 + 1 + 0.75) / 3
  by_prop <- estimate_mean_diet(fh_lengths(), group_vars = c("year", "pred_code"), min_diet_prop = 0.5)
  expect_equal(by_prop@data$prey_code, 2211L)
})

test_that("estimate_mean_diet() uses the length breaks given", {
  # Custom classes, kept separate
  two <- estimate_mean_diet(
    fh_lengths(),
    group_vars = c("year", "pred_code"),
    length_breaks = c(0, 40, 100),
    retain_length_bins = TRUE
  )@data
  expect_equal(levels(two$length_bin), c("[0,40)", "[40,100]"))
  expect_equal(two$mean_diet_weight_value[two$length_bin == "[0,40)" & two$prey_code == 60], 2)

  # Predators outside the breaks are dropped (pred 3, 52 cm)
  short <- estimate_mean_diet(fh_lengths(), group_vars = c("year", "pred_code"), length_breaks = c(0, 40))@data
  expect_equal(unique(short$n_predators), 2L)
  expect_equal(short$mean_diet_weight_value[short$prey_code == 60], 2)
  expect_error(estimate_mean_diet(fh_lengths(), length_breaks = 10), "length_breaks")
})

test_that("estimate_mean_diet() reads prey weights from weight_var", {
  d <- fh_cod()@data
  names(d)[names(d) == "pwt_value"] <- "prey_g"
  out <- estimate_mean_diet(d, group_vars = c("year", "pred_code"), weight_var = "prey_g")@data
  expect_equal(out$mean_diet_weight_value[out$prey_code == 60], 2)
})

test_that("estimate_mean_diet() returns a tibble when estimates are pooled across years", {
  pooled <- estimate_mean_diet(fh_cod(), group_vars = "pred_code")
  expect_s3_class(pooled, "tbl_df")
  expect_equal(pooled$mean_diet_weight[pooled$prey_code == 60], 2)
})

test_that("estimators accept data frames and check their inputs", {
  df_out <- estimate_mean_diet(fh_cod()@data, group_vars = c("year", "pred_code"))
  expect_s4_class(df_out, "ea_data")
  expect_equal(df_out[["region"]], "Maritimes")

  expect_error(estimate_mean_diet(fh_cod(), weight_var = "pwt"), "not found")
  expect_error(estimate_mean_diet(list()), "ea_data")
  # Misspelled grouping columns are errors, not silently ignored
  expect_error(estimate_mean_diet(fh_cod(), group_vars = c("year", "nafo")), "nafo")
  expect_error(estimate_predator_contribution(fh_cod(), group_vars = c("year", "prey")), "prey")
  expect_error(estimate_predator_contribution(fh_cod(), weight_var = "pwt"), "not found")
})

test_that("estimate_predator_contribution() splits prey consumption by predator", {
  herring <- ea.subset(fh_fixture(), "prey_code", 60)
  out <- estimate_predator_contribution(herring, group_vars = c("year", "prey_code"))
  expect_s4_class(out, "ea_data")
  d <- out@data
  expect_equal(d$prey_weight_total_value[d$pred_code == 10], 6)
  expect_equal(d$predator_weight_prop_value[d$pred_code == 10], 0.75)
  expect_equal(d$predator_rank[d$pred_code == 11], 2L)
  expect_equal(d$n_stomachs[d$pred_code == 10], 2L)
  expect_equal(out[["species"]], "COD, HADDOCK")

  top <- estimate_predator_contribution(herring, group_vars = c("year", "prey_code"), top_n_predators = 1)
  expect_equal(top@data$pred_code, 10L)
})

test_that("estimate_predator_contribution() filters and excludes as documented", {
  herring <- ea.subset(fh_fixture(), "prey_code", 60)
  # Cod 0.75, haddock 0.25
  top <- estimate_predator_contribution(
    herring,
    group_vars = c("year", "prey_code"),
    min_predator_contribution = 0.5
  )
  expect_equal(top@data$pred_code, 10L)

  # Digested remains (9002) are excluded by default, kept with NULL
  all_prey <- fh_fixture()
  default <- estimate_predator_contribution(all_prey, group_vars = c("year", "prey_code"))@data
  expect_false(9002L %in% default$prey_code)
  kept <- estimate_predator_contribution(all_prey, group_vars = c("year", "prey_code"), excluded_prey_codes = NULL)@data
  expect_equal(kept$prey_weight_total_value[kept$prey_code == 9002], 1)

  d <- herring@data
  names(d)[names(d) == "pwt_value"] <- "prey_g"
  renamed <- estimate_predator_contribution(d, group_vars = c("year", "prey_code"), weight_var = "prey_g")@data
  expect_equal(renamed$prey_weight_total_value[renamed$pred_code == 10], 6)
})

test_that("food habits outputs work with the package's ea_data tools", {
  out <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"))
  sub <- ea.subset(out, "prey_code", 60)
  expect_equal(nrow(sub@data), 1)
  expect_s3_class(plot(sub, value_col = "mean_diet_prop_value"), "ggplot")
  expect_output(ea.summary(out), "Mean diet")
})

test_that("internal sampling summary counts stomachs, empties and usable prey", {
  out <- fh_sampling(fh_fixture()@data)
  cod <- out[out$pred_code == 10, ]
  expect_equal(cod$n_sets, 2L)
  expect_equal(cod$n_stomachs, 6L)
  expect_equal(cod$n_empty, 1L)
  expect_equal(cod$prop_empty, 1 / 6)
  # Pred 5 has only excluded prey, pred 7 only unweighed prey
  expect_equal(cod$n_with_usable_prey, 3L)
  expect_equal(cod$n_unweighed, 1L)
  expect_equal(cod$n_prey_records, 6L)
})

test_that("internal code grouping recodes codes and labels", {
  d <- fh_fixture()@data
  forage <- data.frame(code = c(60L, 2211L), new_code = 1L, new_label = "FORAGE")
  grouped <- fh_group_codes(d, forage, code_var = "prey_code", label_var = "prey_common")
  expect_equal(sum(grouped$prey_code == 1L, na.rm = TRUE), 6)
  expect_equal(unique(grouped$prey_common[grouped$prey_code %in% 1L]), "FORAGE")
  expect_type(grouped$prey_code, "integer")
  expect_identical(fh_group_codes(d, NULL), d)
  expect_error(
    fh_group_codes(d, data.frame(code = c(60, 60), new_code = 1:2, new_label = c("a", "b"))),
    "more than one group"
  )
  expect_equal(fh_map_grouped_codes(c(60, 2211, 10), forage), c(1L, 10L))
})

test_that("length classes are ordered by length", {
  x <- fh_lengths()
  x@data$flen <- c(7, 33, 52, 52)
  out <- estimate_mean_diet(x, group_vars = c("year", "pred_code"), retain_length_bins = TRUE)@data
  expect_s3_class(out$length_bin, "factor")
  expect_equal(as.character(unique(out$length_bin)), c("[5,10)", "[30,35)", "[50,55)"))
})

test_that("the estimators reproduce the food habits datasets shipped in marea", {
  skip_on_cran()
  # The datasets are built locally and not in git until DFO approves them
  skip_if_not(
    file.exists(test_path("..", "..", "data", "food_habits_stomach.rda")),
    "food habits datasets not built"
  )
  env <- new.env()
  utils::data(
    list = c(
      "food_habits_stomach", "food_habits_sampling", "food_habits_mean_diet_stratified",
      "food_habits_dominant_prey_timeseries", "food_habits_prey_predation"
    ),
    package = "marea",
    envir = env
  )
  # Settings of data-raw/food-habits/food-habits.R: RV survey, priority predators
  rv <- ea.subset(env$food_habits_stomach, "datasource", "GS")
  rv@meta$location_descriptor <- env$food_habits_mean_diet_stratified[["location_descriptor"]]
  priority <- ea.subset(rv, "pred_code", c(10, 11, 16, 14, 23, 40))

  sampling <- fh_sampling(rv@data)
  shipped <- env$food_habits_sampling@data
  names(shipped) <- sub("_value$", "", names(shipped))
  expect_equal(shipped[names(sampling)], sampling, ignore_attr = TRUE)

  expect_equal(
    estimate_mean_diet(priority, group_vars = c("year", "strat", "pred_code")),
    env$food_habits_mean_diet_stratified
  )
  expect_equal(
    estimate_mean_diet(priority, group_vars = c("year", "pred_code"), top_n = 5),
    env$food_habits_dominant_prey_timeseries
  )
  expect_equal(
    estimate_predator_contribution(ea.subset(priority, "prey_code", c(60, 2211, 6411, 6400))),
    env$food_habits_prey_predation
  )
})

test_that("plot(style = 'diet_composition') draws food habits indicators", {
  diet <- estimate_mean_diet(fh_cod(), group_vars = c("year", "pred_code"))
  p <- plot(diet, style = "diet_composition", value_col = "mean_diet_prop_value")
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$y, "Mean proportion of the diet (by weight)")
  expect_equal(p$labels$fill, "Prey")
  # Bars stack prey proportions within the year
  built <- ggplot2::layer_data(p)
  expect_equal(sum(built$y[built$x == 2020] - built$ymin[built$x == 2020]), 1)

  contrib <- estimate_predator_contribution(
    ea.subset(fh_fixture(), "prey_code", 60),
    group_vars = c("year", "prey_code")
  )
  p2 <- plot(contrib, style = "diet_composition", value_col = "predator_weight_prop_value")
  expect_equal(p2$labels$fill, "Predator")

  by_strata <- estimate_mean_diet(fh_cod(), group_vars = c("year", "strat", "pred_code"))
  expect_error(plot(by_strata, style = "diet_composition", value_col = "mean_diet_prop_value"), "strat")
  expect_s3_class(
    plot(ea.subset(by_strata, "strat", "A"), style = "diet_composition", value_col = "mean_diet_prop_value"),
    "ggplot"
  )
})
