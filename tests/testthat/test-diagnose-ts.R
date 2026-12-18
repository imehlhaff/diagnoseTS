#collect warning messages so tests can check which conditions diagnoseTS() flagged

warning_text <- function(expr) {
  messages <- character()
  withCallingHandlers(expr, warning = function(condition) {
    messages <<- c(messages, conditionMessage(condition))
    invokeRestart("muffleWarning")
  })
  messages
}

#expand grouped-binomial simulateTS samples into one row per observation

expand_sample <- function(sample) {
  dplyr::bind_rows(
    tidyr::uncount(dplyr::mutate(sample, y = 1), Y),
    tidyr::uncount(dplyr::mutate(sample, y = 0), Y_failure)
  )
}

test_that("diagnoseTS separates sampling error from unit dynamics", {
  #unequal unit sizes leave the smallest units with a handful of observations per period, where raw residuals are dominated by sampling error
  population <- tibble::tibble(unit = paste0("u", 1:50),
                               count = round(1000*exp(seq(-2, 2, length.out = 50))))
  simulation <- simulateTS(nu_unit = 0.2, rho = 0.6, sigma_unit = 0.15,
                           T = 20, sample_sizes = 5000, replicates = 1,
                           population = population, groups = character(),
                           seed = 4)
  data <- expand_sample(simulation$data[[1]]$sample)
  cells <- dplyr::count(data, unit, period)

  result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "period",
                                        unit = "unit"))

  expect_lt(min(cells$n), 10)
  expect_equal(result$rho, 0.6, tolerance = 0.25)
  expect_equal(result$nu_unit, 0.2, tolerance = 0.3)
  expect_equal(result$sigma_unit, 0.15, tolerance = 0.4)

  #constant weights change neither the effective sample sizes nor the sampling variances
  weighted <- suppressWarnings(diagnoseTS(dplyr::mutate(data, w = 3),
                                          outcome = "y", time = "period",
                                          unit = "unit", weight = "w"))

  expect_equal(weighted[c("rho", "nu_unit", "sigma_unit")],
               result[c("rho", "nu_unit", "sigma_unit")], tolerance = 1e-6)

  #unit-periods in which every observation has the same outcome keep finite residuals
  set.seed(3)
  sparse <- tidyr::crossing(year = 1:6, state = letters[1:8], respondent = 1:4) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.5))
  sparse_result <- suppressWarnings(diagnoseTS(sparse, outcome = "y",
                                               time = "year", unit = "state"))
  sparse_cells <- dplyr::summarise(dplyr::group_by(sparse, state, year),
                                   share = mean(y), .groups = "drop")

  expect_true(any(sparse_cells$share %in% c(0, 1)))
  expect_true(all(is.finite(unlist(sparse_result[c("rho", "nu_unit",
                                                   "sigma_unit")]))))
})

test_that("diagnoseTS returns all simulation dimensions", {
  set.seed(42)
  data <- tidyr::crossing(year = 1:6, state = letters[1:5], respondent = 1:50) |>
    dplyr::mutate(group = rep(c("a", "b"), length.out = dplyr::n()),
                  predictor = rep(seq(-1, 1, length.out = 5), each = 50, times = 6),
                  weight = stats::runif(dplyr::n(), 0.5, 1.5),
                  y = stats::rbinom(dplyr::n(), 1,
                                    stats::plogis(-0.4 + 0.2*predictor + 0.08*year)))

  result <- suppressWarnings(
    diagnoseTS(data, outcome = "y", time = "year", unit = "state",
               groups = "group", predictors = "predictor", weight = "weight")
  )

  expect_true(all(c("pi_bar", "rho", "nu_unit", "p", "lambda",
                    "sigma_unit", "cv_h", "T") %in%
                    names(result)))
  expect_equal(names(result)[6:9], c("rho", "rho_beta", "rho_group",
                                     "rho_gamma"))
  persistence <- unlist(result[c("rho_beta", "rho_group", "rho_gamma")])
  expect_true(all(is.finite(persistence)))
  expect_true(all(abs(persistence) <= 0.99))
  expect_equal(result$T, 6)
  expect_equal(result$sample_sizes, stats::setNames(rep(250L, 6), 1:6))
})

test_that("diagnoseTS requires one outcome with enough periods", {
  data <- tidyr::crossing(year = 1:4, state = letters[1:3], respondent = 1:20) |>
    dplyr::mutate(y = rep(c(0, 1), length.out = dplyr::n()),
                  short_y = ifelse(year < 3, y, NA_real_))

  expect_error(diagnoseTS(data, outcome = "short_y", time = "year",
                          unit = "state"),
               "At least three periods")
  expect_error(diagnoseTS(data, outcome = c("y", "short_y"), time = "year",
                          unit = "state"),
               "exactly one outcome")
})

test_that("diagnoseTS returns bootstrap draws and percentile intervals", {
  set.seed(42)
  data <- tidyr::crossing(year = 1:5, state = letters[1:4],
                          cluster = 1:3, respondent = 1:12) |>
    dplyr::mutate(cluster = paste(year, state, cluster, sep = "_"),
                  group = rep(c("a", "b"), length.out = dplyr::n()),
                  predictor = rep(seq(-1, 1, length.out = 4), each = 36,
                                  times = 5),
                  y = stats::rbinom(dplyr::n(), 1,
                                    stats::plogis(-0.4 + 0.2*predictor +
                                                   0.08*year)))

  respondent_result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                  unit = "state", groups = "group",
                                  predictors = "predictor", bootstrap = TRUE,
                                  reps = 4, seed = 123))
  cluster_result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                               unit = "state", groups = "group",
                               predictors = "predictor", bootstrap = TRUE,
                               reps = 3, resample = "cluster",
                               cluster = "cluster", seed = 123))
  unit_result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                            unit = "state", groups = "group",
                            predictors = "predictor", bootstrap = TRUE,
                            reps = 3, resample = "unit", seed = 123))
  unstratified_result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                    unit = "state", groups = "group",
                                    predictors = "predictor",
                                    bootstrap = TRUE, reps = 3,
                                    resample = "unstratified", seed = 123))

  expect_equal(nrow(respondent_result$bootstrap$draws), 4)
  expect_equal(nrow(respondent_result$bootstrap$summary), 14)
  expect_true(all(c("rho_beta", "rho_group", "rho_gamma") %in%
                    respondent_result$bootstrap$summary$parameter))
  expect_true(all(c("rho_beta", "rho_group", "rho_gamma") %in%
                    names(respondent_result$bootstrap$draws)))
  expect_equal(utils::tail(respondent_result$bootstrap$summary$parameter, 2),
               c("gamma[predictor]", "nu_gamma[predictor]"))
  expect_true(all(c("estimate", "boot_mean", "bias", "se", "lower",
                    "upper") %in% names(respondent_result$bootstrap$summary)))
  expect_equal(cluster_result$bootstrap$design$resample, "cluster")
  expect_equal(nrow(cluster_result$bootstrap$draws), 3)
  expect_equal(unit_result$bootstrap$design$resample, "unit")
  expect_equal(unstratified_result$bootstrap$design$resample,
               "unstratified")
})

test_that("diagnoseTS accepts only ordered time periods", {
  set.seed(42)
  data <- tidyr::crossing(year = 1:5, state = letters[1:4], respondent = 1:40) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.5))

  expect_error(diagnoseTS(dplyr::mutate(data, year = as.character(year)),
                          outcome = "y", time = "year", unit = "state"),
               "must be numeric, Date, POSIXct, or an ordered factor")
  expect_error(diagnoseTS(dplyr::mutate(data, year = factor(year)),
                          outcome = "y", time = "year", unit = "state"),
               "must be numeric, Date, POSIXct, or an ordered factor")

  #reversed level order must reverse the period order rather than following the labels
  wave_levels <- c("e", "d", "c", "b", "a")
  waves <- dplyr::mutate(data, wave = factor(letters[year], levels = wave_levels,
                                             ordered = TRUE))
  result <- suppressWarnings(diagnoseTS(waves, outcome = "y", time = "wave",
                                        unit = "state"))

  expect_equal(names(result$sample_sizes), wave_levels)
})

test_that("diagnoseTS warns only when periods are unevenly spaced", {
  set.seed(42)
  data <- tidyr::crossing(period = 1:5, state = letters[1:4], respondent = 1:40) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.5))

  with_time <- function(values) {
    dplyr::mutate(data, time = values[period])
  }

  #months, quarters, and years differ in length but are evenly spaced on the calendar
  monthly <- seq(as.Date("2020-01-01"), by = "month", length.out = 5)
  quarterly <- seq(as.Date("2020-01-01"), by = "quarter", length.out = 5)
  fieldwork <- as.Date(c("2016-10-05", "2017-10-12", "2018-10-03",
                         "2019-10-20", "2020-10-08"))
  weekly <- seq(as.Date("2020-01-01"), by = "week", length.out = 5)

  for (values in list(seq(2006, 2014, by = 2), monthly, quarterly, fieldwork,
                      weekly)) {
    flagged <- warning_text(diagnoseTS(with_time(values), outcome = "y",
                                       time = "time", unit = "state"))

    expect_false(any(grepl("unevenly spaced", flagged)))
  }

  expect_warning(diagnoseTS(with_time(c(2006, 2008, 2012, 2014, 2016)),
                            outcome = "y", time = "time", unit = "state"),
                 "unevenly spaced")
  skipped_month <- seq(as.Date("2020-01-01"), by = "month", length.out = 6)[-3]

  expect_warning(diagnoseTS(with_time(skipped_month), outcome = "y",
                            time = "time", unit = "state"),
                 "unevenly spaced")
})

test_that("diagnoseTS coerces logical and factor 0/1 outcomes", {
  set.seed(42)
  data <- tidyr::crossing(year = 1:5, state = letters[1:4], respondent = 1:40) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.5))

  numeric_result <- suppressWarnings(
    diagnoseTS(data, outcome = "y", time = "year", unit = "state")
  )
  logical_result <- suppressWarnings(
    diagnoseTS(dplyr::mutate(data, y = y == 1), outcome = "y", time = "year",
               unit = "state")
  )
  factor_result <- suppressWarnings(
    diagnoseTS(dplyr::mutate(data, y = factor(y)), outcome = "y", time = "year",
               unit = "state")
  )

  expect_equal(logical_result, numeric_result)
  expect_equal(factor_result, numeric_result)
  expect_error(diagnoseTS(dplyr::mutate(data, y = ifelse(y == 1, "yes", "no")),
                          outcome = "y", time = "year", unit = "state"),
               "only zero, one, or missing")
})

test_that("diagnoseTS centers predictors within each period", {
  #stable and period-specific unit effects keep the unit-dynamics estimates away from zero, where the likelihood is flat and equivalent inputs agree only to optimizer precision
  set.seed(42)
  unit_effects <- tidyr::crossing(year = 1:6, state = letters[1:6]) |>
    dplyr::mutate(effect = rep(stats::rnorm(6, 0, 0.4), times = 6) +
                    stats::rnorm(dplyr::n(), 0, 0.3))
  data <- tidyr::crossing(year = 1:6, state = letters[1:6], respondent = 1:60) |>
    dplyr::left_join(unit_effects, by = c("year", "state")) |>
    dplyr::mutate(x = match(state, letters) - 3.5,
                  region = ifelse(state %in% c("a", "b", "c"), "north", "south"),
                  y = stats::rbinom(dplyr::n(), 1,
                                    stats::plogis(0.3*x + 0.05*year + effect)))

  run <- function(data, ...) {
    suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                unit = "state", ...))
  }

  base <- run(data, predictors = "x")

  #a rescaled predictor with a national shift that changes every period gives the same diagnostics once centered within periods
  shifted <- run(dplyr::mutate(data, x = 10*x + 50 + 3*year), predictors = "x")
  standardized <- run(data, predictors = "x", standardize = TRUE)
  coefficients <- c("gamma", "nu_gamma")

  expect_equal(shifted[setdiff(names(base), coefficients)],
               base[setdiff(names(base), coefficients)])
  expect_equal(standardized[setdiff(names(base), coefficients)],
               base[setdiff(names(base), coefficients)])

  #slopes are per unit of the predictor as supplied, or per standard deviation across units when standardized
  expect_equal(shifted$gamma, base$gamma/10)
  expect_equal(shifted$nu_gamma, base$nu_gamma/10)
  expect_equal(standardized$gamma, base$gamma*stats::sd(1:6))
  expect_equal(standardized$nu_gamma, base$nu_gamma*stats::sd(1:6))

  #categorical predictors enter with sum-to-zero contrasts whatever their storage type
  character_result <- run(data, predictors = c("x", "region"))

  expect_equal(run(dplyr::mutate(data, region = factor(region)),
                   predictors = c("x", "region")), character_result)
  expect_equal(run(dplyr::mutate(data, region = factor(region, ordered = TRUE)),
                   predictors = c("x", "region")), character_result)
  expect_error(run(data, predictors = "x", standardize = "yes"),
               "`standardize` must be either")
})

test_that("diagnoseTS handles group levels missing from some periods", {
  set.seed(1)
  data <- tidyr::crossing(year = 1:5, state = letters[1:6], respondent = 1:30) |>
    dplyr::mutate(group = ifelse(respondent < 16, "b", "a"),
                  y = stats::rbinom(dplyr::n(), 1, 0.5))

  run <- function(data) {
    suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                unit = "state", groups = "group"))
  }

  #one period with a single observed level, and one period missing one of three levels
  single_level <- dplyr::mutate(data, group = ifelse(year == 3, "a", group))
  three_levels <- dplyr::mutate(data, group = ifelse(respondent > 25 & year != 4,
                                                     "c", group))

  for (result in list(run(single_level), run(three_levels))) {
    expect_true(is.finite(result$rho))
    expect_true(is.finite(result$nu_group))
  }

  #resamples that drop a rare level no longer fail
  rare_level <- tidyr::crossing(year = 1:4, state = letters[1:3], respondent = 1:30) |>
    dplyr::mutate(group = ifelse(state == "a" & respondent == 1, "b", "a"),
                  y = stats::rbinom(dplyr::n(), 1, 0.5))

  flagged <- warning_text(
    result <- diagnoseTS(rare_level, outcome = "y", time = "year",
                         unit = "state", groups = "group", bootstrap = TRUE,
                         reps = 40, seed = 1)
  )

  expect_false(any(grepl("replicates failed", flagged)))
  expect_equal(sum(is.na(result$bootstrap$draws$rho)), 0)
})

test_that("diagnoseTS reports all flagged conditions in one warning", {
  #three periods with three respondents per unit-period trigger the short-series and truncation notes together
  set.seed(1)
  sparse <- tidyr::crossing(year = 1:3, state = letters[1:10], respondent = 1:3) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.5))

  flagged <- warning_text(result <- diagnoseTS(sparse, outcome = "y",
                                               time = "year", unit = "state"))

  expect_length(flagged, 1)
  expect_match(flagged, "only three periods")
  expect_false(grepl("observed proportion", flagged))
  expect_equal(grepl("`p`", flagged), result$p %in% c(0, 1))
  expect_equal(grepl("`cv_h`", flagged), result$cv_h == 0)

  #a long, well-sampled series with genuine unit dynamics has interior estimates of p and cv_h and triggers nothing
  population <- tibble::tibble(unit = paste0("u", 1:20), count = 100)
  simulation <- simulateTS(nu_unit = 0.3, rho = 0.5, p = 0.5, cv_h = 0.5,
                           sigma_unit = 0.2, T = 12, sample_sizes = 20000,
                           replicates = 1, population = population,
                           groups = character(), seed = 2)
  sample <- simulation$data[[1]]$sample
  clean <- dplyr::bind_rows(
    tidyr::uncount(dplyr::mutate(sample, y = 1), Y),
    tidyr::uncount(dplyr::mutate(sample, y = 0), Y_failure)
  )

  expect_no_warning(diagnoseTS(clean, outcome = "y", time = "period",
                               unit = "unit"))
})

test_that("diagnoseTS bootstrap omits undefined diagnostics without groups", {
  set.seed(42)
  data <- tidyr::crossing(year = 1:5, state = letters[1:4], respondent = 1:30) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, stats::plogis(-0.4 + 0.08*year)))

  #without groups or predictors, rho_group and rho_gamma are NA in every replicate, which must not count as failed replicates
  messages <- warning_text(
    result <- diagnoseTS(data, outcome = "y", time = "year", unit = "state",
                         bootstrap = TRUE, reps = 5, seed = 123)
  )

  expect_false(any(grepl("bootstrap replicates failed", messages)))
  expect_true(is.na(result$rho_group))
  expect_true(is.na(result$rho_gamma))
  expect_true(is.finite(result$rho_beta))
  expect_true(all(is.na(result$bootstrap$draws$rho_gamma)))
  expect_false(any(c("nu_group", "rho_group", "rho_gamma") %in%
                     result$bootstrap$summary$parameter))
  expect_true("rho_beta" %in% result$bootstrap$summary$parameter)
  expect_true(all(is.finite(result$bootstrap$summary$se)))
  expect_equal(result$bootstrap$summary$n_valid,
               rep(5L, nrow(result$bootstrap$summary)))
})

test_that("diagnoseTS bootstrap records failed replicates and continues", {
  #each unit has one respondent in each of two consecutive periods, so resamples that drop every pair leave no transition from which to estimate rho

  set.seed(1)
  data <- tibble::tibble(state = rep(letters[1:6], each = 2),
                         year = rep(c(1, 1, 2, 2, 3, 3), each = 2) + c(0, 1)) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.5))

  expect_warning(
    result <- diagnoseTS(data, outcome = "y", time = "year", unit = "state",
                         bootstrap = TRUE, reps = 40,
                         resample = "unstratified", seed = 1),
    "bootstrap replicates failed"
  )

  failed <- sum(is.na(result$bootstrap$draws$rho))

  expect_false("failures" %in% names(result$bootstrap))
  expect_gt(failed, 0)
  expect_lt(failed, 40)
  expect_equal(nrow(result$bootstrap$draws), 40)
  #successful replicates can still leave p or cv_h undefined, so only rho is defined in every one of them
  summary <- result$bootstrap$summary

  expect_equal(summary$n_valid[summary$parameter == "rho"], 40L - failed)
  expect_true(all(summary$n_valid <= 40L - failed))
})

test_that("simulateTS returns analysis-ready exact-size samples", {
  population <- tidyr::crossing(region = c("a", "b", "c"),
                                group = c("one", "two")) |>
    dplyr::mutate(N = c(600, 550, 400, 450, 300, 200),
                  x = rep(c(-1, 0, 1), each = 2))

  result <- simulateTS(sample_sizes = c(80, 100, 120), replicates = 2,
                       sigma_unit = 0.2, cv_h = 0.3,
                       population = population, groups = "group",
                       unit = "region", population_count = "N",
                       predictor = "x")
  point <- result$data[[1]]
  sizes <- dplyr::group_by(point$sample, .data$samp_id, .data$period) |>
    dplyr::summarise(n = sum(.data$Y_total), .groups = "drop")
  unit_weights <- dplyr::group_by(result$poststrat, .data$unit) |>
    dplyr::summarise(weight = sum(.data$overall_weight), .groups = "drop")
  truth <- dplyr::left_join(point$pop_truth, unit_weights, by = "unit")
  stable_unit <- dplyr::filter(point$latent_par,
                               .data$parameter == "unit",
                               .data$component == "stable")
  unit_scale <- dplyr::filter(point$latent_par,
                              .data$parameter == "unit_volatility")

  expect_equal(names(result), c("design", "data", "poststrat"))
  expect_equal(names(point), c("sample", "pop_truth", "latent_par", "design"))
  expect_equal(result$design$generated_T, 3)
  expect_equal(sizes$n, rep(c(80, 100, 120), 2))
  expect_equal(nrow(point$pop_truth), 9)
  expect_true(all(c("unit", "period", "Y", "Y_failure", "Y_total", "x") %in%
                    names(point$sample)))
  expect_equal(names(point$pop_truth), c("cond_id", "unit", "period", "truth"))
  expect_false("pres" %in% names(point$sample))
  expect_true(all(point$sample$Y + point$sample$Y_failure ==
                    point$sample$Y_total))
  expect_equal(sum(truth$truth*truth$weight)/result$design$generated_T,
               result$design$pi_bar)
  expect_equal(stats::sd(stable_unit$value), result$design$sigma_unit)
  expect_equal(sqrt(mean((unit_scale$value - mean(unit_scale$value))^2))/
                 mean(unit_scale$value), result$design$cv_h)
})

test_that("simulateTS respects the aggregate variance decomposition", {
  population <- tibble::tibble(unit = c("a", "b"), count = c(60, 40))
  aggregate <- simulateTS(lambda = 1, T = 3, sample_sizes = 20,
                          replicates = 1, population = population,
                          groups = character())
  unit <- simulateTS(nu_unit = 0.1, T = 3, sample_sizes = 20,
                     replicates = 1, population = population,
                     groups = character())

  expect_equal(aggregate$design$nu_unit, 0)
  expect_gt(aggregate$design$nu_beta, 0)
  expect_equal(unit$design$nu_beta^2/
                 (unit$design$nu_beta^2 + unit$design$nu_unit^2),
               unit$design$lambda)
  expect_error(simulateTS(nu_unit = 0.1, lambda = 1),
               "requires nu_unit = 0")
})

test_that("simulateTS validates manual populations and design settings", {
  population <- tibble::tibble(unit = c("a", "b"), count = c(60, 40))

  two_periods <- simulateTS(T = 2, sample_sizes = 20, replicates = 1,
                            population = population,
                            groups = character())

  expect_equal(two_periods$design$generated_T, 2)
  expect_error(simulateTS(T = 1, population = population,
                          groups = character()), "at least 2")
  expect_error(simulateTS(T = 3, sample_sizes = c(20, 30),
                          population = population,
                          groups = character()), "exactly T")
  expect_error(simulateTS(T = 3, population = population,
                          groups = "group"), "missing required columns")
})

test_that("simulateTS selects the default geographic predictor", {
  states <- tibble::tibble(unit = c("AL", "AK"), count = c(60, 40),
                           pres = c(99, 99))
  regions <- tibble::tibble(unit = c("a", "b"), count = c(60, 40),
                            pres = c(99, 99))

  state_sim <- simulateTS(T = 2, sample_sizes = 20, replicates = 1,
                          population = states, groups = character())
  region_sim <- simulateTS(T = 2, sample_sizes = 20, replicates = 1,
                           population = regions, groups = character())

  expect_equal(state_sim$poststrat$pres,
               dplyr::filter(.sim.pres(), .data$state %in% c("AL", "AK"))$pres)
  expect_equal(region_sim$poststrat$pres, c(0, 0))
})

test_that("simulateTS echoes coefficient settings and simulates their paths", {
  population <- tibble::tibble(unit = c("a", "b", "c"), count = c(60, 40, 50),
                               x = c(-1, 0, 2))

  fixed <- simulateTS(gamma = 0.4, nu_gamma = 0, nu_group = 0.05, T = 5,
                      sample_sizes = 20, replicates = 1,
                      population = population, groups = character(),
                      predictor = "x")
  moving <- simulateTS(gamma = 0.4, nu_gamma = 0.3, T = 5, sample_sizes = 20,
                       replicates = 1, population = population,
                       groups = character(), predictor = "x")
  fixed_path <- dplyr::filter(fixed$data[[1]]$latent_par,
                              .data$parameter == "gamma")
  moving_path <- dplyr::filter(moving$data[[1]]$latent_par,
                               .data$parameter == "gamma")

  expect_equal(fixed$design$gamma[[1]], c(x = 0.4))
  expect_equal(fixed$design$nu_gamma[[1]], c(x = 0))
  expect_equal(fixed$design$nu_group, 0.05)
  expect_false(fixed$design$standardize)
  expect_equal(unique(fixed_path$level), "x")
  expect_equal(fixed_path$value, rep(0.4, 5))
  expect_gt(stats::sd(moving_path$value), 0)
  expect_error(simulateTS(nu_group = -0.1, population = population,
                          groups = character(), predictor = "x"),
               "nonnegative")
  expect_error(simulateTS(standardize = NA, population = population,
                          groups = character(), predictor = "x"),
               "standardize")
})

test_that("simulateTS component persistences default to rho and reproduce earlier output", {
  population <- tidyr::crossing(unit = c("a", "b", "c", "d"),
                                group = c("one", "two")) |>
    dplyr::mutate(count = c(60, 40, 50, 30, 70, 20, 45, 55),
                  x = rep(c(-1, 0, 1, 3), each = 2))
  simulate <- function(...) {
    simulateTS(nu_gamma = 0.2, nu_group = 0.15, T = 4, sample_sizes = 50,
               replicates = 1, population = population, groups = "group",
               predictor = "x", seed = 11, ...)
  }

  default <- simulate()
  explicit <- simulate(rho_beta = 0.5, rho_group = 0.5, rho_gamma = 0.5)
  #reference values were generated with the package before rho_beta, rho_group, and rho_gamma were added
  reference_truth <- c(0.638272396367356, 0.517104515598758, 0.575821322369126,
                       0.537048241139396, 0.631419820356273, 0.574151633258196,
                       0.569536085595905, 0.558384677213141, 0.477179043660016,
                       0.426362400041839, 0.450368078146270, 0.419114877348559,
                       0.398484970326176, 0.462829842903843, 0.337515014171763,
                       0.470407964707749)
  reference_y <- c(3, 3, 6, 2, 5, 0, 2, 4, 6, 3, 1, 3, 3, 1, 3, 3, 8, 0, 3, 1,
                   2, 1, 3, 1, 6, 3, 7, 3, 4, 0, 2, 3)

  expect_equal(default$data[[1]]$pop_truth$truth, reference_truth,
               tolerance = 1e-12)
  expect_equal(default$data[[1]]$sample$Y, reference_y)
  expect_identical(default$data, explicit$data)
  expect_equal(unlist(default$design[c("rho_dgp", "rho_beta", "rho_group",
                                       "rho_gamma")]),
               c(rho_dgp = 0.5, rho_beta = 0.5, rho_group = 0.5,
                 rho_gamma = 0.5))
  expect_equal(simulate(rho = 0.8)$design$rho_gamma, 0.8)
})

test_that("simulateTS applies each persistence only to its own paths", {
  population <- tidyr::crossing(unit = c("a", "b", "c", "d"),
                                group = c("one", "two")) |>
    dplyr::mutate(count = 50, x = rep(c(-1, 0, 1, 3), each = 2))
  simulate <- function(...) {
    simulateTS(nu_gamma = 0.2, nu_group = 0.15, T = 6, sample_sizes = 50,
               replicates = 1, population = population, groups = "group",
               predictor = "x", seed = 12, ...)
  }
  latent <- function(simulation, name) {
    dplyr::filter(simulation$data[[1]]$latent_par,
                  .data$parameter == name,
                  .data$component == "dynamic")$value
  }

  base <- simulate()
  beta <- simulate(rho_beta = -0.6)
  group <- simulate(rho_group = 0.95)
  coefficient <- simulate(rho_gamma = 0.1)
  #every AR(1) path draws the same number of random values whatever its persistence, so changing one persistence leaves the other paths unchanged
  parameters <- c("beta_0", "unit", "group", "gamma")
  changed <- function(simulation) {
    vapply(parameters, function(parameter) {
      !identical(latent(simulation, parameter), latent(base, parameter))
    }, logical(1))
  }

  expect_equal(changed(beta), c(beta_0 = TRUE, unit = FALSE, group = FALSE,
                                gamma = FALSE))
  expect_equal(changed(group), c(beta_0 = FALSE, unit = FALSE, group = TRUE,
                                 gamma = FALSE))
  expect_equal(changed(coefficient), c(beta_0 = FALSE, unit = FALSE,
                                       group = FALSE, gamma = TRUE))
  expect_equal(beta$design$rho_beta, -0.6)
  expect_equal(beta$design$rho_dgp, 0.5)
  expect_error(simulate(rho_beta = 1), "rho_beta must be between -1 and 1")
  expect_error(simulate(rho_group = -1.2, rho_gamma = 1),
               "rho_group, rho_gamma must be between -1 and 1")
  expect_error(simulate(rho_gamma = NA_real_), "Invalid parameters: rho_gamma")
})

test_that("simulateTS supports multiple and categorical predictors", {
  population <- tidyr::crossing(unit = c("a", "b", "c", "d"),
                                group = c("one", "two")) |>
    dplyr::mutate(count = 50,
                  x = rep(c(-1, 0, 1, 3), each = 2),
                  region = rep(c("North", "South", "South", "West"), each = 2))
  gamma <- c(x = 0.2, "region:North" = 0.3, "region:South" = -0.1,
             "region:West" = -0.2)

  result <- simulateTS(gamma = gamma, nu_gamma = 0, T = 3, sample_sizes = 40,
                       replicates = 1, sigma_unit = 0, nu_unit = 0,
                       lambda = 0, nu_group = 0, population = population,
                       groups = "group", predictor = c("x", "region"))
  point <- result$data[[1]]
  paths <- dplyr::filter(point$latent_par, .data$parameter == "gamma")
  shift <- dplyr::filter(point$latent_par,
                         .data$parameter == "beta_shift")$value
  group_effect <- dplyr::filter(point$latent_par,
                                .data$parameter == "group",
                                .data$component == "stable")
  units <- dplyr::distinct(result$poststrat, .data$unit, .data$x,
                           .data$region)
  expected_eta <- shift + 0.2*(units$x - mean(units$x)) +
    gamma[paste0("region:", units$region)]
  #with no unit, aggregate, or group variation, each unit's truth is the predictor effect averaged over its two equal-sized groups, whose stable effects are zero for these non-Census categories
  expected_truth <- stats::plogis(expected_eta)
  truth <- dplyr::filter(point$pop_truth, .data$period == 1)

  expect_equal(result$design$gamma[[1]], gamma)
  expect_true(all(c("x", "region") %in% names(point$sample)))
  expect_equal(sort(unique(paths$level)), sort(names(gamma)))
  expect_equal(group_effect$value, c(0, 0))
  expect_equal(truth$truth, unname(expected_truth))
  expect_error(simulateTS(gamma = gamma[-1], population = population,
                          groups = "group",
                          predictor = c("x", "region")),
               "Missing: x")
  expect_error(simulateTS(gamma = c(gamma, z = 1), population = population,
                          groups = "group",
                          predictor = c("x", "region")),
               "Unexpected: z")
  expect_error(simulateTS(gamma = 0.1, population = population,
                          groups = "group",
                          predictor = c("x", "region")),
               "named vector")
  expect_error(simulateTS(gamma = replace(gamma, "region:West", 0.5),
                          population = population, groups = "group",
                          predictor = c("x", "region")),
               "sum to zero")
  expect_error(simulateTS(population = dplyr::mutate(population,
                                                     x = dplyr::row_number()),
                          groups = "group", predictor = "x"),
               "exactly one value within every unit")
})

test_that("simulateTS standardizes numeric predictors only in the latent model", {
  population <- tibble::tibble(unit = c("a", "b", "c"), count = c(60, 40, 50),
                               x = c(10, 20, 60))

  raw <- simulateTS(gamma = 0.02, T = 3, sample_sizes = 30, replicates = 1,
                    population = population, groups = character(),
                    predictor = "x", seed = 6)
  scaled <- simulateTS(gamma = 0.02*stats::sd(population$x),
                       standardize = TRUE, T = 3, sample_sizes = 30,
                       replicates = 1, population = population,
                       groups = character(), predictor = "x", seed = 6)

  expect_equal(raw$poststrat$x, population$x)
  expect_equal(scaled$poststrat$x, population$x)
  expect_equal(raw$data[[1]]$pop_truth, scaled$data[[1]]$pop_truth)
  expect_true(scaled$design$standardize)
})

test_that("diagnoseTS recovers predictor coefficients from simulateTS data", {
  population <- tibble::tibble(unit = paste0("s", 1:40), count = 100,
                               x = seq(-2, 2, length.out = 40),
                               region = rep(c("n", "s", "w", "e"), 10))
  gamma <- c(x = 0.8, "region:e" = 0.4, "region:n" = -0.1,
             "region:s" = -0.1, "region:w" = -0.2)

  simulation <- simulateTS(gamma = gamma, nu_gamma = 0, nu_unit = 0.05,
                           sigma_unit = 0.05, T = 5, sample_sizes = 10000,
                           replicates = 1, population = population,
                           groups = character(),
                           predictor = c("x", "region"), seed = 3)
  sample <- simulation$data[[1]]$sample
  individuals <- dplyr::bind_rows(
    tidyr::uncount(dplyr::mutate(sample, y = 1), Y),
    tidyr::uncount(dplyr::mutate(sample, y = 0), Y_failure)
  )

  result <- suppressWarnings(diagnoseTS(individuals, outcome = "y",
                                        time = "period", unit = "unit",
                                        predictors = c("x", "region")))
  plain <- suppressWarnings(diagnoseTS(individuals, outcome = "y",
                                       time = "period", unit = "unit"))

  expect_equal(names(result$gamma), names(gamma))
  expect_equal(names(result$nu_gamma), names(gamma))
  expect_equal(result$gamma, gamma, tolerance = 0.15)
  expect_equal(sum(result$gamma[-1]), 0)
  expect_true(all(is.finite(result$nu_gamma)))
  expect_equal(names(result)[17:19], c("gamma", "nu_gamma", "sample_sizes"))
  expect_length(plain$gamma, 0)
  expect_length(plain$nu_gamma, 0)
})

test_that("diagnoseTS re-centers level effects when a level is missing from a period", {
  set.seed(21)
  data <- tidyr::crossing(year = 1:5, state = letters[1:6], person = 1:60) |>
    dplyr::mutate(region = rep(c("n", "s", "w"), each = 2*60, times = 5),
                  y = stats::rbinom(dplyr::n(), 1,
                                    stats::plogis(0.3*(region == "w")))) |>
    dplyr::filter(!(year == 2 & region == "w"))

  result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                        unit = "state", predictors = "region"))

  expect_equal(names(result$gamma), c("region:n", "region:s", "region:w"))
  expect_true(all(is.finite(result$gamma)))
  expect_equal(sum(result$gamma), 0)
  expect_true(all(is.finite(result$nu_gamma)))
})

test_that("diagnoseTS bootstraps predictor coefficients as separate columns", {
  set.seed(8)
  data <- tidyr::crossing(year = 1:5, state = letters[1:6], person = 1:40) |>
    dplyr::mutate(x = rep(seq(-1, 1, length.out = 6), each = 40, times = 5),
                  region = rep(c("n", "s", "s", "w", "w", "n"), each = 40,
                               times = 5),
                  y = stats::rbinom(dplyr::n(), 1, stats::plogis(0.4*x)))
  coefficient_names <- c("gamma[x]", "gamma[region:n]", "gamma[region:s]",
                         "gamma[region:w]", "nu_gamma[x]", "nu_gamma[region:n]",
                         "nu_gamma[region:s]", "nu_gamma[region:w]")

  result <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                        unit = "state",
                                        predictors = c("x", "region"),
                                        bootstrap = TRUE, reps = 5, seed = 2))
  plain <- suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                       unit = "state", bootstrap = TRUE,
                                       reps = 5, seed = 2))
  summary <- result$bootstrap$summary

  expect_true(all(coefficient_names %in% names(result$bootstrap$draws)))
  expect_equal(utils::tail(summary$parameter, 8), coefficient_names)
  expect_equal(unname(summary$estimate[summary$parameter == "gamma[x]"]),
               result$gamma[["x"]])
  expect_equal(unname(summary$estimate[summary$parameter == "nu_gamma[region:w]"]),
               result$nu_gamma[["region:w"]])
  expect_false(any(grepl("gamma\\[", names(plain$bootstrap$draws))))
})

test_that("seeds reproduce results and leave the session random-number state unchanged", {
  population <- tibble::tibble(unit = c("a", "b", "c"), count = c(60, 40, 50),
                               x = c(-1, 0, 2))
  set.seed(5)
  data <- tidyr::crossing(year = 1:5, state = letters[1:6], person = 1:40) |>
    dplyr::mutate(y = stats::rbinom(dplyr::n(), 1, 0.4))

  simulate <- function(seed) {
    simulateTS(T = 3, sample_sizes = 50, replicates = 1,
               population = population, groups = character(),
               predictor = "x", seed = seed)
  }
  bootstrap <- function(seed) {
    suppressWarnings(diagnoseTS(data, outcome = "y", time = "year",
                                unit = "state", bootstrap = TRUE, reps = 3,
                                seed = seed))$bootstrap$draws
  }

  #a seeded call returns the same output every time and does not advance or replace the session stream
  set.seed(99)
  expected_next <- stats::runif(1)
  set.seed(99)
  first <- simulate(7)
  second <- simulate(7)
  boot_first <- bootstrap(7)
  boot_second <- bootstrap(7)

  expect_equal(stats::runif(1), expected_next)
  expect_equal(first$data, second$data)
  expect_equal(first$design$seed, 7L)
  expect_equal(boot_first, boot_second)

  #without a seed, results come from the session stream, so a session seed reproduces them
  set.seed(12)
  unseeded <- simulate(NULL)
  set.seed(12)
  unseeded_again <- simulate(NULL)

  expect_equal(unseeded$data, unseeded_again$data)
  expect_false(identical(unseeded$data, simulate(NULL)$data))
  expect_true(is.na(unseeded$design$seed))

  #a session with no random-number state yet is left without one
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    saved_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved_seed, envir = globalenv()), add = TRUE)
    rm(".Random.seed", envir = globalenv())
  }

  simulate(7)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))

  expect_error(simulate(1.5), "`seed` must be `NULL` or one integer")
  expect_error(simulate("a"), "`seed` must be `NULL` or one integer")
  expect_error(bootstrap(c(1, 2)), "`seed` must be `NULL` or one integer")
})
