test_that("diagnoseTS returns all simulation dimensions", {
  set.seed(42)
  data <- tidyr::crossing(year = 1:6, state = letters[1:5], respondent = 1:50) |>
    dplyr::mutate(group = rep(c("a", "b"), length.out = dplyr::n()),
                  predictor = rep(seq(-1, 1, length.out = 5), each = 50, times = 6),
                  weight = stats::runif(dplyr::n(), 0.5, 1.5),
                  y = stats::rbinom(dplyr::n(), 1,
                                    stats::plogis(-0.4 + 0.2*predictor + 0.08*year)))

  result <- diagnoseTS(data, outcome = "y", time = "year", unit = "state",
                       groups = "group", predictors = "predictor", weight = "weight")

  expect_true(all(c("pi_bar", "rho", "nu_state", "p", "lambda",
                    "sigma_state", "cv_h", "T") %in%
                    names(result)))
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

  respondent_result <- diagnoseTS(data, outcome = "y", time = "year",
                                  unit = "state", groups = "group",
                                  predictors = "predictor", bootstrap = TRUE,
                                  reps = 4, seed = 123)
  cluster_result <- diagnoseTS(data, outcome = "y", time = "year",
                               unit = "state", groups = "group",
                               predictors = "predictor", bootstrap = TRUE,
                               reps = 3, resample = "cluster",
                               cluster = "cluster", seed = 123)
  unit_result <- diagnoseTS(data, outcome = "y", time = "year",
                            unit = "state", groups = "group",
                            predictors = "predictor", bootstrap = TRUE,
                            reps = 3, resample = "unit", seed = 123)
  unstratified_result <- diagnoseTS(data, outcome = "y", time = "year",
                                    unit = "state", groups = "group",
                                    predictors = "predictor",
                                    bootstrap = TRUE, reps = 3,
                                    resample = "unstratified", seed = 123)

  expect_equal(nrow(respondent_result$bootstrap$draws), 4)
  expect_equal(nrow(respondent_result$bootstrap$summary), 9)
  expect_true(all(c("estimate", "boot_mean", "bias", "se", "lower",
                    "upper") %in% names(respondent_result$bootstrap$summary)))
  expect_equal(cluster_result$bootstrap$design$resample, "cluster")
  expect_equal(nrow(cluster_result$bootstrap$draws), 3)
  expect_equal(unit_result$bootstrap$design$resample, "unit")
  expect_equal(unstratified_result$bootstrap$design$resample,
               "unstratified")
})

test_that("simulateTS returns analysis-ready exact-size samples", {
  population <- tidyr::crossing(region = c("a", "b", "c"),
                                group = c("one", "two")) |>
    dplyr::mutate(N = c(600, 550, 400, 450, 300, 200),
                  x = rep(c(-1, 0, 1), each = 2))

  result <- simulateTS(sample_sizes = c(80, 100, 120), replicates = 2,
                       sigma_state = 0.2, cv_h = 0.3,
                       population = population, demographics = "group",
                       unit = "region", population_count = "N",
                       predictor = "x")
  point <- result$data[[1]]
  sizes <- dplyr::group_by(point$survey, .data$samp_id, .data$year) |>
    dplyr::summarise(n = sum(.data$Y_total), .groups = "drop")
  state_weights <- dplyr::group_by(result$poststrat, .data$state) |>
    dplyr::summarise(weight = sum(.data$national_weight), .groups = "drop")
  truth <- dplyr::left_join(point$pop_truth, state_weights, by = "state")
  stable_state <- dplyr::filter(point$latent_par,
                                .data$parameter == "state",
                                .data$component == "stable")
  state_scale <- dplyr::filter(point$latent_par,
                               .data$parameter == "state_volatility")

  expect_equal(names(result), c("design", "data", "poststrat"))
  expect_equal(result$design$generated_T, 3)
  expect_equal(sizes$n, rep(c(80, 100, 120), 2))
  expect_equal(nrow(point$pop_truth), 9)
  expect_true(all(c("Y", "Y_failure", "Y_total", "pres") %in%
                    names(point$survey)))
  expect_true(all(point$survey$Y + point$survey$Y_failure ==
                    point$survey$Y_total))
  expect_equal(sum(truth$truth*truth$weight)/result$design$generated_T,
               result$design$pi_bar)
  expect_equal(stats::sd(stable_state$value), result$design$sigma_state)
  expect_equal(sqrt(mean((state_scale$value - mean(state_scale$value))^2))/
                 mean(state_scale$value), result$design$cv_h)
})

test_that("simulateTS respects the national variance decomposition", {
  population <- tibble::tibble(state = c("a", "b"), N_sc = c(60, 40))
  national <- simulateTS(lambda = 1, T = 3, sample_sizes = 20,
                         replicates = 1, population = population,
                         demographics = character())
  state <- simulateTS(nu_state = 0.1, T = 3, sample_sizes = 20,
                      replicates = 1, population = population,
                      demographics = character())

  expect_equal(national$design$nu_state, 0)
  expect_gt(national$design$nu_beta, 0)
  expect_equal(state$design$nu_beta^2/
                 (state$design$nu_beta^2 + state$design$nu_state^2),
               state$design$lambda)
  expect_error(simulateTS(nu_state = 0.1, lambda = 1),
               "requires nu_state = 0")
})

test_that("simulateTS validates manual populations and design settings", {
  population <- tibble::tibble(state = c("a", "b"), N_sc = c(60, 40))

  two_periods <- simulateTS(T = 2, sample_sizes = 20, replicates = 1,
                            population = population,
                            demographics = character())

  expect_equal(two_periods$design$generated_T, 2)
  expect_error(simulateTS(T = 1, population = population,
                          demographics = character()), "at least 2")
  expect_error(simulateTS(T = 3, sample_sizes = c(20, 30),
                          population = population,
                          demographics = character()), "exactly T")
  expect_error(simulateTS(T = 3, population = population,
                          demographics = "group"), "missing required columns")
})

test_that("simulateTS selects the default geographic predictor", {
  states <- tibble::tibble(state = c("AL", "AK"), N_sc = c(60, 40),
                           pres = c(99, 99))
  regions <- tibble::tibble(state = c("a", "b"), N_sc = c(60, 40),
                            pres = c(99, 99))

  state_sim <- simulateTS(T = 2, sample_sizes = 20, replicates = 1,
                          population = states, demographics = character())
  region_sim <- simulateTS(T = 2, sample_sizes = 20, replicates = 1,
                           population = regions, demographics = character())

  expect_equal(state_sim$poststrat$pres,
               dplyr::filter(.sim.pres(), .data$state %in% c("AL", "AK"))$pres)
  expect_equal(region_sim$poststrat$pres, c(0, 0))
})
