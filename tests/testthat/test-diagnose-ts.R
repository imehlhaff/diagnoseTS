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
