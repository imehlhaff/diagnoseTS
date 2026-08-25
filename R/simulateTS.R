#' Simulate a Repeated Cross-Sectional Time Series
#'
#' Generates repeated cross-sectional binary data under specified temporal,
#' geographic, and information conditions. Population defined by US Census data
#' unless a custom population is supplied.
#'
#' Most features of the population data-generating process are customizable via
#' arguments to the function. Except for exact design elements like sample size
#' or time series length, diagnostics calculated from any finite sample will vary
#' around the specified values because temporal changes and binary outcomes
#' retain a stochastic element. 
#'
#' @param nu_state Nonnegative numeric scalar giving the stationary standard
#'   deviation of state effects over time. `lambda` and `nu_state` cannot vary
#'   independently. If only one is specified, the other is adjusted automatically
#'   to preserve a constant total temporal variance.
#' @param rho Numeric scalar giving temporal persistence in \eqn{(-1, 1)}.
#' @param p Numeric scalar in \eqn{(0, 1]} giving the probability that a state receives
#'   an innovation in a given time period. Values near one produce frequent
#'   incremental changes; near zero produce rarer, larger changes.
#' @param lambda Numeric scalar in \eqn{[0, 1]} giving the proportion of temporal variance
#'   attributable to a national trend.
#' @param pi_bar Numeric scalar in \eqn{(0, 1)} giving the population-average probability
#'   that the binary outcome equals one.
#' @param sigma_state Nonnegative numeric scalar giving the standard deviation of
#'   stable state effects.
#' @param cv_h Nonnegative numeric scalar giving the coefficient of variation in
#'   state innovations.
#' @param T Integer scalar giving the number of periods. Must be at least 2. When
#'   `T = 2`, realized values of `rho`, `p`, and `cv_h` may be unstable.
#' @param sample_sizes Positive integer scalar or a positive integer vector of
#'   length `T` giving the sample size in each period. Supply one value to use the
#'   same size in every period. When a vector is supplied and `T` is omitted, its
#'   length determines `T`.
#' @param replicates Positive integer scalar giving the number of independent
#'   repeated samples drawn from the same population.
#' @param population Data frame containing a cell-level population, or `NULL` to
#'   construct one from Census data using [buildPoststrat()]. Each row must
#'   identify a geographic unit and demographic cell and provide its population
#'   count. Counts determine both state sample shares and demographic composition.
#' @param demographics Character vector naming the demographic columns in
#'   population, or the dimensions to request from [buildPoststrat()]. A manual
#'   population may use arbitrary demographic column names.
#' @param unit Character scalar naming the geographic-unit column in a manual
#'   population.
#' @param population_count Character scalar naming the population-count column
#'   in a manual population.
#' @param predictor Character scalar naming a numeric unit-level predictor in
#'   a manual population. When `NULL`, any units with U.S. state abbreviations are
#'   assigned presidential vote predictor values. Otherwise, unit-level predictor
#'   is set to zero.
#' @param ipums Optional path to a manually downloaded IPUMS USA data file. See
#'   [buildPoststrat()] for supported formats. Used when `population` is omitted.
#'   When omitted, the exact extract is requested through the IPUMS API.
#' @param ipums_api_key Optional IPUMS API key used when both `population` and
#'   `ipums` are omitted. Alternatively, set environment variable `IPUMS_API_KEY`.
#' @param cache_dir Directory used to retain downloaded files. Defaults to the
#'   directory returned by [tools::R_user_dir()].
#' @param refresh Logical. Download fresh copies even when cached files are
#'   available.
#' @param seed Integer scalar giving the random seed governing the generation of the
#'   population and repeated samples.
#'
#' @return A list containing `design`, `data`, and `poststrat`. The first element of
#'   `data` contains a grouped-binomial survey, exact state-period `pop_truth`,
#'   realized `latent_par`, and its design row. `poststrat` contains population cells.
#'
#' @examples
#' population <- tidyr::crossing(region = c("a", "b", "c"),
#'                               sex = c("female", "male")) |>
#'   dplyr::mutate(population = c(600, 550, 400, 450, 300, 200),
#'                 predictor = rep(c(-1, 0, 1), each = 2))
#'
#' simulation <- simulateTS(rho = 0.7, p = 0.4, pi_bar = 0.35,
#'                          T = 3, sample_sizes = c(100, 120, 140),
#'                          replicates = 1, population = population,
#'                          demographics = "sex", unit = "region",
#'                          population_count = "population",
#'                          predictor = "predictor")
#'
#' survey <- simulation$data[[1]]$survey
#' truth <- simulation$data[[1]]$pop_truth
#'
#' @export

simulateTS <- function(nu_state = 0.2, rho = 0.5, p = 0.5, lambda = 0.5,
                       pi_bar = 0.5, sigma_state = 0.1, cv_h = 0.5, T = 10,
                       sample_sizes = 2500, replicates = 100,
                       population = NULL,
                       demographics = c("sex_race", "age", "educ"),
                       unit = "state", population_count = "N_sc",
                       predictor = NULL, ipums = NULL,
                       ipums_api_key = Sys.getenv("IPUMS_API_KEY", unset = ""),
                       cache_dir = tools::R_user_dir("diagnoseTS", "data"),
                       refresh = FALSE, seed = 123) {
  nu_state_set <- !missing(nu_state)
  lambda_set <- !missing(lambda)
  T_set <- !missing(T)
  sample_sizes_set <- !missing(sample_sizes)

  if (sample_sizes_set && length(sample_sizes) > 1 && !T_set) {
    T <- length(sample_sizes)
  }

  .check.sim.parameters(nu_state, rho, p, lambda, pi_bar, sigma_state, cv_h,
                        T, sample_sizes, replicates, seed)

  if (length(sample_sizes) == 1) {
    sample_sizes <- rep(sample_sizes, T)
  }

  if (length(sample_sizes) != T) {
    stop("sample_sizes must contain one value or exactly T values.",
         call. = FALSE)
  }

  sample_sizes <- as.integer(sample_sizes)
  names(sample_sizes) <- seq_len(T)

  temporal_scale <- .sim.temporal.scale(nu_state, lambda, nu_state_set,
                                        lambda_set)
  nu_state <- temporal_scale$nu_state
  nu_beta <- temporal_scale$nu_beta

  poststrat <- .sim.population(population, demographics, unit,
                              population_count, predictor, ipums,
                              ipums_api_key, cache_dir, refresh)

  if (cv_h >= sqrt(dplyr::n_distinct(poststrat$state) - 1)) {
    stop("cv_h is too large for the number of geographic units in population. Supply a value below sqrt(number of units - 1).",
         call. = FALSE)
  }

  parameters <- list(nu_state = nu_state, nu_beta = nu_beta, rho = rho, p = p,
                     lambda = lambda, pi_bar = pi_bar, sigma_state = sigma_state,
                     cv_h = cv_h, T = as.integer(T), sample_sizes = sample_sizes,
                     replicates = as.integer(replicates), beta_0 = 0, gamma = 0.1,
                     nu_gamma = 0, nu_group = 0.1)

  generated <- .generate.simulation(parameters, poststrat, demographics, seed)

  design <- tibble::tibble(point = 1L, value = NA_real_, cond_id = 1L,
                           nu_state = nu_state, nu_beta = nu_beta,
                           rho_dgp = rho, p = p, lambda = lambda,
                           pi_bar = pi_bar, sigma_state = sigma_state,
                           cv_h = cv_h, nu_gamma = parameters$nu_gamma,
                           beta_0 = parameters$beta_0,
                           gamma = parameters$gamma,
                           nu_group = parameters$nu_group,
                           generated_T = as.integer(T),
                           n_replicates = as.integer(replicates),
                           sample_sizes = list(sample_sizes))

  point <- list(survey = generated$survey,
                pop_truth = generated$pop_truth,
                latent_par = generated$latent_par,
                design = design)

  list(design = design, data = list(custom = point),
       poststrat = poststrat)
}
