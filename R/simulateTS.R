#' Simulate a Repeated Cross-Sectional Time Series
#'
#' Generates repeated cross-sectional binary data under specified temporal,
#' unit-level, and information conditions. Population defined by US Census data
#' unless a custom population is supplied.
#'
#' Most features of the population data-generating process are customizable via
#' arguments to the function. Except for exact design elements like sample size
#' or time series length, diagnostics calculated from any finite sample will vary
#' around the specified values because temporal changes and binary outcomes
#' retain a stochastic element. 
#'
#' @param nu_unit Nonnegative numeric scalar giving the stationary standard
#'   deviation of unit effects over time. `lambda` and `nu_unit` jointly
#'   determine the variance of the over-time innovations. If only `lambda` is
#'   specified, total temporal variance is reallocated between
#'   the aggregate and unit components. Otherwise, `nu_unit` is used as given and the aggregate temporal scale is derived for the given `lambda`. `lambda = 1` therefore requires `nu_unit = 0`.
#' @param rho Numeric scalar giving temporal persistence of unit effects in
#'   \eqn{(-1, 1)}. Also the default persistence for the aggregate, group, and
#'   predictor-coefficient paths.
#' @param rho_beta Numeric scalar in \eqn{(-1, 1)} giving temporal
#'   persistence of the aggregate intercept path. Defaults to `rho`.
#' @param rho_group Numeric scalar in \eqn{(-1, 1)} giving temporal
#'   persistence of the dynamic group effects. Defaults to `rho`.
#' @param rho_gamma Numeric scalar in \eqn{(-1, 1)} giving temporal
#'   persistence of the predictor-coefficient paths. Defaults to `rho`.
#' @param p Numeric scalar in \eqn{(0, 1]} giving the probability that a unit receives
#'   an innovation in a given time period. Values near one produce frequent
#'   incremental changes; near zero produce rarer, larger changes.
#' @param lambda Numeric scalar in \eqn{[0, 1]} giving the proportion of temporal variance
#'   attributable to an aggregate trend shared by all units.
#' @param pi_bar Numeric scalar in \eqn{(0, 1)} giving the population-average probability
#'   that the binary outcome equals one.
#' @param sigma_unit Nonnegative numeric scalar giving the standard deviation of
#'   stable unit effects.
#' @param cv_h Nonnegative numeric scalar giving the coefficient of variation in
#'   unit innovations.
#' @param gamma Numeric coefficients on the unit-level predictors, on the logit
#'   scale. A single unnamed value is allowed when there is exactly one numeric
#'   predictor. Otherwise, supply a named vector with one value for each numeric
#'   predictor, named by its column, and one value for each level of each
#'   categorical predictor, named `"predictor:level"`. These are also the names
#'   returned by [diagnoseTS()]. 
#' @param nu_gamma Nonnegative numeric stationary standard deviation of each
#'   coefficient's AR(1) path around its value in `gamma`, with persistence
#'   `rho_gamma`. Supply one value for every coefficient or
#'   a named vector matching `gamma`. The default `0` holds coefficients constant.
#' @param nu_group Nonnegative numeric scalar giving the stationary standard
#'   deviation of the dynamic group effects.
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
#'   identify a unit and group cell and provide its population
#'   count. Counts determine both unit sample shares and group composition.
#' @param groups Character vector naming the group columns in
#'   population, or the demographic dimensions to request from [buildPoststrat()]. A manual
#'   population may use arbitrary group column names.
#' @param unit Character scalar naming the unit column in a manual
#'   population. The default matches the frame returned by
#'   `buildPoststrat(benchmark = "simulation")`.
#' @param population_count Character scalar naming the population-count column
#'   in a manual population. The default matches the frame returned by
#'   `buildPoststrat(benchmark = "simulation")`.
#' @param predictor Character vector naming unit-level predictor columns in a
#'   manual population. Each predictor must take one value within each
#'   unit. Numeric predictors enter with one slope each; other predictors are
#'   treated as categorical, with one effect per level. When `NULL`, a predictor
#'   named `pres` is created that assigns presidential vote predictor values to
#'   units with U.S. state abbreviations and zero to all other units. The
#'   Census-derived population contains only `pres`.
#' @param standardize Logical scalar. Numeric predictors are always centered at
#'   their mean across units before `gamma` is applied; when `TRUE`,
#'   they are also divided by their standard deviation across units, matching
#'   `standardize = TRUE` in [diagnoseTS()]. The returned sample and population
#'   retain the predictors as supplied.
#' @param ipums Optional path to a manually downloaded IPUMS USA data file. See
#'   [buildPoststrat()] for supported formats. Used when `population` is omitted.
#'   When omitted, the exact extract is requested through the IPUMS API.
#' @param ipums_api_key Optional IPUMS API key used when both `population` and
#'   `ipums` are omitted. Alternatively, set environment variable `IPUMS_API_KEY`.
#' @param cache_dir Directory used to retain downloaded files. Defaults to the
#'   directory returned by [tools::R_user_dir()].
#' @param refresh Logical. Download fresh copies even when cached files are
#'   available.
#' @param seed Optional integer giving the random seed. When `NULL`, draws come from the system RNG state.
#'
#' @return A list containing `design`, `data`, and `poststrat`. The first element of
#'   `data` contains a grouped-binomial `sample` with columns `unit` and
#'   `period`, exact unit-period `pop_truth`,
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
#'                          groups = "sex", unit = "region",
#'                          population_count = "population",
#'                          predictor = "predictor")
#'
#' sample <- simulation$data[[1]]$sample
#' truth <- simulation$data[[1]]$pop_truth
#'
#' @export

simulateTS <- function(nu_unit = 0.2, rho = 0.5, rho_beta = rho,
                       rho_group = rho, rho_gamma = rho, p = 0.5, lambda = 0.5,
                       pi_bar = 0.5, sigma_unit = 0.1, cv_h = 0.5,
                       gamma = 0.1, nu_gamma = 0, nu_group = 0.1, T = 10,
                       sample_sizes = 2000, replicates = 100,
                       population = NULL,
                       groups = c("sex_race", "age", "educ"),
                       unit = "unit", population_count = "count",
                       predictor = NULL, standardize = FALSE, ipums = NULL,
                       ipums_api_key = Sys.getenv("IPUMS_API_KEY", unset = ""),
                       cache_dir = tools::R_user_dir("diagnoseTS", "data"),
                       refresh = FALSE, seed = NULL) {
  nu_unit_set <- !missing(nu_unit)
  lambda_set <- !missing(lambda)
  T_set <- !missing(T)
  sample_sizes_set <- !missing(sample_sizes)

  if (sample_sizes_set && length(sample_sizes) > 1 && !T_set) {
    T <- length(sample_sizes)
  }

  .check.sim.parameters(nu_unit, rho, rho_beta, rho_group, rho_gamma, p,
                        lambda, pi_bar, sigma_unit, cv_h, nu_group, T,
                        sample_sizes, replicates, seed)

  if (!is.logical(standardize) || length(standardize) != 1 ||
      is.na(standardize)) {
    stop("standardize must be either TRUE or FALSE.", call. = FALSE)
  }

  if (length(sample_sizes) == 1) {
    sample_sizes <- rep(sample_sizes, T)
  }

  if (length(sample_sizes) != T) {
    stop("sample_sizes must contain one value or exactly T values.",
         call. = FALSE)
  }

  sample_sizes <- as.integer(sample_sizes)
  names(sample_sizes) <- seq_len(T)

  temporal_scale <- .sim.temporal.scale(nu_unit, lambda, nu_unit_set,
                                        lambda_set)
  nu_unit <- temporal_scale$nu_unit
  nu_beta <- temporal_scale$nu_beta

  poststrat <- .sim.population(population, groups, unit,
                              population_count, predictor, ipums,
                              ipums_api_key, cache_dir, refresh)

  if (cv_h >= sqrt(dplyr::n_distinct(poststrat$unit) - 1)) {
    stop("cv_h is too large for the number of units in population. Supply a value below sqrt(number of units - 1).",
         call. = FALSE)
  }

  predictors <- if (is.null(predictor)) "pres" else predictor
  coefficients <- .sim.coefficients(gamma, nu_gamma, poststrat, predictors)

  parameters <- list(nu_unit = nu_unit, nu_beta = nu_beta, rho = rho,
                     rho_beta = rho_beta, rho_group = rho_group,
                     rho_gamma = rho_gamma, p = p,
                     lambda = lambda, pi_bar = pi_bar, sigma_unit = sigma_unit,
                     cv_h = cv_h, T = as.integer(T), sample_sizes = sample_sizes,
                     replicates = as.integer(replicates), beta_0 = 0,
                     coefficients = coefficients, standardize = standardize,
                     nu_group = nu_group)

  #seed immediately before generation so a seed reproduces earlier output
  restore_seed <- .set.seed.locally(seed)
  on.exit(restore_seed(), add = TRUE)
  generated <- .generate.simulation(parameters, poststrat, groups)

  design <- tibble::tibble(point = 1L, value = NA_real_, cond_id = 1L,
                           nu_unit = nu_unit, nu_beta = nu_beta,
                           rho_dgp = rho, rho_beta = rho_beta,
                           rho_group = rho_group, rho_gamma = rho_gamma,
                           p = p, lambda = lambda,
                           pi_bar = pi_bar, sigma_unit = sigma_unit,
                           cv_h = cv_h,
                           nu_gamma = list(stats::setNames(coefficients$nu_gamma,
                                                           coefficients$entry)),
                           beta_0 = parameters$beta_0,
                           gamma = list(stats::setNames(coefficients$gamma,
                                                        coefficients$entry)),
                           nu_group = nu_group, standardize = standardize,
                           generated_T = as.integer(T),
                           n_replicates = as.integer(replicates),
                           sample_sizes = list(sample_sizes),
                           seed = if (is.null(seed)) NA_integer_ else
                             as.integer(seed))

  point <- list(sample = generated$sample,
                pop_truth = generated$pop_truth,
                latent_par = generated$latent_par,
                design = design)

  list(design = design, data = list(custom = point),
       poststrat = poststrat)
}
