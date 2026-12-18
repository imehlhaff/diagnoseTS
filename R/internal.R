#calculate a weighted mean while returning NA for groups with no positive finite weight

.weighted.mean <- function(x, weight) {
  valid <- is.finite(x) & is.finite(weight) & weight > 0

  if (!any(valid)) {
    return(NA_real_)
  }

  stats::weighted.mean(x[valid], weight[valid])
}

#convert logical, factor, and character 0/1 outcomes to numeric

.coerce.outcome <- function(x, outcome) {
  if (is.logical(x)) {
    return(as.numeric(x))
  }

  if (is.factor(x) || is.character(x)) {
    values <- as.character(x)

    if (!all(values[!is.na(values)] %in% c("0", "1"))) {
      stop("Outcome `", outcome, "` must contain only zero, one, or missing values.",
           call. = FALSE)
    }

    return(as.numeric(values))
  }

  x
}

#accept only period types with an unambiguous order - character and unordered factor periods sort alphabetically

.check.time <- function(x, time) {
  if (!(is.numeric(x) || inherits(x, "Date") || inherits(x, "POSIXct") ||
        is.ordered(x))) {
    stop("`", time, "` must be numeric, Date, POSIXct, or an ordered factor.",
         call. = FALSE)
  }
}

#return a note when observed periods are unevenly spaced - temporal diagnostics treat consecutive observed periods as one step apart

.check.spacing <- function(periods) {
  #ordered factor levels treated as equally spaced
  if (is.ordered(periods) || length(periods) < 3) {
    return(NULL)
  }

  periods <- sort(periods)

  even <- function(gaps) {
    all(gaps > 0) &&
      all(abs(gaps - gaps[[1]]) <= sqrt(.Machine$double.eps)*max(1, abs(gaps[[1]])))
  }

  #calendar months and years differ in length, so dates count as evenly spaced if they are evenly spaced in calendar months, in days, or exactly
  evenly_spaced <- if (is.numeric(periods)) {
    even(diff(periods))
  } else {
    calendar <- as.POSIXlt(periods)
    even(diff(calendar$year*12 + calendar$mon)) ||
      even(diff(as.numeric(as.Date(calendar)))) ||
      even(diff(as.numeric(periods)))
  }

  if (evenly_spaced) {
    return(NULL)
  }

  "Observed periods are unevenly spaced. Temporal diagnostics treat consecutive observed periods as one time period apart."
}

#calculate one complete set of diagnostic parameters from the supplied respondent data

.diagnose.once <- function(data, outcome, time, unit, groups, predictors,
                           standardize, weight) {
  estimate <- .estimate.outcome(data, outcome, time, unit, groups, predictors,
                                standardize, weight)

  if (!is.finite(estimate$rho) || abs(estimate$rho) >= 1) {
    stop("Temporal persistence could not be estimated. Verify that units are observed in consecutive periods and that their outcomes vary over time.",
         call. = FALSE)
  }

  parameters <- .summarise.outcome(estimate)
  sample_sizes <- tabulate(estimate$data$.period_id,
                           nbins = length(estimate$period_values))
  sample_sizes <- stats::setNames(sample_sizes,
                                  as.character(estimate$period_values))

  #unwrap list columns of predictor coefs
  result <- c(as.list(parameters[1, , drop = TRUE]),
              list(sample_sizes = sample_sizes))
  result$gamma <- parameters$gamma[[1]]
  result$nu_gamma <- parameters$nu_gamma[[1]]

  result
}

#validate random seed shared by diagnoseTS() and simulateTS()

.check.seed <- function(seed) {
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1 ||
                         !is.finite(seed) || seed != as.integer(seed))) {
    stop("`seed` must be `NULL` or one integer.", call. = FALSE)
  }
}

#set seed and return a function that restores the user's random-number state

.set.seed.locally <- function(seed) {
  if (is.null(seed)) {
    return(function() invisible(NULL))
  }

  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(),
                                inherits = FALSE) else NULL
  set.seed(as.integer(seed))

  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }

    invisible(NULL)
  }
}

#validate the requested resampling design and collect complete analysis rows

.prepare.bootstrap <- function(data, outcome, time, unit, groups, predictors,
                               weight, reps, resample, cluster, strata,
                               cluster_across_time, conf, seed) {
  resample <- match.arg(resample, c("unit_period", "period", "unit",
                                    "unstratified", "cluster"))

  if (!is.numeric(reps) || length(reps) != 1 || !is.finite(reps) ||
      reps < 2 || reps != as.integer(reps)) {
    stop("`reps` must be one integer greater than or equal to two.",
         call. = FALSE)
  }

  if (!is.numeric(conf) || length(conf) != 1 || !is.finite(conf) ||
      conf <= 0 || conf >= 1) {
    stop("`conf` must be one number strictly between zero and one.",
         call. = FALSE)
  }

  if (!is.logical(cluster_across_time) || length(cluster_across_time) != 1 ||
      is.na(cluster_across_time)) {
    stop("`cluster_across_time` must be either `TRUE` or `FALSE`.",
         call. = FALSE)
  }

  cluster_resample <- resample == "cluster"

  if (cluster_resample && (is.null(cluster) || length(cluster) != 1)) {
    stop("`cluster` must name one primary-sampling-unit column when `resample = \"cluster\"`.",
         call. = FALSE)
  }

  if (!cluster_resample && (!is.null(cluster) || length(strata) > 0 ||
                            cluster_across_time)) {
    stop("`cluster`, `strata`, and `cluster_across_time` apply only to cluster resampling.",
         call. = FALSE)
  }

  if (cluster_across_time && time %in% strata) {
    stop("Do not include the time column in `strata` when `cluster_across_time = TRUE`; clusters must be resampled across their complete observed histories.",
         call. = FALSE)
  }

  .check.seed(seed)

  analysis_columns <- unique(c(outcome, time, unit, groups, predictors, weight))
  design_columns <- unique(c(cluster, strata))
  missing_columns <- setdiff(c(analysis_columns, design_columns), names(data))

  if (length(missing_columns) > 0) {
    stop("Columns not found in `data`: ", paste(missing_columns, collapse = ", "),
         call. = FALSE)
  }

  complete <- stats::complete.cases(data[, analysis_columns, drop = FALSE])

  if (!is.null(weight)) {
    complete <- complete & is.finite(data[[weight]]) & data[[weight]] > 0
  }

  boot_data <- data[complete, , drop = FALSE]

  if (nrow(boot_data) == 0) {
    stop("No complete observations are available for bootstrapping.",
         call. = FALSE)
  }

  if (cluster_resample &&
      any(!stats::complete.cases(boot_data[, design_columns, drop = FALSE]))) {
    stop("The cluster and sampling-stratum columns must be observed for every observation used in the analysis.",
         call. = FALSE)
  }

  notes <- if (cluster_resample) {
    .check.bootstrap.clusters(boot_data, time, cluster, strata,
                              cluster_across_time)
  } else {
    NULL
  }

  list(data = boot_data,
       notes = notes,
       reps = as.integer(reps),
       resample = resample,
       cluster = cluster,
       strata = strata,
       cluster_across_time = cluster_across_time,
       conf = conf,
       seed = seed)
}

#rerun the full diagnostic procedure across bootstrap samples and summarize its sampling distribution

.bootstrap.diagnostics <- function(data, estimate, outcome, time, unit, groups,
                                   predictors, standardize, weight, reps,
                                   resample, cluster,
                                   strata, cluster_across_time, conf, seed) {
  design <- .prepare.bootstrap(data, outcome, time, unit, groups, predictors,
                               weight, reps, resample, cluster, strata,
                               cluster_across_time, conf, seed)

  restore_seed <- .set.seed.locally(design$seed)
  on.exit(restore_seed(), add = TRUE)

  #component persistences that are undefined for a design (rho_group without groups, rho_gamma without predictors) are NA in every draw
  parameter_names <- c("pi_bar", "rho", "rho_beta", "rho_group", "rho_gamma",
                       "nu_beta", "nu_unit", "nu_group", "lambda",
                       "sigma_unit", "p", "cv_h")

  #spread predictor coefs into one value per coefficient, returns NA when a replicate is missing a level 
  entries <- names(estimate$gamma)

  flatten_result <- function(result) {
    coefficients <- if (length(entries) == 0) numeric() else
      c(stats::setNames(result$gamma[entries], paste0("gamma[", entries, "]")),
        stats::setNames(result$nu_gamma[entries], paste0("nu_gamma[", entries, "]")))
    c(unlist(result[parameter_names]), coefficients)
  }

  estimate_values <- flatten_result(estimate)
  draw_names <- names(estimate_values)

  draws <- purrr::map_dfr(seq_len(design$reps), function(replicate) {
    sampled_data <- if (design$resample == "unit_period") {
      .bootstrap.respondents(design$data, c(time, unit))
    } else if (design$resample == "period") {
      .bootstrap.respondents(design$data, time)
    } else if (design$resample == "unit") {
      .bootstrap.respondents(design$data, unit)
    } else if (design$resample == "unstratified") {
      .bootstrap.respondents(design$data, character())
    } else {
      .bootstrap.clusters(design$data, time, design$cluster, design$strata,
                          design$cluster_across_time)
    }

    #if a resample loses a unit-period, group level, or transition, record the failure and keep going

    result <- tryCatch(.diagnose.once(sampled_data, outcome, time, unit, groups,
                                      predictors, standardize, weight),
                       error = function(error) conditionMessage(error))

    if (is.character(result)) {
      failed_draw <- stats::setNames(as.list(rep(NA_real_, length(draw_names))),
                                     draw_names)
      return(tibble::as_tibble(failed_draw) |>
               dplyr::mutate(replicate = replicate, error = result,
                             .before = 1))
    }

    tibble::as_tibble(as.list(flatten_result(result))) |>
      dplyr::mutate(replicate = replicate, error = NA_character_, .before = 1)
  })

  failures <- dplyr::filter(draws, !is.na(.data$error)) |>
    dplyr::select("replicate", "error")
  draws <- dplyr::select(draws, -"error")

  if (nrow(failures) == design$reps) {
    stop("Every bootstrap replicate failed. The first error was: ",
         failures$error[[1]], call. = FALSE)
  }

  if (nrow(failures) > 0) {
    design$notes <- c(design$notes,
                      paste0(nrow(failures), " of ", design$reps,
                             " bootstrap replicates failed. The most common error was: ",
                             names(which.max(table(failures$error)))))
  }

  alpha <- (1 - design$conf)/2

  #summarize parameters that are defined in this replicate

  summary <- tidyr::pivot_longer(draws, cols = -"replicate",
                                 names_to = "parameter", values_to = "value") |>
    dplyr::group_by(.data$parameter) |>
    dplyr::summarise(n_valid = sum(is.finite(.data$value)),
                     boot_mean = if (.data$n_valid[[1]] > 0)
                       mean(.data$value[is.finite(.data$value)]) else NA_real_,
                     se = if (.data$n_valid[[1]] > 1)
                       stats::sd(.data$value[is.finite(.data$value)]) else NA_real_,
                     lower = if (.data$n_valid[[1]] > 1)
                       stats::quantile(.data$value[is.finite(.data$value)],
                                       alpha, names = FALSE) else NA_real_,
                     upper = if (.data$n_valid[[1]] > 1)
                       stats::quantile(.data$value[is.finite(.data$value)],
                                       1 - alpha, names = FALSE) else NA_real_,
                     .groups = "drop") |>
    dplyr::mutate(estimate = estimate_values[.data$parameter],
                  bias = .data$boot_mean - .data$estimate,
                  .before = "n_valid") |>
    dplyr::filter(is.finite(.data$estimate) | .data$n_valid > 0) |>
    dplyr::arrange(match(.data$parameter, draw_names))

  out <- list(summary = summary,
              draws = draws,
              design = design[!names(design) %in% c("data", "notes")])
  attr(out, "notes") <- design$notes

  out
}

#resample respondents with replacement while preserving the requested design strata

.bootstrap.respondents <- function(data, strata) {
  rows <- .split.bootstrap.rows(data, strata)
  sampled_rows <- unlist(lapply(rows, function(index) {
    sample(index, length(index), replace = TRUE)
  }), use.names = FALSE)

  data[sampled_rows, , drop = FALSE]
}

#split row indices using one or more observed sampling-stratum variables

.split.bootstrap.rows <- function(data, strata) {
  if (length(strata) == 0) {
    return(list(seq_len(nrow(data))))
  }

  key <- do.call(interaction,
                 c(lapply(data[strata], as.character),
                   list(drop = TRUE, lex.order = TRUE)))
  split(seq_len(nrow(data)), key, drop = TRUE)
}

#return a note when a cluster bootstrap stratum contains too few primary sampling units to contribute sampling variance

.check.bootstrap.clusters <- function(data, time, cluster, strata,
                                      cluster_across_time) {
  bootstrap_strata <- if (cluster_across_time) strata else unique(c(time, strata))
  stratum_rows <- .split.bootstrap.rows(data, bootstrap_strata)
  cluster_counts <- vapply(stratum_rows, function(index) {
    dplyr::n_distinct(data[[cluster]][index])
  }, integer(1))

  if (all(cluster_counts >= 2)) {
    return(NULL)
  }

  paste0(sum(cluster_counts < 2),
         " bootstrap stratum or strata contain only one primary sampling unit and cannot contribute cluster-selection variance.")
}

#resample primary sampling units within survey strata while retaining their respondents as empirical blocks

.bootstrap.clusters <- function(data, time, cluster, strata,
                                cluster_across_time) {
  bootstrap_strata <- if (cluster_across_time) strata else unique(c(time, strata))
  stratum_rows <- .split.bootstrap.rows(data, bootstrap_strata)

  sampled_rows <- unlist(lapply(stratum_rows, function(index) {
    cluster_rows <- split(index, as.character(data[[cluster]][index]),
                          drop = TRUE)
    selected_clusters <- sample(seq_along(cluster_rows), length(cluster_rows),
                                replace = TRUE)

    unlist(lapply(selected_clusters, function(selected_cluster) {
      cluster_rows[[selected_cluster]]
    }), use.names = FALSE)
  }), use.names = FALSE)

  data[sampled_rows, , drop = FALSE]
}

#recover the omitted sum-to-zero coefficient and return every level of one grouping variable

.extract.group.effects <- function(fit, data, group, group_label) {
  group_levels <- levels(data[[group]])
  coef_names <- paste0(group, seq_len(length(group_levels) - 1))
  coefs <- stats::coef(fit)[coef_names]
  coefs[is.na(coefs)] <- 0

  tibble::tibble(group = group_label,
                 level = group_levels,
                 value = c(unname(coefs), -sum(coefs)))
}

#center numeric unit-level predictors within one period, averaging over units so that each unit counts once, and optionally divide by their standard deviation across units

.center.predictors <- function(period_data, predictors, standardize) {
  for (predictor in predictors[vapply(period_data[predictors], is.numeric,
                                      logical(1))]) {
    unit_values <- tapply(period_data[[predictor]], period_data$.unit, mean)
    unit_values <- unit_values[!is.na(unit_values)]
    period_data[[predictor]] <- period_data[[predictor]] - mean(unit_values)

    #a predictor that does not vary across units in this period is left at zero rather than divided by zero
    unit_sd <- stats::sd(unit_values)

    if (standardize && is.finite(unit_sd) && unit_sd > 0) {
      period_data[[predictor]] <- period_data[[predictor]]/unit_sd
    }
  }

  period_data
}

#estimate period-specific fixed effects, demographic effects, and residual unit effects for one outcome

.estimate.period <- function(data, period, groups, group_labels, predictors,
                             predictor_labels, standardize, weighted) {
  period_data <- dplyr::filter(data, .data$.period_id == period)

  #per-period centering keeps national movement in a time-varying predictor out of the period intercept
  period_data <- .center.predictors(period_data, predictors, standardize)

  #categorical predictors and groups use sum-to-zero contrasts over the levels observed in this period so the intercept averages across categories
  categorical <- predictors[!vapply(period_data[predictors], is.numeric,
                                    logical(1))]
  period_data[c(groups, categorical)] <- lapply(period_data[c(groups, categorical)],
                                                function(x) {
    factor(droplevels(x), ordered = FALSE)
  })

  #a categorical term with only one observed level carries no information in this period and is omitted from its regression
  observed <- vapply(period_data[c(groups, categorical)], nlevels, integer(1)) > 1
  dropped <- c(groups, categorical)[!observed]
  groups_fit <- setdiff(groups, dropped)
  categorical_fit <- setdiff(categorical, dropped)

  model_terms <- c(setdiff(predictors, dropped), groups_fit)
  model_formula <- stats::reformulate(if (length(model_terms) > 0) model_terms else "1",
                                      response = ".outcome")

  contrasts <- stats::setNames(lapply(c(groups_fit, categorical_fit), function(term) {
    stats::contr.sum(nlevels(period_data[[term]]))
  }), c(groups_fit, categorical_fit))

  fit_args <- list(formula = model_formula,
                   data = period_data,
                   family = if (weighted) stats::quasibinomial() else stats::binomial())

  if (length(contrasts) > 0) {
    fit_args$contrasts <- contrasts
  }

  if (weighted) {
    fit_args$weights <- period_data$.weight
  }

  fit <- do.call(stats::glm, fit_args)
  #bound fitted probabilities away from 0 and 1 so their logits and sampling variances stay finite
  period_data$.fit_prob <- pmin(pmax(stats::predict(fit, type = "response"), 1e-10),
                                1 - 1e-10)

  #compare observed and fitted unit means on the logit scale to isolate residual unit differences 
  #observed proportion uses a continuity correction on the effective sample size, so unit-periods with all zeros or all ones keep finite residuals without arbitrary truncation 

  unit_effects <- dplyr::group_by(period_data, .data$.unit) |>
    dplyr::summarise(n = dplyr::n(),
                     n_eff = sum(.data$.weight)^2/sum(.data$.weight^2),
                     support = .weighted.mean(.data$.outcome, .data$.weight),
                     fit_support = .weighted.mean(.data$.fit_prob, .data$.weight),
                     fit_var = sum(.data$.weight^2*.data$.fit_prob*(1 - .data$.fit_prob))/
                       sum(.data$.weight)^2,
                     .groups = "drop") |>
    dplyr::mutate(state_effect = stats::qlogis((.data$support*.data$n_eff + 0.5)/
                                                 (.data$n_eff + 1)) -
                    stats::qlogis(.data$fit_support),
                  state_effect = .data$state_effect - mean(.data$state_effect),
                  #delta-method sampling variance of the residual (incorporates heterogeneity within unit-period)
                  noise_var = .data$fit_var/(.data$fit_support*(1 - .data$fit_support))^2,
                  period = period,
                  .before = 1)

  #extract sum-to-zero effects for the levels observed in this period; unobserved levels contribute no effect, so their transitions into and out of this period are skipped

  group_effects <- if (length(groups_fit) == 0) {
    tibble::tibble(period = integer(), group = character(), level = character(),
                   value = numeric())
  } else {
    purrr::map2_dfr(groups_fit, group_labels[match(groups_fit, groups)],
                    function(group, group_label) {
      .extract.group.effects(fit, period_data, group, group_label)
    }) |>
      dplyr::mutate(period = period, .before = 1)
  }

  #extract predictor coefficients - must be in form "predictor:level" for a categorical slope or column name for a numeric slope
  numeric_fit <- setdiff(predictors, categorical)

  predictor_effects <- dplyr::bind_rows(
    tibble::tibble(entry = predictor_labels[match(numeric_fit, predictors)],
                   value = unname(stats::coef(fit)[numeric_fit])),
    purrr::map_dfr(categorical_fit, function(predictor) {
      effects <- .extract.group.effects(fit, period_data, predictor,
                                        predictor_labels[match(predictor, predictors)])
      tibble::tibble(entry = paste0(effects$group, ":", effects$level),
                     value = effects$value)
    })) |>
    dplyr::mutate(period = period, .before = 1)

  list(period_effects = tibble::tibble(period = period,
                                       beta_0 = unname(stats::coef(fit)[[1]])),
       unit_effects = unit_effects,
       group_effects = group_effects,
       predictor_effects = predictor_effects)
}

#estimate temporal persistence, unit temporal variation, and stable unit heterogeneity jointly via MLE
#each unit's residual series is the sum of a stable effect (variance sigma^2), a stationary AR(1) deviation (variance nu^2, persistence rho), and sampling error with the known variance of each unit-period
#sample cross-sections independently so sampling error adds only to each residual's own variance and not to covariances between periods; separating it keeps small unit-period samples from inflating unit variation and attenuating persistence

.estimate.unit.dynamics <- function(unit_effects) {
  failed <- list(rho = NA_real_, nu_unit = NA_real_, sigma_unit = NA_real_)
  #a period with a single observed unit has a residual of exactly zero after centering, so it carries no information about unit differences
  usable <- dplyr::filter(unit_effects, is.finite(.data$state_effect),
                          is.finite(.data$noise_var)) |>
    dplyr::group_by(.data$period) |>
    dplyr::filter(dplyr::n() > 1) |>
    dplyr::ungroup() |>
    dplyr::arrange(.data$.unit, .data$period)

  #persistence is identified only through units observed in adjacent periods
  adjacent <- dplyr::group_by(usable, .data$.unit) |>
    dplyr::summarise(any_adjacent = any(diff(.data$period) == 1), .groups = "drop")

  if (!any(adjacent$any_adjacent)) {
    return(failed)
  }

  #compute each unit's residuals, sampling variances, and period distances once
  units <- lapply(split(usable, droplevels(usable$.unit)), function(u) {
    list(effect = u$state_effect, noise = u$noise_var,
         distance = abs(outer(u$period, u$period, "-")))
  })

  #parameters are optimized on unconstrained scales
  negative_loglik <- function(theta) {
    sigma2 <- exp(theta[[1]])
    nu2 <- exp(theta[[2]])
    rho <- 0.99*tanh(theta[[3]])
    total <- 0

    for (u in units) {
      covariance <- sigma2 + nu2*rho^u$distance
      diag(covariance) <- diag(covariance) + u$noise
      root <- tryCatch(chol(covariance), error = function(e) NULL)

      if (is.null(root)) {
        return(1e10)
      }

      z <- backsolve(root, u$effect, transpose = TRUE)
      total <- total + sum(log(diag(root))) + 0.5*sum(z^2)
    }

    total
  }

  #start from the residual variance net of sampling error, split evenly between the two components, at a moderate and a high persistence
  signal <- max(mean(usable$state_effect^2) - mean(usable$noise_var), 1e-4)
  starts <- list(c(log(signal/2), log(signal/2), atanh(0.5/0.99)),
                 c(log(signal/2), log(signal/2), atanh(0.85/0.99)))
  fits <- lapply(starts, function(start) {
    #a tight relative tolerance helps with reproducibility
    tryCatch(stats::optim(start, negative_loglik, method = "BFGS",
                          control = list(maxit = 1000, reltol = 1e-12)),
             error = function(e) NULL)
  })
  fits <- Filter(function(f) !is.null(f) && is.finite(f$value) && f$value < 1e10, fits)

  if (length(fits) == 0) {
    return(failed)
  }

  theta <- unname(fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]$par)

  list(rho = 0.99*tanh(theta[[3]]),
       nu_unit = sqrt(exp(theta[[2]])),
       sigma_unit = sqrt(exp(theta[[1]])))
}

#convert AR(1) innovations to the stationary standard deviation used in the simulation DGP

.stationary.sd <- function(current, lagged, rho) {
  valid <- is.finite(current) & is.finite(lagged)
  innovations <- current[valid] - rho*lagged[valid]

  if (length(innovations) < 2 || !is.finite(rho) || abs(rho) >= 1) {
    return(NA_real_)
  }

  stats::sd(innovations)/sqrt(1 - rho^2)
}

#estimate a component's own persistence as the no-intercept AR(1) slope of its mean-centered series

.estimate.persistence <- function(current, lagged) {
  valid <- is.finite(current) & is.finite(lagged)
  denominator <- sum(lagged[valid]^2)

  if (!any(valid) || denominator == 0) {
    return(NA_real_)
  }

  rho <- sum(current[valid]*lagged[valid])/denominator

  pmin(pmax(rho, -0.99), 0.99)
}

#assemble all intermediate series required to calculate the diagnostic parameters for one outcome

.estimate.outcome <- function(data, outcome, time, unit, groups, predictors,
                              standardize, weight) {
  required <- unique(c(outcome, time, unit, groups, predictors, weight))

  outcome_data <- data[, required, drop = FALSE]
  names(outcome_data)[match(outcome, names(outcome_data))] <- ".outcome"
  names(outcome_data)[match(time, names(outcome_data))] <- ".time"
  names(outcome_data)[match(unit, names(outcome_data))] <- ".unit"

  group_names <- if (length(groups) == 0) character() else
    paste0(".group_", seq_along(groups))
  predictor_names <- if (length(predictors) == 0) character() else
    paste0(".predictor_", seq_along(predictors))

  names(outcome_data)[match(groups, names(outcome_data))] <- group_names
  names(outcome_data)[match(predictors, names(outcome_data))] <- predictor_names

  if (is.null(weight)) {
    outcome_data$.weight <- 1
  } else {
    names(outcome_data)[match(weight, names(outcome_data))] <- ".weight"
  }

  outcome_data <- tidyr::drop_na(outcome_data) |>
    dplyr::filter(is.finite(.data$.weight), .data$.weight > 0)

  if (nrow(outcome_data) == 0) {
    stop("Outcome `", outcome, "` has no complete observations.", call. = FALSE)
  }

  if (!all(outcome_data$.outcome %in% c(0, 1))) {
    stop("Outcome `", outcome, "` must contain only zero, one, or missing values.", call. = FALSE)
  }

  period_values <- sort(unique(outcome_data$.time))
  outcome_data$.period_id <- match(outcome_data$.time, period_values)
  outcome_data$.unit <- factor(outcome_data$.unit)
  outcome_data[group_names] <- lapply(outcome_data[group_names], factor)

  categorical_predictors <- predictor_names[!vapply(outcome_data[predictor_names],
                                                    is.numeric, logical(1))]
  outcome_data[categorical_predictors] <- lapply(outcome_data[categorical_predictors],
                                                 factor)

  #share factor levels across periods so each level's effects can be linked over time

  #list every coefficient in predictor and level order, so output and bootstrap columns are the same
  predictor_entries <- dplyr::bind_rows(
    tibble::tibble(entry = character(), predictor = character(),
                   categorical = logical()),
    lapply(seq_along(predictors), function(k) {
      values <- outcome_data[[predictor_names[[k]]]]

      if (is.numeric(values)) {
        return(tibble::tibble(entry = predictors[[k]], predictor = predictors[[k]],
                              categorical = FALSE))
      }

      tibble::tibble(entry = paste0(predictors[[k]], ":", levels(values)),
                     predictor = predictors[[k]], categorical = TRUE)
    })
  )

  period_fits <- lapply(seq_along(period_values), function(period) {
    .estimate.period(outcome_data, period, group_names, groups, predictor_names,
                     predictors, standardize, !is.null(weight))
  })

  period_effects <- purrr::map_dfr(period_fits, "period_effects")
  unit_effects <- purrr::map_dfr(period_fits, "unit_effects")
  group_effects <- purrr::map_dfr(period_fits, "group_effects")
  predictor_effects <- purrr::map_dfr(period_fits, "predictor_effects")
  #unit-dynamics persistence is used for every temporal component
  unit_dynamics <- .estimate.unit.dynamics(unit_effects)

  list(outcome = outcome,
       data = outcome_data,
       period_values = period_values,
       period_effects = period_effects,
       unit_effects = unit_effects,
       group_effects = group_effects,
       predictor_entries = predictor_entries,
       predictor_effects = predictor_effects,
       rho = unit_dynamics$rho,
       unit_dynamics = unit_dynamics)
}

#calculate one parameter vector after a common reference persistence has been selected

.summarise.outcome <- function(estimate) {
  #center the period intercepts at their mean so the overall outcome level is not mistaken for persistence
  period_effects <- dplyr::arrange(estimate$period_effects, .data$period) |>
    dplyr::mutate(beta_0 = .data$beta_0 - mean(.data$beta_0),
                  period_lag = dplyr::lag(.data$period),
                  beta_0_lag = dplyr::lag(.data$beta_0)) |>
    dplyr::filter(.data$period - .data$period_lag == 1)

  unit_effects <- dplyr::arrange(estimate$unit_effects, .data$.unit, .data$period) |>
    dplyr::group_by(.data$.unit) |>
    dplyr::mutate(period_lag = dplyr::lag(.data$period),
                  state_effect_lag = dplyr::lag(.data$state_effect)) |>
    dplyr::ungroup()

  unit_transitions <- dplyr::filter(unit_effects,
                                    .data$period - .data$period_lag == 1)

  group_effects <- if (nrow(estimate$group_effects) == 0) {
    tibble::tibble(dynamic_effect = numeric(), dynamic_effect_lag = numeric())
  } else {
    dplyr::arrange(estimate$group_effects, .data$group, .data$level,
                   .data$period) |>
      dplyr::group_by(.data$group, .data$level) |>
      dplyr::mutate(stable_effect = mean(.data$value),
                    dynamic_effect = .data$value - .data$stable_effect,
                    period_lag = dplyr::lag(.data$period),
                    dynamic_effect_lag = dplyr::lag(.data$dynamic_effect)) |>
      dplyr::ungroup() |>
      dplyr::filter(.data$period - .data$period_lag == 1)
  }

  #stable unit heterogeneity and unit temporal variation come from joint likelihood fit
  sigma_unit <- estimate$unit_dynamics$sigma_unit
  nu_unit <- estimate$unit_dynamics$nu_unit

  #use innovation moments to recover the prevalence of shocks and heterogeneity in unit volatility

  innovation_scale <- dplyr::mutate(unit_transitions,
                                    innovation = .data$state_effect -
                                      estimate$rho*.data$state_effect_lag) |>
    dplyr::group_by(.data$.unit) |>
    dplyr::summarise(n_change = sum(is.finite(.data$innovation)),
                     innov_m2 = mean(.data$innovation^2, na.rm = TRUE),
                     innov_m4 = mean(.data$innovation^4, na.rm = TRUE),
                     innov_m2_sq = (sum(.data$innovation^2, na.rm = TRUE)^2 -
                                      sum(.data$innovation^4, na.rm = TRUE))/
                       (.data$n_change*(.data$n_change - 1)),
                     .groups = "drop") |>
    dplyr::filter(.data$n_change >= 2, is.finite(.data$innov_m2),
                  is.finite(.data$innov_m4), is.finite(.data$innov_m2_sq),
                  .data$innov_m2 > 0)

  if (nrow(innovation_scale) == 0 || mean(innovation_scale$innov_m2) == 0) {
    cv_h <- NA_real_
    p <- NA_real_
  } else {
    h2_cv2 <- pmax(0, mean(innovation_scale$innov_m2_sq)/
                     mean(innovation_scale$innov_m2)^2 - 1)
    cv_h <- sqrt(exp(log1p(h2_cv2)/4) - 1)
    innov_kurt <- mean(innovation_scale$innov_m4)/mean(innovation_scale$innov_m2)^2
    scale_kurt <- mean(innovation_scale$innov_m2_sq)/mean(innovation_scale$innov_m2)^2
    p <- pmin(1, pmax(0, 3*scale_kurt/innov_kurt))
  }

  #national and group scales each use their own persistence, pooled across group levels for the group component
  rho_beta <- .estimate.persistence(period_effects$beta_0,
                                    period_effects$beta_0_lag)
  rho_group <- .estimate.persistence(group_effects$dynamic_effect,
                                     group_effects$dynamic_effect_lag)
  nu_beta <- .stationary.sd(period_effects$beta_0, period_effects$beta_0_lag,
                            rho_beta)
  nu_group <- .stationary.sd(group_effects$dynamic_effect,
                             group_effects$dynamic_effect_lag, rho_group)

  #average each predictor coefficient over the periods in which it is defined, then measure its movement around that average with one persistence pooled across all coefficients
  entries <- estimate$predictor_entries
  gamma <- stats::setNames(rep(NA_real_, NROW(entries)), entries$entry)
  nu_gamma <- gamma
  rho_gamma <- NA_real_

  if (NROW(entries) > 0) {
    predictor_effects <- dplyr::filter(estimate$predictor_effects,
                                       is.finite(.data$value)) |>
      dplyr::arrange(.data$entry, .data$period) |>
      dplyr::group_by(.data$entry) |>
      dplyr::mutate(stable_effect = mean(.data$value),
                    dynamic_effect = .data$value - .data$stable_effect,
                    period_lag = dplyr::lag(.data$period),
                    dynamic_effect_lag = dplyr::lag(.data$dynamic_effect)) |>
      dplyr::ungroup()

    predictor_transitions <- dplyr::filter(predictor_effects,
                                           .data$period - .data$period_lag == 1)
    rho_gamma <- .estimate.persistence(predictor_transitions$dynamic_effect,
                                       predictor_transitions$dynamic_effect_lag)

    for (entry in intersect(entries$entry, predictor_effects$entry)) {
      entry_effects <- dplyr::filter(predictor_effects, .data$entry == !!entry)
      transitions <- dplyr::filter(entry_effects,
                                   .data$period - .data$period_lag == 1)
      gamma[[entry]] <- entry_effects$stable_effect[[1]]
      nu_gamma[[entry]] <- .stationary.sd(transitions$dynamic_effect,
                                          transitions$dynamic_effect_lag,
                                          rho_gamma)
    }

    #re-center averaged level effects to maintain sum-to-zero constraint
    for (predictor in unique(entries$predictor[entries$categorical])) {
      levels <- entries$entry[entries$predictor == predictor]
      levels <- levels[is.finite(gamma[levels])]
      gamma[levels] <- gamma[levels] - mean(gamma[levels])
    }
  }

  tibble::tibble(first_period = estimate$period_values[[1]],
                 last_period = estimate$period_values[[length(estimate$period_values)]],
                 T = length(estimate$period_values),
                 num_units = dplyr::n_distinct(estimate$data$.unit),
                 pi_bar = .weighted.mean(estimate$data$.outcome,
                                         estimate$data$.weight),
                 rho = estimate$rho,
                 rho_beta = rho_beta,
                 rho_group = rho_group,
                 rho_gamma = rho_gamma,
                 nu_beta = nu_beta,
                 nu_unit = nu_unit,
                 nu_group = nu_group,
                 lambda = nu_beta^2/(nu_beta^2 + nu_unit^2),
                 sigma_unit = sigma_unit,
                 p = p,
                 cv_h = cv_h,
                 gamma = list(gamma),
                 nu_gamma = list(nu_gamma))
}

#identify the published Harvard Dataverse deposit used by both benchmark functions

.dv_doi <- "doi:10.7910/DVN/YXCMCN"
.dv_version <- ":latest-published"
.dv_server <- "https://dataverse.harvard.edu"

#retrieve the file IDs and checksums attached to one published Dataverse version

.dv.meta <- function() {
  if (grepl("XXXXXX$", .dv_doi)) {
    stop("The diagnoseTS Dataverse DOI has not yet been configured in the package.",
         call. = FALSE)
  }

  endpoint <- paste0(.dv_server, "/api/datasets/:persistentId/versions/",
                     .dv_version, "?persistentId=",
                     utils::URLencode(.dv_doi, reserved = TRUE))

  temp <- tempfile(fileext = ".json")
  on.exit(unlink(temp), add = TRUE)
  status <- utils::download.file(endpoint, temp, mode = "wb", quiet = TRUE)

  if (!identical(status, 0L)) {
    stop("Dataverse metadata could not be downloaded.", call. = FALSE)
  }

  response <- jsonlite::fromJSON(temp, simplifyVector = FALSE)

  if (!identical(response$status, "OK") || is.null(response$data$files)) {
    message <- if (!is.null(response$message)) response$message else
      "Dataverse returned no file metadata."
    stop(message, call. = FALSE)
  }

  files <- response$data$files

  tibble::tibble(
    filename = vapply(files, function(file) file$dataFile$filename, character(1)),
    file_id = vapply(files, function(file) as.integer(file$dataFile$id), integer(1)),
    bytes = vapply(files, function(file) as.numeric(file$dataFile$filesize), numeric(1)),
    checksum_type = vapply(files, function(file) {
      if (is.null(file$dataFile$checksum$type)) NA_character_ else
        file$dataFile$checksum$type
    }, character(1)),
    checksum = vapply(files, function(file) {
      if (is.null(file$dataFile$checksum$value)) NA_character_ else
        file$dataFile$checksum$value
    }, character(1))
  )
}

#download exact named files atomically and reuse verified copies in the user cache

.dv.files <- function(filenames, cache_dir, refresh) {
  meta <- .dv.meta()
  missing <- setdiff(filenames, meta$filename)

  if (length(missing) > 0) {
    stop("Files not found in the published Dataverse deposit: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  meta <- meta[match(filenames, meta$filename), ]
  cache_id <- paste0(gsub("[^A-Za-z0-9]+", "_", .dv_doi), "_",
                     gsub("[^A-Za-z0-9]+", "_", .dv_version))
  cache <- file.path(cache_dir, cache_id)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)

  paths <- vapply(seq_len(nrow(meta)), function(i) {
    path <- file.path(cache, meta$filename[[i]])
    md5 <- identical(toupper(meta$checksum_type[[i]]), "MD5")
    valid <- file.exists(path) && file.info(path)$size == meta$bytes[[i]]

    if (valid && md5) {
      valid <- identical(tolower(unname(tools::md5sum(path))),
                         tolower(meta$checksum[[i]]))
    }

    if (refresh || !valid) {
      temp <- paste0(path, ".", Sys.getpid(), ".tmp")
      on.exit(unlink(temp), add = TRUE)
      endpoint <- paste0(.dv_server,
                         "/api/access/datafile/", meta$file_id[[i]])
      message("Downloading ", meta$filename[[i]], "...")
      status <- utils::download.file(endpoint, temp, mode = "wb", quiet = FALSE)
      if (!identical(status, 0L) || file.info(temp)$size != meta$bytes[[i]]) {
        stop("Download failed validation for ", meta$filename[[i]], ".",
             call. = FALSE)
      }
      if (md5 && !identical(tolower(unname(tools::md5sum(temp))),
                            tolower(meta$checksum[[i]]))) {
        stop("Checksum validation failed for ", meta$filename[[i]], ".",
             call. = FALSE)
      }
      if (file.exists(path)) unlink(path)
      if (!file.rename(temp, path)) {
        stop("The validated download could not be moved into the cache.",
             call. = FALSE)
      }
    }
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }, character(1))

  stats::setNames(paths, filenames)
}

#validate the public names accepted by the simulation downloader

.sim.types <- function() {
  c("temporal_persistence", "aggregate_variance_share", "unit_volatility",
    "abruptness", "outcome_prevalence", "unit_heterogeneity",
    "volatility_heterogeneity", "time_series_length", "sample_size")
}

#construct one analysis-ready simulation point while retaining its truth and latent parameters

.sim.point <- function(condition, design) {
  simulation <- design$simulation[[1]]

  T <- if (simulation == "time_series_length") {
    as.integer(design$value[[1]])
  } else {
    condition$pop_truth$period |> max()
  }

  if (simulation == "sample_size") {
    ratio <- design$value[[1]]
    keep <- abs(condition$target_sample$n_ratio - ratio) <=
      sqrt(.Machine$double.eps)*pmax(1, abs(ratio))
    sample <- dplyr::bind_rows(
      dplyr::select(condition$target_sample[keep, ], -"n_ratio"),
      dplyr::filter(condition$sample, .data$period > 1, .data$period <= T)
    )
  } else {
    sample <- dplyr::filter(condition$sample, .data$period <= T)
  }
  list(sample = sample,
       pop_truth = dplyr::filter(condition$pop_truth, .data$period <= T),
       latent_par = dplyr::filter(condition$latent_par,
                                  is.na(.data$period) | .data$period <= T),
       design = design)
}

#validate the nine public simulation features, the group temporal scale, and the additional replication settings

.check.sim.parameters <- function(nu_unit, rho, rho_beta, rho_group,
                                  rho_gamma, p, lambda, pi_bar,
                                  sigma_unit, cv_h, nu_group, T, sample_sizes,
                                  replicates, seed) {
  scalar <- list(nu_unit = nu_unit, rho = rho, rho_beta = rho_beta,
                 rho_group = rho_group, rho_gamma = rho_gamma, p = p,
                 lambda = lambda, pi_bar = pi_bar, sigma_unit = sigma_unit,
                 cv_h = cv_h, nu_group = nu_group, T = T,
                 replicates = replicates)

  invalid <- vapply(scalar, function(x) {
    !is.numeric(x) || length(x) != 1 || !is.finite(x)
  }, logical(1))

  if (any(invalid)) {
    stop("Simulation parameters must be finite scalars. Invalid parameters: ",
         paste(names(scalar)[invalid], collapse = ", "), ".", call. = FALSE)
  }

  if (nu_unit < 0 || sigma_unit < 0 || cv_h < 0 || nu_group < 0) {
    stop("nu_unit, sigma_unit, cv_h, and nu_group must be nonnegative.",
         call. = FALSE)
  }

  persistence <- c(rho = rho, rho_beta = rho_beta, rho_group = rho_group,
                   rho_gamma = rho_gamma)
  outside <- persistence <= -1 | persistence >= 1

  if (any(outside)) {
    stop(paste(names(persistence)[outside], collapse = ", "),
         " must be between -1 and 1.", call. = FALSE)
  }

  if (p <= 0 || p > 1) {
    stop("p must be between 0 and 1.", call. = FALSE)
  }

  if (lambda < 0 || lambda > 1) {
    stop("lambda must be between 0 and 1.", call. = FALSE)
  }

  if (pi_bar <= 0 || pi_bar >= 1) {
    stop("pi_bar must be strictly between 0 and 1.", call. = FALSE)
  }

  if (T < 2 || T != as.integer(T)) {
    stop("T must be an integer of at least 2.", call. = FALSE)
  }

  if (!is.numeric(sample_sizes) || length(sample_sizes) == 0 ||
      any(!is.finite(sample_sizes)) || any(sample_sizes <= 0) ||
      any(sample_sizes != as.integer(sample_sizes))) {
    stop("sample_sizes must contain positive integers.", call. = FALSE)
  }

  if (replicates < 1 || replicates != as.integer(replicates)) {
    stop("replicates must be a positive integer.", call. = FALSE)
  }

  .check.seed(seed)
}

#recover aggregate and unit temporal scales while respecting their variance-share identity

.sim.temporal.scale <- function(nu_unit, lambda, nu_unit_set, lambda_set) {
  base_unit <- 0.2
  base_beta <- 0.2
  base_total <- sqrt(base_unit^2 + base_beta^2)

  if (lambda_set && !nu_unit_set) {
    return(list(nu_unit = base_total*sqrt(1 - lambda),
                nu_beta = base_total*sqrt(lambda)))
  }

  if (lambda == 1) {
    if (nu_unit > sqrt(.Machine$double.eps)) {
      stop("lambda = 1 requires nu_unit = 0 because all temporal variance is aggregate.",
           call. = FALSE)
    }
    return(list(nu_unit = 0, nu_beta = base_total))
  }

  if (nu_unit == 0 && lambda > 0) {
    stop("nu_unit = 0 is compatible only with lambda = 0 or lambda = 1. Supply a (strictly) positive nu_unit or change lambda.",
         call. = FALSE)
  }

  list(nu_unit = nu_unit,
       nu_beta = if (lambda == 0) 0 else
         nu_unit*sqrt(lambda/(1 - lambda)))
}

#standardize either a Census-derived or manually supplied population into simulation cells

.sim.population <- function(population, groups, unit, population_count,
                            predictor, ipums, ipums_api_key, cache_dir, refresh) {
  if (!is.character(groups) || anyNA(groups) || anyDuplicated(groups)) {
    stop("groups must be a character vector of unique column names.",
         call. = FALSE)
  }

  if (!is.null(predictor) && (!is.character(predictor) || length(predictor) == 0 ||
                              anyNA(predictor) || any(predictor == "") ||
                              anyDuplicated(predictor))) {
    stop("predictor must be NULL or a character vector of unique column names.",
         call. = FALSE)
  }

  if (is.null(population)) {
    #the Census-derived frame carries only the standardized presidential-vote predictor
    if (!is.null(predictor) && !identical(predictor, "pres")) {
      stop("The Census-derived population contains only the `pres` predictor. Supply a manual population to use other predictors.",
           call. = FALSE)
    }

    return(buildPoststrat(ipums, benchmark = "simulation",
                          groups = groups,
                          cache_dir = cache_dir,
                          ipums_api_key = ipums_api_key,
                          refresh = refresh))
  }

  if (!is.data.frame(population)) {
    stop("population must be a data frame or NULL.", call. = FALSE)
  }

  string_args <- list(unit = unit, population_count = population_count)

  invalid <- vapply(string_args, function(x) {
    !is.character(x) || length(x) != 1 || is.na(x) || x == ""
  }, logical(1))

  if (any(invalid)) {
    stop("unit and population_count must each name one column.",
         call. = FALSE)
  }

  required <- c(unit, population_count, groups)
  missing <- setdiff(required, names(population))

  if (length(missing) > 0) {
    stop("population is missing required columns: ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  }

  missing_predictors <- setdiff(predictor, names(population))

  if (length(missing_predictors) > 0) {
    stop("Predictor columns absent from population: ",
         paste(missing_predictors, collapse = ", "),
         ". Correct their names or set predictor = NULL to use presidential vote for U.S. states and zero otherwise.",
         call. = FALSE)
  }

  predictors <- if (is.null(predictor)) "pres" else predictor
  out <- dplyr::select(tibble::as_tibble(population),
                       dplyr::all_of(unique(c(required, predictor))))

  names(out)[match(unit, names(out))] <- "unit"
  names(out)[match(population_count, names(out))] <- "count"

  #the presidential-vote predictor is keyed by U.S. state abbreviation
  if (is.null(predictor)) {
    out <- dplyr::mutate(out, unit = as.character(.data$unit)) |>
      dplyr::left_join(.sim.pres(), by = c(unit = "state")) |>
      dplyr::mutate(pres = tidyr::replace_na(.data$pres, 0))
  }

  #predictor names must not collide with the design columns created for every simulated cell
  reserved <- c("cell_id", "unit", "period", "count", "within_unit_weight",
                "overall_weight", "Y", "Y_failure", "Y_total", "cond_id",
                "samp_id", groups)

  if (anyDuplicated(c("unit", "count", groups)) ||
      any(predictors %in% reserved)) {
    stop("unit, population_count, predictor, and groups must identify different columns, and predictors cannot be named ",
         paste(setdiff(reserved, groups), collapse = ", "), ".",
         call. = FALSE)
  }

  #numeric predictors stay numeric; any other predictor is treated as categorical
  out <- dplyr::mutate(out,
                       unit = as.character(.data$unit),
                       count = as.numeric(.data$count),
                       dplyr::across(dplyr::all_of(groups), as.character),
                       dplyr::across(dplyr::all_of(predictors), function(x) {
                         if (is.numeric(x)) as.numeric(x) else as.character(x)
                       }))

  numeric_predictors <- predictors[vapply(out[predictors], is.numeric,
                                          logical(1))]

  if (nrow(out) == 0 || anyNA(out[c("unit", "count", predictors, groups)]) ||
      any(!is.finite(out$count)) || any(out$count <= 0) ||
      any(!vapply(out[numeric_predictors], function(x) all(is.finite(x)),
                  logical(1)))) {
    stop("population must contain complete units and group cells, positive finite population counts, and complete, finite predictor values.",
         call. = FALSE)
  }

  if (dplyr::n_distinct(out$unit) < 2) {
    stop("population must contain at least two units.",
         call. = FALSE)
  }

  varying <- predictors[vapply(predictors, function(predictor_name) {
    any(tapply(out[[predictor_name]], out$unit, dplyr::n_distinct) != 1)
  }, logical(1))]

  if (length(varying) > 0) {
    stop("Unit-level predictors must have exactly one value within every unit: ",
         paste(varying, collapse = ", "), ".", call. = FALSE)
  }

  out |>
    dplyr::group_by(.data$unit,
                    dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(predictors), dplyr::first),
                     count = sum(.data$count), .groups = "drop") |>
    dplyr::arrange(.data$unit,
                   dplyr::across(dplyr::all_of(groups))) |>
    dplyr::group_by(.data$unit) |>
    dplyr::mutate(within_unit_weight = .data$count/sum(.data$count)) |>
    dplyr::ungroup() |>
    dplyr::mutate(overall_weight = .data$count/sum(.data$count),
                  cell_id = dplyr::row_number()) |>
    dplyr::select(dplyr::all_of(c("cell_id", "unit", groups, predictors,
                                  "count", "within_unit_weight",
                                  "overall_weight")))
}

#match the supplied predictor coefficients and their temporal scales to the predictors in the population, using the entry names that diagnoseTS() returns

.sim.coefficients <- function(gamma, nu_gamma, poststrat, predictors) {
  entries <- dplyr::bind_rows(lapply(predictors, function(predictor_name) {
    values <- poststrat[[predictor_name]]

    if (is.numeric(values)) {
      return(tibble::tibble(entry = predictor_name, predictor = predictor_name,
                            level = NA_character_))
    }

    levels <- sort(unique(values))
    tibble::tibble(entry = paste0(predictor_name, ":", levels),
                   predictor = predictor_name, level = levels)
  }))

  #an unnamed single value is accepted only when it can refer to exactly one numeric predictor
  match_values <- function(x, name, nonnegative) {
    if (!is.numeric(x) || length(x) == 0 || any(!is.finite(x)) ||
        (nonnegative && any(x < 0))) {
      stop("`", name, "` must contain finite", if (nonnegative) " nonnegative",
           " numbers.", call. = FALSE)
    }

    if (is.null(names(x))) {
      if (length(x) == 1 && (nonnegative || nrow(entries) == 1 &&
                             is.na(entries$level[[1]]))) {
        return(rep(unname(x), nrow(entries)))
      }

      stop("Supply `", name, "` as a named vector with one value for each of: ",
           paste(entries$entry, collapse = ", "), ".", call. = FALSE)
    }

    missing <- setdiff(entries$entry, names(x))
    unexpected <- setdiff(names(x), entries$entry)

    if (length(missing) > 0 || length(unexpected) > 0 || anyDuplicated(names(x))) {
      stop("`", name, "` must have exactly one value for each of: ",
           paste(entries$entry, collapse = ", "), ".",
           if (length(missing) > 0) paste0(" Missing: ",
                                           paste(missing, collapse = ", "), "."),
           if (length(unexpected) > 0) paste0(" Unexpected: ",
                                              paste(unexpected, collapse = ", "), "."),
           call. = FALSE)
    }

    unname(x[entries$entry])
  }

  entries$gamma <- match_values(gamma, "gamma", nonnegative = FALSE)
  entries$nu_gamma <- match_values(nu_gamma, "nu_gamma", nonnegative = TRUE)

  #categorical levels use sum-to-zero effects, as in diagnoseTS()
  level_sums <- dplyr::filter(entries, !is.na(.data$level)) |>
    dplyr::group_by(.data$predictor) |>
    dplyr::summarise(total = sum(.data$gamma), scale = sum(abs(.data$gamma)),
                     .groups = "drop") |>
    dplyr::filter(abs(.data$total) > sqrt(.Machine$double.eps)*pmax(1, .data$scale))

  if (nrow(level_sums) > 0) {
    stop("`gamma` values for the levels of each categorical predictor must sum to zero: ",
         paste(level_sums$predictor, collapse = ", "), ".", call. = FALSE)
  }

  entries
}

#center numeric unit-level predictors across units, counting each unit once, and optionally divide by their standard deviation across units

.sim.center.predictors <- function(poststrat, predictors, standardize) {
  for (predictor_name in predictors[vapply(poststrat[predictors], is.numeric,
                                           logical(1))]) {
    unit_values <- dplyr::distinct(poststrat, .data$unit,
                                   value = .data[[predictor_name]])$value
    poststrat[[predictor_name]] <- poststrat[[predictor_name]] - mean(unit_values)
    unit_sd <- stats::sd(unit_values)

    if (standardize && is.finite(unit_sd) && unit_sd > 0) {
      poststrat[[predictor_name]] <- poststrat[[predictor_name]]/unit_sd
    }
  }

  poststrat
}

#simulate the AR(1) coefficient paths for one predictor; categorical levels are re-centered to sum to zero in every period

.sim.predictor.path <- function(coefficients, T, rho) {
  path <- .sim.ar1(coefficients$entry, T, coefficients$gamma,
                   coefficients$nu_gamma, rho, "gamma")

  if (all(is.na(coefficients$level))) {
    return(path)
  }

  dplyr::group_by(path, .data$period) |>
    dplyr::mutate(value = .data$value - mean(.data$value)) |>
    dplyr::ungroup()
}

#return rounded CES-calibrated stable effects for the standard Census categories and zero for any other group level

.sim.dem.effects <- function(poststrat, groups) {
  benchmark <- tibble::tribble(
    ~parameter, ~level, ~stable_effect,
    "age", "18-29", -0.095,
    "age", "30-49", -0.007,
    "age", "50-64", 0.058,
    "age", "65+", 0.043,
    "educ", "College grad", 0.012,
    "educ", "HS or less", -0.053,
    "educ", "Post-grad", -0.005,
    "educ", "Some college", 0.064,
    "sex_race", "female_asian", -0.010,
    "sex_race", "female_black", -0.174,
    "sex_race", "female_hispanic", -0.096,
    "sex_race", "female_native", -0.045,
    "sex_race", "female_other", -0.062,
    "sex_race", "female_white", -0.017,
    "sex_race", "male_asian", 0.065,
    "sex_race", "male_black", 0.079,
    "sex_race", "male_hispanic", 0.056,
    "sex_race", "male_native", 0.292,
    "sex_race", "male_other", -0.015,
    "sex_race", "male_white", 0.044
  )

  if (length(groups) == 0) {
    return(tibble::tibble(parameter = character(), level = character(),
                          stable_effect = numeric()))
  }

  levels <- dplyr::bind_rows(lapply(groups, function(group) {
    tibble::tibble(parameter = group,
                   level = unique(poststrat[[group]]))
  }))

  weights <- dplyr::bind_rows(lapply(groups, function(group) {
    dplyr::group_by(poststrat, level = .data[[group]]) |>
      dplyr::summarise(weight = sum(.data$overall_weight), .groups = "drop") |>
      dplyr::mutate(parameter = group)
  }))

  dplyr::left_join(levels, benchmark, by = c("parameter", "level")) |>
    dplyr::mutate(stable_effect = tidyr::replace_na(.data$stable_effect, 0)) |>
    dplyr::left_join(weights, by = c("parameter", "level")) |>
    dplyr::group_by(.data$parameter) |>
    dplyr::mutate(stable_effect = .data$stable_effect -
                    stats::weighted.mean(.data$stable_effect, .data$weight)) |>
    dplyr::ungroup() |>
    dplyr::select(-"weight")
}

#simulate a stationary AR(1) path for one or more levels

.sim.ar1 <- function(levels, T, mean, sd, rho, parameter, p = 1) {
  n_levels <- length(levels)
  innov_sd <- sd*sqrt(1 - rho^2)
  values <- matrix(NA_real_, nrow = n_levels, ncol = T)
  values[, 1] <- stats::rnorm(n_levels, mean, sd)

  if (T > 1) {
    for (period in 2:T) {
      innovations <- stats::rnorm(n_levels, 0, innov_sd)*
        stats::rbinom(n_levels, 1, p)/sqrt(p)
      values[, period] <- mean + rho*(values[, period - 1] - mean) +
        innovations
    }
  }

  data.frame(level = rep(as.character(levels), T),
             period = rep(seq_len(T), each = n_levels),
             parameter = parameter,
             value = as.vector(values))
}

#construct unit-specific volatility scales with an exact finite-unit coefficient of variation

.sim.vol.mult <- function(z, cv_h) {
  if (cv_h == 0) {
    return(rep(1, length(z)))
  }

  difference <- function(kappa) {
    scaled <- kappa*z
    scaled <- scaled - max(scaled)
    multiplier <- exp(scaled)
    sqrt(mean((multiplier - mean(multiplier))^2))/mean(multiplier) - cv_h
  }

  upper <- 1

  while (difference(upper) < 0 && upper < 1024) {
    upper <- upper*2
  }

  kappa <- stats::uniroot(difference, interval = c(0, upper),
                          tol = 1e-12)$root
  multiplier <- exp(kappa*z - max(kappa*z))
  multiplier/sqrt(mean(multiplier^2))
}

#population-weight center a group path in every period

.center.sim.path <- function(path, poststrat, group) {
  weights <- dplyr::group_by(poststrat, level = .data[[group]]) |>
    dplyr::summarise(weight = sum(.data$overall_weight), .groups = "drop")

  dplyr::left_join(path, weights, by = "level") |>
    dplyr::group_by(.data$period) |>
    dplyr::mutate(value = .data$value -
                    stats::weighted.mean(.data$value, .data$weight)) |>
    dplyr::ungroup() |>
    dplyr::select(-"weight")
}

#generate one latent population and repeated exact-size grouped-binomial samples

.generate.simulation <- function(parameters, poststrat, groups) {
  T <- parameters$T
  units <- unique(poststrat$unit)
  unit_z <- as.numeric(scale(stats::rnorm(length(units))))
  volatility_z <- as.numeric(scale(stats::rnorm(length(units))))
  unit_multiplier <- .sim.vol.mult(volatility_z, parameters$cv_h)
  unit_sd <- parameters$nu_unit*unit_multiplier

  stable_unit <- tibble::tibble(level = units, period = NA_integer_,
                                parameter = "unit",
                                value = parameters$sigma_unit*unit_z,
                                component = "stable")

  unit_scale <- tibble::tibble(level = units, period = NA_integer_,
                               parameter = "unit_volatility",
                               value = unit_multiplier,
                               component = "scale")

  beta_path <- .sim.ar1("beta_0", T, parameters$beta_0,
                        parameters$nu_beta, parameters$rho_beta, "beta_0")

  #the first predictor's coefficient path is drawn where the single presidential-vote path has always been drawn, so the default design reproduces earlier output for a given seed
  coefficients <- parameters$coefficients
  predictors <- unique(coefficients$predictor)
  predictor_paths <- list()
  predictor_paths[[predictors[[1]]]] <- .sim.predictor.path(
    dplyr::filter(coefficients, .data$predictor == predictors[[1]]),
    T, parameters$rho_gamma)

  unit_path <- .sim.ar1(units, T, 0, unit_sd, parameters$rho,
                        "unit", parameters$p) |>
    dplyr::group_by(.data$period) |>
    dplyr::mutate(value = .data$value - mean(.data$value)) |>
    dplyr::ungroup()

  group_effects <- .sim.dem.effects(poststrat, groups)

  group_paths <- lapply(groups, function(group) {
    .sim.ar1(unique(poststrat[[group]]), T, 0, parameters$nu_group,
             parameters$rho_group, group) |>
      .center.sim.path(poststrat, group)
  })

  names(group_paths) <- groups

  #additional predictors draw their paths after every existing path, leaving the latent paths of the first predictor's design unchanged
  for (predictor_name in predictors[-1]) {
    predictor_paths[[predictor_name]] <- .sim.predictor.path(
      dplyr::filter(coefficients, .data$predictor == predictor_name),
      T, parameters$rho_gamma)
  }

  model_poststrat <- .sim.center.predictors(poststrat, predictors,
                                            parameters$standardize)

  #add each predictor's contribution using centered (and optionally standardized) values, while the returned sample keeps the predictors as supplied
  predictor_term <- tidyr::crossing(dplyr::select(model_poststrat, "cell_id",
                                                  dplyr::all_of(predictors)),
                                    period = seq_len(T)) |>
    dplyr::mutate(predictor_effect = 0)

  for (predictor_name in predictors) {
    path <- predictor_paths[[predictor_name]]
    predictor_coefficients <- dplyr::filter(coefficients,
                                            .data$predictor == predictor_name)

    if (is.numeric(model_poststrat[[predictor_name]])) {
      predictor_term <- dplyr::left_join(predictor_term,
                                         dplyr::select(path, "period",
                                                       slope = "value"),
                                         by = "period") |>
        dplyr::mutate(predictor_effect = .data$predictor_effect +
                        .data$slope*.data[[predictor_name]]) |>
        dplyr::select(-"slope")
    } else {
      path$category <- predictor_coefficients$level[match(path$level,
                                                          predictor_coefficients$entry)]
      predictor_term <- dplyr::left_join(predictor_term,
                                         dplyr::select(path, "category", "period",
                                                       level_effect = "value"),
                                         by = stats::setNames(c("category", "period"),
                                                              c(predictor_name, "period"))) |>
        dplyr::mutate(predictor_effect = .data$predictor_effect +
                        .data$level_effect) |>
        dplyr::select(-"level_effect")
    }
  }

  cell_prob <- tidyr::crossing(poststrat, period = seq_len(T)) |>
    dplyr::left_join(dplyr::select(beta_path, "period",
                                   beta_0 = "value"), by = "period") |>
    dplyr::left_join(dplyr::select(predictor_term, "cell_id", "period",
                                   "predictor_effect"),
                     by = c("cell_id", "period")) |>
    dplyr::left_join(dplyr::select(unit_path, unit = "level",
                                   "period", unit_effect = "value"),
                     by = c("unit", "period")) |>
    dplyr::left_join(dplyr::select(stable_unit, unit = "level",
                                   stable_unit_effect = "value"),
                     by = "unit") |>
    dplyr::mutate(eta_base = .data$beta_0 + .data$predictor_effect +
                    .data$unit_effect + .data$stable_unit_effect)

  for (group in groups) {
    dynamic <- group_paths[[group]]

    stable <- dplyr::filter(group_effects,
                            .data$parameter == group)

    cell_prob <- dplyr::left_join(cell_prob,
      dplyr::select(dynamic, level = "level", "period",
                    dynamic_group_effect = "value"),
                    by = stats::setNames(c("level", "period"),
                                         c(group, "period"))) |>
      dplyr::left_join(dplyr::select(stable, level = "level",
                                     stable_group_effect = "stable_effect"),
                       by = stats::setNames("level", group)) |>
      dplyr::mutate(eta_base = .data$eta_base +
                      .data$dynamic_group_effect +
                      .data$stable_group_effect) |>
      dplyr::select(-"dynamic_group_effect", -"stable_group_effect")
  }

  mean_difference <- function(shift) {
    stats::weighted.mean(stats::plogis(cell_prob$eta_base + shift),
                         cell_prob$overall_weight) - parameters$pi_bar
  }

  beta_shift <- stats::uniroot(mean_difference, interval = c(-30, 30),
                               tol = 1e-12)$root

  cell_prob <- dplyr::mutate(cell_prob,
                             eta = .data$eta_base + beta_shift,
                             prob = stats::plogis(.data$eta))

  pop_truth <- dplyr::group_by(cell_prob, .data$unit, .data$period) |>
    dplyr::summarise(truth = stats::weighted.mean(.data$prob,
                                                  .data$within_unit_weight),
                     .groups = "drop") |>
    dplyr::mutate(cond_id = 1L, .before = 1)

  sample_columns <- c("cell_id", "unit", "period", groups, predictors,
                      "Y", "Y_failure", "Y_total")

  sample <- dplyr::bind_rows(lapply(seq_len(parameters$replicates),
                                    function(sample_id) {
    dplyr::bind_rows(lapply(seq_len(T), function(period_id) {
      period_data <- dplyr::filter(cell_prob, .data$period == period_id)
      Y_total <- as.vector(stats::rmultinom(
        1, size = parameters$sample_sizes[[period_id]],
        prob = period_data$overall_weight))
      dplyr::mutate(period_data,
                    Y_total = Y_total,
                    Y = stats::rbinom(dplyr::n(), .data$Y_total, .data$prob),
                    Y_failure = .data$Y_total - .data$Y) |>
        dplyr::filter(.data$Y_total > 0) |>
        dplyr::select(dplyr::all_of(sample_columns))})) |>
      dplyr::mutate(cond_id = 1L, samp_id = sample_id, .before = 1)}))

  latent_par <- dplyr::bind_rows(
    dplyr::mutate(beta_path, component = "dynamic"),
    dplyr::mutate(dplyr::bind_rows(predictor_paths), component = "dynamic"),
    dplyr::mutate(unit_path, component = "dynamic"),
    stable_unit, unit_scale,
    dplyr::bind_rows(lapply(group_paths, dplyr::mutate,
                            component = "dynamic")),
    dplyr::transmute(group_effects,
                     level = .data$level,
                     period = NA_integer_,
                     parameter = .data$parameter,
                     value = .data$stable_effect,
                     component = "stable"),
    tibble::tibble(level = "population",
                   period = NA_integer_,
                   parameter = "beta_shift",
                   value = beta_shift,
                   component = "calibration")) |>
    dplyr::mutate(cond_id = 1L, .before = 1)

  list(sample = sample, pop_truth = pop_truth, latent_par = latent_par)
}

#read only the variables required from an original IPUMS USA extract

.read.ipums <- function(path) {
  if (!is.character(path) || length(path) != 1 || !file.exists(path)) {
    stop("`ipums` must identify an existing IPUMS USA file.", call. = FALSE)
  }

  if (!grepl("\\.(xml|dat|dat\\.gz|csv|csv\\.gz|dta|dta\\.gz|sav|sav\\.gz|sas7bdat|sas7bdat\\.gz)$",
             path, ignore.case = TRUE)) {
    stop("`ipums` must be an IPUMS `.csv`, `.dta`, `.sav`, or `.sas7bdat` file, optionally compressed with gzip, or a fixed-width extract (.dat) with its DDI codebook.",
         call. = FALSE)
  }

  variables <- c("year", "multyear", "stateicp", "perwt", "sex", "age",
                 "race", "hispan", "educd")

  if (grepl("\\.xml$", path, ignore.case = TRUE)) {
    data <- ipumsr::read_ipums_micro(path, vars = toupper(variables),
                                     verbose = FALSE)
  } else if (grepl("\\.dat(\\.gz)?$", path, ignore.case = TRUE)) {
    ddi <- sub("\\.dat(\\.gz)?$", ".xml", path, ignore.case = TRUE)
    if (!file.exists(ddi)) {
      stop("A fixed-width IPUMS `.dat` file cannot be interpreted without its DDI codebook. Download the DDI from the extract page or download the extract as CSV, Stata, SPSS, or SAS instead.",
           call. = FALSE)
    }
    data <- ipumsr::read_ipums_micro(ddi, vars = toupper(variables),
                                     data_file = path, verbose = FALSE)
  } else if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
    data <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE)
  } else if (grepl("\\.dta(\\.gz)?$", path, ignore.case = TRUE)) {
    connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path) else path
    data <- haven::read_dta(connection)
  } else if (grepl("\\.sav(\\.gz)?$", path, ignore.case = TRUE)) {
    connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path) else path
    data <- haven::read_sav(connection)
  } else {
    connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path) else path
    data <- haven::read_sas(connection)
  }

  names(data) <- tolower(names(data))
  missing <- setdiff(variables, names(data))

  if (length(missing) > 0) {
    stop("The IPUMS extract is missing required variables: ",
         paste(toupper(missing), collapse = ", "), ".", call. = FALSE)
  }

  dplyr::select(data, dplyr::all_of(variables))
}

#identify the cache associated with one local IPUMS source without storing any microdata in the package cache

.post.cache <- function(path, benchmark, groups, cache_dir) {
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  source_files <- path

  if (grepl("\\.xml$", path, ignore.case = TRUE)) {
    data_files <- c(sub("\\.xml$", ".dat.gz", path, ignore.case = TRUE),
                    sub("\\.xml$", ".csv.gz", path, ignore.case = TRUE))
    source_files <- c(path, data_files[file.exists(data_files)])
  } else if (grepl("\\.dat(\\.gz)?$", path, ignore.case = TRUE)) {
    ddi <- sub("\\.dat(\\.gz)?$", ".xml", path, ignore.case = TRUE)
    source_files <- c(path, ddi[file.exists(ddi)])
  }

  #the frame format version is part of the key so frames cached under earlier column names are rebuilt
  frame_version <- "frame_v2"
  info <- file.info(source_files)
  key <- paste(c(source_files, info$size, as.numeric(info$mtime), benchmark,
                 groups, frame_version), collapse = "|")
  key_file <- tempfile()
  writeLines(key, key_file)
  cache_id <- unname(tools::md5sum(key_file))
  unlink(key_file)
  cache <- file.path(cache_dir, "poststrat")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  file.path(cache, paste0(benchmark, "_", cache_id, ".rds"))
}

#download the exact IPUMS extract required by one benchmark and retain it in the package cache

.download.ipums <- function(benchmark, cache_dir, api_key, refresh) {
  if (!nzchar(api_key)) {
    stop("Supply `ipums` or save an IPUMS API key in `IPUMS_API_KEY`.",
         call. = FALSE)
  }

  ipums_dir <- file.path(cache_dir, "ipums", benchmark)
  pointer <- file.path(ipums_dir, "ddi_path.rds")

  if (!refresh && file.exists(pointer)) {
    ddi <- readRDS(pointer)
    data_paths <- c(sub("\\.xml$", ".dat.gz", ddi, ignore.case = TRUE),
                    sub("\\.xml$", ".csv.gz", ddi, ignore.case = TRUE))
    if (file.exists(ddi) && any(file.exists(data_paths))) return(ddi)
  }

  if (benchmark == "simulation") {
    ces_pointer <- file.path(cache_dir, "ipums", "ces", "ddi_path.rds")
    if (!refresh && file.exists(ces_pointer)) {
      ddi <- readRDS(ces_pointer)
      data_paths <- c(sub("\\.xml$", ".dat.gz", ddi, ignore.case = TRUE),
                      sub("\\.xml$", ".csv.gz", ddi, ignore.case = TRUE))
      if (file.exists(ddi) && any(file.exists(data_paths))) return(ddi)
    }
  }

  dir.create(ipums_dir, recursive = TRUE, showWarnings = FALSE)

  samples <- if (benchmark == "ces") {
    c("us2006a", "us2011e", "us2016c", "us2021c")
  } else {
    "us2016c"
  }

  extract <- ipumsr::define_extract_micro(
    collection = "usa",
    description = paste("diagnoseTS", benchmark, "poststratification frame"),
    samples = samples,
    variables = c("YEAR", "MULTYEAR", "STATEICP", "PERWT", "SEX", "AGE",
                  "RACE", "HISPAN", "EDUCD"),
    data_format = "fixed_width",
    data_structure = "rectangular")

  message("Requesting the IPUMS extract. This may take several minutes or longer...")

  extract <- ipumsr::submit_extract(extract, api_key = api_key)
  extract <- ipumsr::wait_for_extract(extract, api_key = api_key)
  ddi <- ipumsr::download_extract(extract, download_dir = ipums_dir,
                                  overwrite = refresh, api_key = api_key)
  saveRDS(ddi, pointer)

  ddi
}

#use a supplied extract when available and otherwise obtain the benchmark extract through the IPUMS API

.resolve.ipums <- function(ipums, benchmark, cache_dir, api_key, refresh) {
  if (!is.null(ipums)) return(ipums)
  .download.ipums(benchmark, cache_dir, api_key, refresh)
}

#add component demographics when users do not want the default sex-by-race grouping

.add.demographics <- function(data, groups) {
  if ("sex" %in% groups && !"sex" %in% names(data)) {
    data$sex <- sub("_.*$", "", data$sex_race)
  }

  if ("race" %in% groups && !"race" %in% names(data)) {
    data$race <- sub("^[^_]+_", "", data$sex_race)
  }

  data
}

#convert labelled IPUMS STATEICP values to postal abbreviations

.state.abbr <- function(stateicp) {
  if (inherits(stateicp, "haven_labelled")) {
    labels <- tolower(trimws(as.character(haven::as_factor(stateicp,
                                                            levels = "labels"))))
    lookup <- c(stats::setNames(datasets::state.abb, tolower(datasets::state.name)),
                "district of columbia" = "DC")
    return(unname(lookup[labels]))
  }

  state_codes <- c(1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 21, 22, 23, 24, 25,
                   31, 32, 33, 34, 35, 36, 37, 40, 41, 42, 43, 44, 45, 46,
                   47, 48, 49, 51, 52, 53, 54, 56, 61, 62, 63, 64, 65, 66,
                   67, 68, 71, 72, 73, 81, 82, 98)
  state_abbr <- c("CT", "ME", "MA", "NH", "RI", "VT", "DE", "NJ", "NY",
                  "PA", "IL", "IN", "MI", "OH", "WI", "IA", "KS", "MN",
                  "MO", "NE", "ND", "SD", "VA", "AL", "AR", "FL", "GA",
                  "LA", "MS", "NC", "SC", "TX", "KY", "MD", "OK", "TN",
                  "WV", "AZ", "CO", "ID", "MT", "NV", "NM", "UT", "WY",
                  "CA", "OR", "WA", "AK", "HI", "DC")

  stateicp <- suppressWarnings(as.numeric(stateicp))
  unname(stats::setNames(state_abbr, state_codes)[as.character(stateicp)])
}

#load the presidential-vote dataset distributed with the package

.pres.vote <- function() {
  data_env <- new.env(parent = emptyenv())
  utils::data("pres_vote", package = "diagnoseTS", envir = data_env)
  data_env$pres_vote
}

#attach the most recent presidential election result to every CES state-year

.ces.pres <- function(last_year) {
  vote <- .pres.vote()

  tidyr::crossing(state = unique(vote$state), year = seq(2004, last_year)) |>
    dplyr::left_join(vote, by = c("state", "year")) |>
    dplyr::arrange(.data$state, .data$year) |>
    dplyr::group_by(.data$state) |>
    tidyr::fill(.data$republican_share, .direction = "downup") |>
    dplyr::ungroup() |>
    dplyr::rename(pres = .data$republican_share)
}

#average and standardize presidential vote share across elections for the simulation frame

.sim.pres <- function() {
  dplyr::filter(.pres.vote(), !.data$state %in% c("DC", "PR")) |>
    dplyr::group_by(.data$state) |>
    dplyr::summarise(pres = mean(.data$republican_share), .groups = "drop") |>
    dplyr::mutate(pres = (.data$pres - mean(.data$pres))/stats::sd(.data$pres))
}
