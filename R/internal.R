#calculate a weighted mean while returning NA for groups with no positive finite weight

.weighted.mean <- function(x, weight) {
  valid <- is.finite(x) & is.finite(weight) & weight > 0

  if (!any(valid)) {
    return(NA_real_)
  }

  stats::weighted.mean(x[valid], weight[valid])
}

#calculate one complete set of diagnostic parameters from the supplied respondent data

.diagnose.once <- function(data, outcome, time, unit, groups, predictors, weight) {
  estimate <- .estimate.outcome(data, outcome, time, unit, groups, predictors,
                                weight, trim = 0.001)

  if (!is.finite(estimate$rho) || abs(estimate$rho) >= 1) {
    stop("Temporal persistence could not be estimated. Verify that units are observed in consecutive periods and that their outcomes vary over time.",
         call. = FALSE)
  }

  parameters <- .summarise.outcome(estimate)
  sample_sizes <- tabulate(estimate$data$.period_id,
                           nbins = length(estimate$period_values))
  sample_sizes <- stats::setNames(sample_sizes,
                                  as.character(estimate$period_values))

  c(as.list(parameters[1, , drop = TRUE]), list(sample_sizes = sample_sizes))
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

  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1 ||
                         !is.finite(seed) || seed != as.integer(seed))) {
    stop("`seed` must be `NULL` or one integer.", call. = FALSE)
  }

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
    stop("The cluster and sampling-stratum columns must be observed for every respondent used in the analysis.",
         call. = FALSE)
  }

  if (cluster_resample) {
    .check.bootstrap.clusters(boot_data, time, cluster, strata,
                              cluster_across_time)
  }

  list(data = boot_data,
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
                                   predictors, weight, reps, resample, cluster,
                                   strata, cluster_across_time, conf, seed) {
  design <- .prepare.bootstrap(data, outcome, time, unit, groups, predictors,
                               weight, reps, resample, cluster, strata,
                               cluster_across_time, conf, seed)

  if (!is.null(design$seed)) {
    set.seed(as.integer(design$seed))
  }

  parameter_names <- c("pi_bar", "rho", "nu_beta", "nu_state", "nu_group",
                       "lambda", "sigma_state", "p", "cv_h")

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

    result <- .diagnose.once(sampled_data, outcome, time, unit, groups,
                             predictors, weight)

    tibble::as_tibble(result[parameter_names]) |>
      dplyr::mutate(replicate = replicate, .before = 1)
  })

  alpha <- (1 - design$conf)/2
  estimate_values <- unlist(estimate[parameter_names], use.names = TRUE)

  summary <- tidyr::pivot_longer(draws, cols = -"replicate",
                                 names_to = "parameter", values_to = "value") |>
    dplyr::group_by(.data$parameter) |>
    dplyr::summarise(boot_mean = mean(.data$value),
                     se = stats::sd(.data$value),
                     lower = stats::quantile(.data$value, alpha, names = FALSE),
                     upper = stats::quantile(.data$value, 1 - alpha,
                                             names = FALSE),
                     .groups = "drop") |>
    dplyr::mutate(estimate = estimate_values[.data$parameter],
                  bias = .data$boot_mean - .data$estimate,
                  .before = "boot_mean") |>
    dplyr::arrange(match(.data$parameter, parameter_names))

  list(summary = summary,
       draws = draws,
       design = design[names(design) != "data"])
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

#check whether each cluster bootstrap stratum contains enough primary sampling units to contribute sampling variance

.check.bootstrap.clusters <- function(data, time, cluster, strata,
                                      cluster_across_time) {
  bootstrap_strata <- if (cluster_across_time) strata else unique(c(time, strata))
  stratum_rows <- .split.bootstrap.rows(data, bootstrap_strata)
  cluster_counts <- vapply(stratum_rows, function(index) {
    dplyr::n_distinct(data[[cluster]][index])
  }, integer(1))

  if (any(cluster_counts < 2)) {
    warning(sum(cluster_counts < 2),
            " bootstrap stratum or strata contain only one primary sampling unit and cannot contribute cluster-selection variance.",
            call. = FALSE)
  }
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

#estimate period-specific fixed effects, demographic effects, and residual unit effects for one outcome

.estimate.period <- function(data, period, groups, group_labels, predictors, weighted, trim) {
  period_data <- dplyr::filter(data, .data$.period_id == period)
  model_terms <- c(predictors, groups)
  model_formula <- stats::reformulate(model_terms, response = ".outcome")

  contrasts <- stats::setNames(lapply(groups, function(group) {
    stats::contr.sum(nlevels(period_data[[group]]))
  }), groups)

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
  period_data$.fit_prob <- stats::predict(fit, type = "response")

  #compare observed and fitted unit means on the logit scale to isolate residual geographic differences

  unit_effects <- dplyr::group_by(period_data, .data$.unit) |>
    dplyr::summarise(n = dplyr::n(),
                     support = .weighted.mean(.data$.outcome, .data$.weight),
                     fit_support = .weighted.mean(.data$.fit_prob, .data$.weight),
                     .groups = "drop") |>
    dplyr::mutate(state_effect = stats::qlogis(pmin(pmax(.data$support, trim), 1 - trim)) -
                    stats::qlogis(pmin(pmax(.data$fit_support, trim), 1 - trim)),
                  state_effect = .data$state_effect - mean(.data$state_effect),
                  period = period,
                  .before = 1)

  #extract sum-to-zero effects so demographic movements are measured on the same scale in every period

  group_effects <- if (length(groups) == 0) {
    tibble::tibble(period = integer(), group = character(), level = character(),
                   value = numeric())
  } else {
    purrr::map2_dfr(groups, group_labels, function(group, group_label) {
      .extract.group.effects(fit, period_data, group, group_label)
    }) |>
      dplyr::mutate(period = period, .before = 1)
  }

  list(period_effects = tibble::tibble(period = period,
                                       beta_0 = unname(stats::coef(fit)[[1]])),
       unit_effects = unit_effects,
       group_effects = group_effects)
}

#estimate the no-intercept AR(1) coefficient from consecutive unit-period residuals

.estimate.rho <- function(unit_effects) {
  transitions <- dplyr::arrange(unit_effects, .data$.unit, .data$period) |>
    dplyr::group_by(.data$.unit) |>
    dplyr::mutate(period_lag = dplyr::lag(.data$period),
                  effect_lag = dplyr::lag(.data$state_effect)) |>
    dplyr::ungroup() |>
    dplyr::filter(.data$period - .data$period_lag == 1,
                  is.finite(.data$state_effect), is.finite(.data$effect_lag))

  denominator <- sum(transitions$effect_lag^2)

  if (nrow(transitions) == 0 || denominator == 0) {
    return(NA_real_)
  }

  rho <- sum(transitions$state_effect*transitions$effect_lag)/denominator

  pmin(pmax(rho, -0.99), 0.99)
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

#assemble all intermediate series required to calculate the diagnostic parameters for one outcome

.estimate.outcome <- function(data, outcome, time, unit, groups, predictors, weight, trim) {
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

  #retain common factor levels across periods so the recovered sum-to-zero effects remain comparable

  period_fits <- lapply(seq_along(period_values), function(period) {
    .estimate.period(outcome_data, period, group_names, groups, predictor_names,
                     !is.null(weight), trim)
  })

  period_effects <- purrr::map_dfr(period_fits, "period_effects")
  unit_effects <- purrr::map_dfr(period_fits, "unit_effects")
  group_effects <- purrr::map_dfr(period_fits, "group_effects")
  rho <- .estimate.rho(unit_effects)

  list(outcome = outcome,
       data = outcome_data,
       period_values = period_values,
       period_effects = period_effects,
       unit_effects = unit_effects,
       group_effects = group_effects,
       rho = rho)
}

#calculate one parameter vector after a common reference persistence has been selected

.summarise.outcome <- function(estimate) {
  period_effects <- dplyr::arrange(estimate$period_effects, .data$period) |>
    dplyr::mutate(period_lag = dplyr::lag(.data$period),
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

  #separate persistent unit differences from residual unit movement over time

  stable_units <- dplyr::group_by(estimate$unit_effects, .data$.unit) |>
    dplyr::summarise(stable_state = mean(.data$state_effect), .groups = "drop")

  sigma_state <- if (nrow(stable_units) > 1) stats::sd(stable_units$stable_state) else NA_real_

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

  nu_beta <- .stationary.sd(period_effects$beta_0, period_effects$beta_0_lag,
                            estimate$rho)
  nu_state <- .stationary.sd(unit_transitions$state_effect,
                             unit_transitions$state_effect_lag, estimate$rho)
  nu_group <- .stationary.sd(group_effects$dynamic_effect,
                             group_effects$dynamic_effect_lag, estimate$rho)

  tibble::tibble(first_period = estimate$period_values[[1]],
                 last_period = estimate$period_values[[length(estimate$period_values)]],
                 T = length(estimate$period_values),
                 num_units = dplyr::n_distinct(estimate$data$.unit),
                 pi_bar = .weighted.mean(estimate$data$.outcome,
                                         estimate$data$.weight),
                 rho = estimate$rho,
                 nu_beta = nu_beta,
                 nu_state = nu_state,
                 nu_group = nu_group,
                 lambda = nu_beta^2/(nu_beta^2 + nu_state^2),
                 sigma_state = sigma_state,
                 p = p,
                 cv_h = cv_h)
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
  c("temporal_persistence", "national_variance_share", "state_volatility",
    "abruptness", "outcome_prevalence", "state_heterogeneity",
    "volatility_heterogeneity", "time_series_length", "sample_size")
}

#construct one analysis-ready simulation point while retaining its truth and latent parameters

.sim.point <- function(condition, design) {
  simulation <- design$simulation[[1]]

  T <- if (simulation == "time_series_length") {
    as.integer(design$value[[1]])
  } else {
    condition$pop_truth$year |> max()
  }

  if (simulation == "sample_size") {
    ratio <- design$value[[1]]
    keep <- abs(condition$target_survey$n_ratio - ratio) <=
      sqrt(.Machine$double.eps)*pmax(1, abs(ratio))
    survey <- dplyr::bind_rows(
      dplyr::select(condition$target_survey[keep, ], -"n_ratio"),
      dplyr::filter(condition$survey, .data$year > 1, .data$year <= T)
    )
  } else {
    survey <- dplyr::filter(condition$survey, .data$year <= T)
  }
  list(survey = survey,
       pop_truth = dplyr::filter(condition$pop_truth, .data$year <= T),
       latent_par = dplyr::filter(condition$latent_par,
                                  is.na(.data$year) | .data$year <= T),
       design = design)
}

#validate the nine public simulation features and the additional replication settings

.check.sim.parameters <- function(nu_state, rho, p, lambda, pi_bar,
                                  sigma_state, cv_h, T, sample_sizes,
                                  replicates, seed) {
  scalar <- list(nu_state = nu_state, rho = rho, p = p, lambda = lambda,
                 pi_bar = pi_bar, sigma_state = sigma_state, cv_h = cv_h,
                 T = T, replicates = replicates, seed = seed)

  invalid <- vapply(scalar, function(x) {
    !is.numeric(x) || length(x) != 1 || !is.finite(x)
  }, logical(1))

  if (any(invalid)) {
    stop("Simulation parameters must be finite scalars. Invalid parameters: ",
         paste(names(scalar)[invalid], collapse = ", "), ".", call. = FALSE)
  }

  if (nu_state < 0 || sigma_state < 0 || cv_h < 0) {
    stop("nu_state, sigma_state, and cv_h must be nonnegative.",
         call. = FALSE)
  }

  if (rho <= -1 || rho >= 1) {
    stop("rho must be between -1 and 1.", call. = FALSE)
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

  if (seed != as.integer(seed)) {
    stop("seed must be an integer.", call. = FALSE)
  }
}

#recover national and state temporal scales while respecting their variance-share identity

.sim.temporal.scale <- function(nu_state, lambda, nu_state_set, lambda_set) {
  base_state <- 0.2
  base_beta <- 0.2
  base_total <- sqrt(base_state^2 + base_beta^2)

  if (lambda_set && !nu_state_set) {
    return(list(nu_state = base_total*sqrt(1 - lambda),
                nu_beta = base_total*sqrt(lambda)))
  }

  if (lambda == 1) {
    if (nu_state > sqrt(.Machine$double.eps)) {
      stop("lambda = 1 requires nu_state = 0 because all temporal variance is national.",
           call. = FALSE)
    }
    return(list(nu_state = 0, nu_beta = base_total))
  }

  if (nu_state == 0 && lambda > 0) {
    stop("nu_state = 0 is compatible only with lambda = 0 or lambda = 1. Supply a (strictly) positive nu_state or change lambda.",
         call. = FALSE)
  }

  list(nu_state = nu_state,
       nu_beta = if (lambda == 0) 0 else
         nu_state*sqrt(lambda/(1 - lambda)))
}

#standardize either a Census-derived or manually supplied population into simulation cells

.sim.population <- function(population, demographics, unit, population_count,
                            predictor, ipums, ipums_api_key, cache_dir, refresh) {
  if (!is.character(demographics) || anyNA(demographics) ||
      anyDuplicated(demographics)) {
    stop("demographics must be a character vector of unique column names.",
         call. = FALSE)
  }

  if (is.null(population)) {
    return(buildPoststrat(ipums, benchmark = "simulation",
                          demographics = demographics,
                          cache_dir = cache_dir,
                          ipums_api_key = ipums_api_key,
                          refresh = refresh))
  }

  if (!is.data.frame(population)) {
    stop("population must be a data frame or NULL.", call. = FALSE)
  }

  string_args <- list(unit = unit, population_count = population_count)

  if (!is.null(predictor)) {
    string_args$predictor <- predictor
  }

  invalid <- vapply(string_args, function(x) {
    !is.character(x) || length(x) != 1 || is.na(x) || x == ""
  }, logical(1))

  if (any(invalid)) {
    stop("unit, population_count, and any supplied predictor must each name one column.",
         call. = FALSE)
  }

  required <- c(unit, population_count, demographics)
  missing <- setdiff(required, names(population))

  if (length(missing) > 0) {
    stop("population is missing required columns: ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  }

  if (!is.null(predictor) && !predictor %in% names(population)) {
    stop("Predictor column ", predictor, " is absent from population. Correct its name or set predictor = NULL to use presidential vote for U.S. states and zero otherwise.",
         call. = FALSE)
  }

  predictor_column <- if (!is.null(predictor)) predictor else character()
  out <- dplyr::select(tibble::as_tibble(population),
                       dplyr::all_of(unique(c(required, predictor_column))))

  names(out)[match(unit, names(out))] <- "state"
  names(out)[match(population_count, names(out))] <- "N_sc"

  if (!is.null(predictor)) {
    names(out)[match(predictor, names(out))] <- "pres"
  } else {
    out <- dplyr::mutate(out, state = as.character(.data$state)) |>
      dplyr::left_join(.sim.pres(), by = "state") |>
      dplyr::mutate(pres = tidyr::replace_na(.data$pres, 0))
  }

  if (anyDuplicated(c("state", "N_sc", "pres", demographics))) {
    stop("unit, population_count, predictor, and demographics must identify different columns.",
         call. = FALSE)
  }

  out <- dplyr::mutate(out,
                       state = as.character(.data$state),
                       N_sc = as.numeric(.data$N_sc),
                       pres = as.numeric(.data$pres),
                       dplyr::across(dplyr::all_of(demographics), as.character))

  if (nrow(out) == 0 || anyNA(out[c("state", "N_sc", "pres", demographics)]) ||
      any(!is.finite(out$N_sc)) || any(out$N_sc <= 0) ||
      any(!is.finite(out$pres))) {
    stop("population must contain complete geographic units and demographic cells, positive finite population counts, and finite predictor values.",
         call. = FALSE)
  }

  if (dplyr::n_distinct(out$state) < 2) {
    stop("population must contain at least two geographic units.",
         call. = FALSE)
  }

  predictor_check <- dplyr::group_by(out, .data$state) |>
    dplyr::summarise(values = dplyr::n_distinct(.data$pres), .groups = "drop")

  if (any(predictor_check$values != 1)) {
    stop("Unit-level predictor must have exactly one value within every geographic unit.",
         call. = FALSE)
  }

  out |>
    dplyr::group_by(.data$state,
                    dplyr::across(dplyr::all_of(demographics))) |>
    dplyr::summarise(pres = dplyr::first(.data$pres),
                     N_sc = sum(.data$N_sc), .groups = "drop") |>
    dplyr::arrange(.data$state,
                   dplyr::across(dplyr::all_of(demographics))) |>
    dplyr::group_by(.data$state) |>
    dplyr::mutate(within_state_weight = .data$N_sc/sum(.data$N_sc)) |>
    dplyr::ungroup() |>
    dplyr::mutate(national_weight = .data$N_sc/sum(.data$N_sc),
                  cell_id = dplyr::row_number()) |>
    dplyr::select(dplyr::all_of(c("cell_id", "state", demographics, "pres",
                                  "N_sc", "within_state_weight",
                                  "national_weight")))
}

#return rounded CES-calibrated stable effects for the standard Census categories

.sim.dem.effects <- function(poststrat, demographics) {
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

  if (length(demographics) == 0) {
    return(tibble::tibble(parameter = character(), level = character(),
                          stable_effect = numeric()))
  }

  levels <- dplyr::bind_rows(lapply(demographics, function(group) {
    tibble::tibble(parameter = group,
                   level = unique(poststrat[[group]]))
  }))

  weights <- dplyr::bind_rows(lapply(demographics, function(group) {
    dplyr::group_by(poststrat, level = .data[[group]]) |>
      dplyr::summarise(weight = sum(.data$national_weight), .groups = "drop") |>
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
             year = rep(seq_len(T), each = n_levels),
             parameter = parameter,
             value = as.vector(values))
}

#construct state-specific volatility scales with an exact finite-unit coefficient of variation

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

#population-weight center a demographic path in every period

.center.sim.path <- function(path, poststrat, group) {
  weights <- dplyr::group_by(poststrat, level = .data[[group]]) |>
    dplyr::summarise(weight = sum(.data$national_weight), .groups = "drop")

  dplyr::left_join(path, weights, by = "level") |>
    dplyr::group_by(.data$year) |>
    dplyr::mutate(value = .data$value -
                    stats::weighted.mean(.data$value, .data$weight)) |>
    dplyr::ungroup() |>
    dplyr::select(-"weight")
}

#generate one latent population and repeated exact-size grouped-binomial samples

.generate.simulation <- function(parameters, poststrat, demographics, seed) {
  set.seed(seed)

  T <- parameters$T
  states <- unique(poststrat$state)
  state_z <- as.numeric(scale(stats::rnorm(length(states))))
  volatility_z <- as.numeric(scale(stats::rnorm(length(states))))
  state_multiplier <- .sim.vol.mult(volatility_z, parameters$cv_h)
  state_sd <- parameters$nu_state*state_multiplier

  stable_state <- tibble::tibble(level = states, year = NA_integer_,
                                 parameter = "state",
                                 value = parameters$sigma_state*state_z,
                                 component = "stable")

  state_scale <- tibble::tibble(level = states, year = NA_integer_,
                                parameter = "state_volatility",
                                value = state_multiplier,
                                component = "scale")

  beta_path <- .sim.ar1("beta_0", T, parameters$beta_0,
                        parameters$nu_beta, parameters$rho, "beta_0")

  gamma_path <- .sim.ar1("gamma", T, parameters$gamma,
                         parameters$nu_gamma, parameters$rho, "gamma")

  state_path <- .sim.ar1(states, T, 0, state_sd, parameters$rho,
                         "state", parameters$p) |>
    dplyr::group_by(.data$year) |>
    dplyr::mutate(value = .data$value - mean(.data$value)) |>
    dplyr::ungroup()

  demographic_effects <- .sim.dem.effects(poststrat, demographics)

  demographic_paths <- lapply(demographics, function(group) {
    .sim.ar1(unique(poststrat[[group]]), T, 0, parameters$nu_group,
             parameters$rho, group) |>
      .center.sim.path(poststrat, group)
  })

  names(demographic_paths) <- demographics

  cell_prob <- tidyr::crossing(poststrat, year = seq_len(T)) |>
    dplyr::left_join(dplyr::select(beta_path, "year",
                                   beta_0 = "value"), by = "year") |>
    dplyr::left_join(dplyr::select(gamma_path, "year",
                                   gamma = "value"), by = "year") |>
    dplyr::left_join(dplyr::select(state_path, state = "level",
                                   "year", state_effect = "value"),
                     by = c("state", "year")) |>
    dplyr::left_join(dplyr::select(stable_state, state = "level",
                                   stable_state_effect = "value"),
                     by = "state") |>
    dplyr::mutate(eta_base = .data$beta_0 + .data$gamma*.data$pres +
                    .data$state_effect + .data$stable_state_effect)

  for (group in demographics) {
    dynamic <- demographic_paths[[group]]

    stable <- dplyr::filter(demographic_effects,
                            .data$parameter == group)

    cell_prob <- dplyr::left_join(cell_prob,
      dplyr::select(dynamic, level = "level", "year",
                    dynamic_group_effect = "value"),
                    by = stats::setNames(c("level", "year"),
                                         c(group, "year"))) |>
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
                         cell_prob$national_weight) - parameters$pi_bar
  }

  beta_shift <- stats::uniroot(mean_difference, interval = c(-30, 30),
                               tol = 1e-12)$root

  cell_prob <- dplyr::mutate(cell_prob,
                             eta = .data$eta_base + beta_shift,
                             prob = stats::plogis(.data$eta))

  pop_truth <- dplyr::group_by(cell_prob, .data$state, .data$year) |>
    dplyr::summarise(truth = stats::weighted.mean(.data$prob,
                                                  .data$within_state_weight),
                     .groups = "drop") |>
    dplyr::mutate(cond_id = 1L, .before = 1)

  survey_columns <- c("cell_id", "state", "year", demographics, "pres",
                      "Y", "Y_failure", "Y_total")

  survey <- dplyr::bind_rows(lapply(seq_len(parameters$replicates),
                                    function(sample_id) {
    dplyr::bind_rows(lapply(seq_len(T), function(period) {
      period_data <- dplyr::filter(cell_prob, .data$year == period)
      Y_total <- as.vector(stats::rmultinom(
        1, size = parameters$sample_sizes[[period]],
        prob = period_data$national_weight))
      dplyr::mutate(period_data,
                    Y_total = Y_total,
                    Y = stats::rbinom(dplyr::n(), .data$Y_total, .data$prob),
                    Y_failure = .data$Y_total - .data$Y) |>
        dplyr::filter(.data$Y_total > 0) |>
        dplyr::select(dplyr::all_of(survey_columns))})) |>
      dplyr::mutate(cond_id = 1L, samp_id = sample_id, .before = 1)}))

  latent_par <- dplyr::bind_rows(
    dplyr::mutate(beta_path, component = "dynamic"),
    dplyr::mutate(gamma_path, component = "dynamic"),
    dplyr::mutate(state_path, component = "dynamic"),
    stable_state, state_scale,
    dplyr::bind_rows(lapply(demographic_paths, dplyr::mutate,
                            component = "dynamic")),
    dplyr::transmute(demographic_effects,
                     level = .data$level,
                     year = NA_integer_,
                     parameter = .data$parameter,
                     value = .data$stable_effect,
                     component = "stable"),
    tibble::tibble(level = "population",
                   year = NA_integer_,
                   parameter = "beta_shift",
                   value = beta_shift,
                   component = "calibration")) |>
    dplyr::mutate(cond_id = 1L, .before = 1)

  list(survey = survey, pop_truth = pop_truth, latent_par = latent_par)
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

.post.cache <- function(path, benchmark, demographics, cache_dir) {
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

  info <- file.info(source_files)
  key <- paste(c(source_files, info$size, as.numeric(info$mtime), benchmark,
                 demographics), collapse = "|")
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

.add.demographics <- function(data, demographics) {
  if ("sex" %in% demographics && !"sex" %in% names(data)) {
    data$sex <- sub("_.*$", "", data$sex_race)
  }

  if ("race" %in% demographics && !"race" %in% names(data)) {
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
