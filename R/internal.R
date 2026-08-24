#calculate a weighted mean while returning NA for groups with no positive finite weight

.weighted.mean <- function(x, weight) {
  valid <- is.finite(x) & is.finite(weight) & weight > 0

  if (!any(valid)) {
    return(NA_real_)
  }

  stats::weighted.mean(x[valid], weight[valid])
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
