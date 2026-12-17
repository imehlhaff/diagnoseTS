#' Construct Poststratification Frame from IPUMS USA
#'
#' Converts an IPUMS USA extract into the demographic-population frame used by
#' either the CES or simulated benchmarks.
#'
#' `benchmark = "ces"` requires the 2006 one-year sample and the 2011, 2016, and
#' 2021 five-year samples. It retains the 50 states and DC and attaches the most
#' recent presidential election result available in each state-year.
#' `benchmark = "simulation"` requires the 2016 ACS five-year sample, retains
#' records with `MULTYEAR = 2016`, and excludes DC and Puerto Rico. It attaches
#' each state's mean Republican two-party presidential vote share across
#' 2004--2020, standardized across the 50 states. The simulation frame is
#' constant across years and shared by all simulation conditions.
#'
#' Constructed frames are cached but will be refreshed if the data source is
#' updated or `refresh = TRUE`. When the API workflow is used, the downloaded
#' extract is also cached to avoid repeated requests.
#'
#' @param ipums Optional path to a manually downloaded IPUMS USA extract. Must have
#'   `.csv`, `.dta`, `.sav`, or `.sas7bdat` extensions, optionally compressed with
#'   gzip. A fixed-width `.dat` file is also accepted if its `.xml` codebook is
#'   available in the same directory with the same file stem. Extract must contain
#'   `YEAR`, `MULTYEAR`, `STATEICP`, `PERWT`, `SEX`, `AGE`, `RACE`, `HISPAN`, and
#'   `EDUCD`. When omitted, the extract is requested through the IPUMS API.
#' @param benchmark Frame to construct: `"ces"` or `"simulation"`.
#' @param groups Character vector defining the demographic dimensions of
#'   the poststratification cells. May include any combination of `"sex"`, `"race"`,
#'   `"sex_race"`, `"age"`, and `"educ"`. An empty vector produces a state-only frame.
#' @param cache_dir Directory used to retain the constructed frame. Defaults to the
#'   directory returned by [tools::R_user_dir()].
#' @param ipums_api_key Optional IPUMS API key, used when `ipums` is omitted.
#'   Alternatively, set the environment variable `IPUMS_API_KEY`.
#' @param refresh Logical. Reconstruct the frame even when a matching cached
#'   frame is available.
#'
#' @return For `"ces"`, a tibble with `state`, `year`, demographic-cell population
#'   count, presidential vote share, and within-state-year weight. For
#'   `"simulation"`, a tibble with a stable `cell_id`, `unit` (state
#'   abbreviation), demographic categories, standardized presidential vote share
#'   (`pres`), population `count`, `within_unit_weight`, and `overall_weight`.
#'   These are the column names [simulateTS()] expects by default, so the
#'   simulation frame can be passed to it as `population` directly.
#'
#' @examples
#' \dontrun{
#' ces_poststrat <- buildPoststrat("~/ipums/usa_00001.dta.gz", benchmark = "ces")
#' }
#'
#' @export

buildPoststrat <- function(ipums = NULL, benchmark = c("ces", "simulation"),
                           groups = c("sex_race", "age", "educ"),
                           cache_dir = tools::R_user_dir("diagnoseTS", "data"),
                           ipums_api_key = Sys.getenv("IPUMS_API_KEY", unset = ""),
                           refresh = FALSE) {
  benchmark <- match.arg(benchmark)
  allowed_groups <- c("sex", "race", "sex_race", "age", "educ")
  if (!is.character(groups) || anyNA(groups) ||
      any(!groups %in% allowed_groups) || anyDuplicated(groups)) {
    stop("`groups` must contain unique values drawn from: ",
         paste(allowed_groups, collapse = ", "), ".", call. = FALSE)
  }
  cell_vars <- groups
  ipums <- .resolve.ipums(ipums, benchmark, cache_dir, ipums_api_key, refresh)
  cache_file <- .post.cache(ipums, benchmark, groups, cache_dir)
  if (file.exists(cache_file) && !refresh) {
    return(readRDS(cache_file))
  }
  census <- .read.ipums(ipums) |>
    dplyr::mutate(sample_id = dplyr::case_when(
      .data$year == 2006 & !.data$multyear %in% 1900:2100 ~ "2006 ACS",
      .data$year == 2011 & .data$multyear %in% 2007:2011 ~ "2007-2011 ACS 5-year",
      .data$year == 2016 & .data$multyear %in% 2012:2016 ~ "2012-2016 ACS 5-year",
      .data$year == 2021 & .data$multyear %in% 2017:2021 ~ "2017-2021 ACS 5-year",
      TRUE ~ NA_character_))
  required_samples <- if (benchmark == "ces") {
    c("2006 ACS", "2007-2011 ACS 5-year", "2012-2016 ACS 5-year",
      "2017-2021 ACS 5-year")
  } else {
    "2012-2016 ACS 5-year"
  }
  missing_samples <- setdiff(required_samples, unique(census$sample_id))
  if (length(missing_samples) > 0) {
    stop("IPUMS extract is missing required samples or MULTYEAR does not identify them correctly: ",
         paste(missing_samples, collapse = ", "),
         ". See the README for extract requirements.",
         call. = FALSE)
  }
  census <- dplyr::filter(census, .data$sample_id %in% required_samples)
  if (benchmark == "simulation") {
    census <- dplyr::filter(census, .data$multyear == 2016) |>
      dplyr::mutate(year = .data$multyear)
  }
  census <- dplyr::filter(census, .data$age > 17) |>
    dplyr::mutate(
      state = .state.abbr(.data$stateicp),
      sex = dplyr::case_when(.data$sex == 1 ~ "male",
                             .data$sex == 2 ~ "female",
                             TRUE ~ NA_character_),
      race = if (benchmark == "ces") {
        dplyr::case_when(.data$race == 1 ~ "white",
                         .data$race == 2 ~ "black",
                         .data$hispan %in% 1:4 ~ "hispanic",
                         .data$race == 3 ~ "native",
                         .data$race %in% 4:6 ~ "asian",
                         .data$race %in% 7:9 ~ "other",
                         TRUE ~ NA_character_)
      } else {
        dplyr::case_when(.data$hispan %in% 1:4 ~ "hispanic",
                         .data$race == 1 ~ "white",
                         .data$race == 2 ~ "black",
                         .data$race == 3 ~ "native",
                         .data$race %in% 4:6 ~ "asian",
                         .data$race %in% 7:9 ~ "other",
                         TRUE ~ NA_character_)
      },
      age = dplyr::case_when(.data$age %in% 18:29 ~ "18-29",
                             .data$age %in% 30:49 ~ "30-49",
                             .data$age %in% 50:64 ~ "50-64",
                             .data$age > 64 ~ "65+",
                             TRUE ~ NA_character_),
      educ = dplyr::case_when(.data$educd %in% c(0, 2:64) ~ "HS or less",
                              .data$educd %in% 65:100 ~ "Some college",
                              .data$educd %in% 101:113 ~ "College grad",
                              .data$educd %in% 114:116 ~ "Post-grad",
                              TRUE ~ NA_character_),
      sex_race = ifelse(is.na(.data$sex) | is.na(.data$race), NA_character_,
                        paste(.data$sex, .data$race, sep = "_"))) |>
    tidyr::drop_na(dplyr::all_of(c("state", cell_vars, "perwt"))) |>
    dplyr::filter(is.finite(.data$perwt), .data$perwt > 0)

  expected_states <- if (benchmark == "ces") c(datasets::state.abb, "DC") else
    datasets::state.abb
  missing_states <- setdiff(expected_states, unique(census$state))
  if (length(missing_states) > 0) {
    stop("IPUMS extract is missing required states: ",
         paste(missing_states, collapse = ", "), ".", call. = FALSE)
  }

  if (benchmark == "ces") {
    poststrat <- dplyr::group_by(census, .data$state, .data$year,
                                 dplyr::across(dplyr::all_of(cell_vars))) |>
      dplyr::summarise(n = sum(.data$perwt), .groups = "drop") |>
      dplyr::mutate(year_start = ifelse(.data$year %in% c(2011, 2016, 2021),
                                        .data$year - 4, .data$year),
                    year = purrr::map2(.data$year_start, .data$year, seq)) |>
      dplyr::select(-"year_start") |>
      tidyr::unnest_longer(.data$year) |>
      dplyr::group_by(.data$state, .data$year,
                      dplyr::across(dplyr::all_of(cell_vars))) |>
      dplyr::summarise(n = sum(.data$n), .groups = "drop") |>
      dplyr::inner_join(.ces.pres(2021), by = c("state", "year")) |>
      dplyr::group_by(.data$state, .data$year) |>
      dplyr::mutate(within_state_weight = .data$n/sum(.data$n)) |>
      dplyr::ungroup() |>
      dplyr::arrange(.data$state, .data$year,
                     dplyr::across(dplyr::all_of(cell_vars)))
  } else {
    #the simulation frame uses the general unit, count, and weight names that simulateTS() expects
    poststrat <- dplyr::filter(census, .data$state %in% datasets::state.abb) |>
      dplyr::group_by(.data$state,
                      dplyr::across(dplyr::all_of(cell_vars))) |>
      dplyr::summarise(count = sum(.data$perwt), .groups = "drop") |>
      dplyr::filter(.data$count > 0) |>
      dplyr::left_join(.sim.pres(), by = "state") |>
      dplyr::rename(unit = "state") |>
      dplyr::arrange(.data$unit,
                     dplyr::across(dplyr::all_of(cell_vars))) |>
      dplyr::group_by(.data$unit) |>
      dplyr::mutate(within_unit_weight = .data$count/sum(.data$count)) |>
      dplyr::ungroup() |>
      dplyr::mutate(overall_weight = .data$count/sum(.data$count),
                    cell_id = dplyr::row_number()) |>
      dplyr::select(dplyr::all_of(c("cell_id", "unit", cell_vars, "pres",
                                    "count", "within_unit_weight",
                                    "overall_weight")))
  }
  weight_check <- if (benchmark == "ces") {
    dplyr::group_by(poststrat, .data$state, .data$year) |>
      dplyr::summarise(total = sum(.data$within_state_weight), .groups = "drop")
  } else {
    dplyr::group_by(poststrat, .data$unit) |>
      dplyr::summarise(total = sum(.data$within_unit_weight), .groups = "drop")
  }
  if (any(!is.finite(poststrat$pres)) ||
      any(abs(weight_check$total - 1) > 1e-8)) {
    stop("Frame contains missing presidential-vote values or within-state population weights that do not sum to one. Check for unmatched state identifiers, invalid PERWT values, or an incompatible IPUMS extract, then rerun with `refresh = TRUE`.",
         call. = FALSE)
  }
  temp <- paste0(cache_file, ".", Sys.getpid(), ".tmp")
  saveRDS(poststrat, temp, compress = "xz")
  if (file.exists(cache_file)) unlink(cache_file)
  if (!file.rename(temp, cache_file)) {
    stop("Poststratification frame was constructed but could not be saved to `",
         cache_file, "`. Confirm that `cache_dir` exists and is writable and that another R process is not writing the same cache file, then rerun the function or supply a different `cache_dir`.",
         call. = FALSE)
  }
  poststrat
}
