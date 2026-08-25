#' Download CES Benchmark Inputs
#'
#' Downloads CES time series data and, when requested, constructs the
#' corresponding poststratification frame from an IPUMS USA extract.
#'
#' @param poststrat Logical. Whether to construct and return the IPUMS-based
#'   poststratification frame. Set to `FALSE` when using a model that does not
#'   require poststratification.
#' @param ipums Optional path to a manually downloaded IPUMS USA extract. See
#'   [buildPoststrat()] for supported formats. Used only when `poststrat = TRUE`.
#'   When omitted, the exact extract is requested through the IPUMS API.
#' @param demographics Character vector defining the poststratification-cell
#'   demographics. See [buildPoststrat()].
#' @param ipums_api_key Optional IPUMS API key used when `poststrat = TRUE` and
#'   `ipums` is omitted. Alternatively, set environment variable `IPUMS_API_KEY`.
#' @param cache_dir Directory used to retain downloaded files. Defaults to the
#'   directory returned by [tools::R_user_dir()].
#' @param refresh Logical. Download fresh copies even when cached files are
#'   available.
#'
#' @return A named list with `data`, the respondent-level analysis data including
#'   the state-year presidential-vote predictor, and `poststrat`, the CES
#'   poststratification frame or `NULL` when `poststrat = FALSE`. Corresponding
#'   local file paths are retained in the `files` attribute.
#'
#' @references Dagonel, Angelo, 2023, "Cumulative CES Policy Preferences",
#'   doi:10.7910/DVN/OSXDQO, Harvard Dataverse, V3.
#'
#' @examples
#' \dontrun{
#' ces <- getCES(ipums = "~/ipums/usa_00001.dta.gz")
#'
#' names(ces)
#' names(ces$data)
#' names(ces$poststrat)
#' ces_without_poststrat <- getCES(poststrat = FALSE)
#' }
#'
#' @export

getCES <- function(poststrat = TRUE, ipums = NULL,
                   demographics = c("sex_race", "age", "educ"),
                   ipums_api_key = Sys.getenv("IPUMS_API_KEY", unset = ""),
                   cache_dir = tools::R_user_dir("diagnoseTS", "data"),
                   refresh = FALSE) {
  if (!is.logical(poststrat) || length(poststrat) != 1 || is.na(poststrat)) {
    stop("`poststrat` must be either `TRUE` or `FALSE`.", call. = FALSE)
  }
  poststrat_data <- if (poststrat) {
    buildPoststrat(ipums, benchmark = "ces", demographics = demographics,
                   cache_dir = cache_dir, ipums_api_key = ipums_api_key,
                   refresh = refresh)
  } else {
    NULL
  }

  files <- .dv.files("ces_data.rds", cache_dir, refresh)
  data <- .add.demographics(readRDS(files[["ces_data.rds"]]), demographics)
  last_year <- max(data$year)
  data <- dplyr::select(data, -dplyr::any_of("pres")) |>
    dplyr::left_join(.ces.pres(last_year), by = c("state", "year"))
  if (any(!is.finite(data$pres))) {
    stop("Presidential vote could not be matched to every CES state-year. Check the state and year identifiers in the downloaded CES data, then rerun `getCES()` with `refresh = TRUE`.",
         call. = FALSE)
  }

  out <- list(data = data,
              poststrat = poststrat_data)
  attr(out, "files") <- files

  out
}
