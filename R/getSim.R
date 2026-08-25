#' Download Simulated Benchmark Inputs
#'
#' Downloads simulated time series data for selected analyses and, when
#' requested, constructs the corresponding poststratification frame from an
#' IPUMS USA extract.
#'
#' @param simulation Character string selecting one simulation analysis. Valid
#'   values are `"temporal_persistence"`, `"national_variance_share"`,
#'   `"state_volatility"`, `"abruptness"`, `"outcome_prevalence"`,
#'   `"state_heterogeneity"`, `"volatility_heterogeneity"`,
#'   `"time_series_length"`, or `"sample_size"`.
#' @param poststrat Logical. Whether to construct and return the IPUMS-based
#'   poststratification frame. Set to `FALSE` when using a model that does not
#'   require poststratification.
#' @param ipums Optional path to a manually downloaded IPUMS USA data file. See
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
#' @return A list containing `simulation`, `parameter`, `design`, `data`,
#'   `poststrat`, `files`, and `catalog_file`. `data` is a named list, where every
#'   element contains a grouped-binomial `survey`, the corresponding `pop_truth`,
#'   the relevant `latent_par`, and its one-row `design` record. The shared
#'   `poststrat` frame is returned once at the top level, or is `NULL` when
#'   `poststrat = FALSE`. See [buildPoststrat()] for the required IPUMS variables
#'   and 2016 reference sample. `files` records the cached condition files, while
#'   `catalog_file` records the cached simulation catalog.
#'
#' @examples
#' \dontrun{
#' persistence <- getSim("temporal_persistence", ipums = "~/ipums/usa_00001.dta.gz")
#' persistence$design
#' first_condition <- persistence$data[[1]]
#' simulation_without_poststrat <- getSim("temporal_persistence", poststrat = FALSE)
#' }
#'
#' @export

getSim <- function(simulation, poststrat = TRUE, ipums = NULL,
                   demographics = c("sex_race", "age", "educ"),
                   ipums_api_key = Sys.getenv("IPUMS_API_KEY", unset = ""),
                   cache_dir = tools::R_user_dir("diagnoseTS", "data"),
                   refresh = FALSE) {
  simulation <- match.arg(simulation, .sim.types())
  if (!is.logical(poststrat) || length(poststrat) != 1 || is.na(poststrat)) {
    stop("`poststrat` must be either `TRUE` or `FALSE`.", call. = FALSE)
  }
  poststrat_data <- if (poststrat) {
    buildPoststrat(ipums, benchmark = "simulation", demographics = demographics,
                   cache_dir = cache_dir, ipums_api_key = ipums_api_key,
                   refresh = refresh)
  } else {
    NULL
  }

  common <- .dv.files("simulation_catalog.rds", cache_dir, refresh)
  catalog <- readRDS(common[["simulation_catalog.rds"]])
  design <- catalog[catalog$simulation == simulation, , drop = FALSE]

  if (nrow(design) == 0) {
    stop("Simulation `", simulation, "` could not be found. Rerun `getSim()` with `refresh = TRUE`. If the problem persists, update diagnoseTS and try again.",
         call. = FALSE)
  }

  filenames <- unique(design$file)
  files <- .dv.files(filenames, cache_dir, refresh)
  conditions <- lapply(files, readRDS)
  names(conditions) <- basename(files)

  data <- lapply(seq_len(nrow(design)), function(i) {
    point <- design[i, , drop = FALSE]
    out <- .sim.point(conditions[[point$file[[1]]]], point)
    out$survey <- .add.demographics(out$survey, demographics)
    out
  })

  point_names <- paste0(design$parameter, "_",
                        format(design$value, trim = TRUE, scientific = FALSE,
                               digits = 15))

  names(data) <- make.unique(point_names)
  out <- list(simulation = simulation,
              parameter = unique(design$parameter),
              design = design,
              data = data,
              poststrat = poststrat_data,
              files = files,
              catalog_file = common[["simulation_catalog.rds"]])

  out
}
