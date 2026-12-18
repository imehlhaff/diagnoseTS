#' Diagnose Features of a Repeated Cross-Sectional Time Series
#'
#' Fits a separate logistic regression in each period, uses
#' differences between observed and fitted unit-level logits to
#' construct residual unit series, and then calculates eleven
#' empirical characteristics of the time series:
#'
#' 1. unit temporal variation (`nu_unit`), the stationary standard
#' deviation of residual unit effects over time;
#' 2. temporal persistence (`rho`), the extent to which residual
#' unit differences carry forward between adjacent periods, along with the
#' corresponding persistence of the period intercept (`rho_beta`), the
#' dynamic group effects (`rho_group`), and the predictor coefficients
#' (`rho_gamma`);
#' 3. shock prevalence (`p`), where higher values indicate frequent
#' incremental changes and lower values indicate rarer, more abrupt
#' changes;
#' 4. aggregate variance share (`lambda`), the proportion of
#' temporal variance attributable to changes in the period
#' intercept shared by all units;
#' 5. average outcome prevalence (`pi_bar`), the weighted proportion
#' of observations for which the outcome equals \eqn{1};
#' 6. stable unit heterogeneity (`sigma_unit`), the standard
#' deviation across units in their stable residual effects;
#' 7. unit volatility heterogeneity (`cv_h`), the coefficient of
#' variation across units in their temporal innovation scales;
#' 8. predictor coefficients (`gamma`), the average over periods of each
#' unit-level predictor's coefficient;
#' 9. predictor coefficient variation (`nu_gamma`), the stationary standard
#' deviation of each coefficient around its over-time average;
#' 10. time-series length (`T`), the number of observed periods; and
#' 11. period-specific sample sizes (`sample_sizes`), the number of
#' complete observations used in each period's auxiliary regression.
#'
#' @param data Data frame containing individual binary observations.
#' @param outcome Character string naming the binary outcome column. Outcome may be numeric, logical, or a factor or character vector with
#'   values `"0"` and `"1"`.
#' @param time Character string naming the time-period column. Identifier must
#'   be numeric, `Date`, `POSIXct`, or an ordered factor whose levels give
#'   temporal order. Unevenly spaced observations are treated as equidistant, that is, no missing periods are allowed.
#' @param unit Character string naming the unit column.
#' @param groups Character vector naming categorical observation-level
#'   predictors. The default fits no group terms. A group variable
#'   with only one observed level in a period is omitted from that period.
#' @param predictors Character vector naming observed unit-level
#'   predictors. Numeric predictors are centered within each period
#'   at their mean across units, so the period intercept represents the level of
#'   an average unit. Factor, character, ordered factor, and logical predictors
#'   enter with sum-to-zero contrasts. The default uses no unit-level
#'   predictors.
#' @param standardize Logical scalar indicating whether to divide numeric
#'   predictors by their standard deviation across units within each period
#'   after centering.
#' @param weight Optional character string naming a sampling-weight
#'   column.
#' @param bootstrap Logical indicating whether to estimate uncertainty
#'   via bootstrapping.
#' @param reps Integer giving number of bootstrap iterations.
#' @param resample Character string. Can be one of: `"unit_period"`, `"period"`,
#'   `"unit"`, `"unstratified"`, or `"cluster"`. `"unit_period"` resamples
#'   observations within each unit-period combination. `"period"` preserves each
#'   period's total sample size while allowing unit sample sizes to vary.
#'   `"unit"` preserves each unit's total sample size while allowing
#'   period sample sizes to vary. `"unstratified"` preserves only the overall
#'   sample size. `"cluster"` resamples entire primary sampling units while
#'   retaining their observations as a block.
#' @param cluster Optional character string giving the primary-sampling-unit
#'   column. Required when `resample = "cluster"`.
#' @param strata Optional character vector giving the sampling-design strata
#'   within which observations should be resampled. The period column
#'   is added automatically unless `cluster_across_time = TRUE`.
#' @param cluster_across_time Logical indicating whether the same sampled
#'   clusters persist across periods. If `FALSE`, clusters are resampled
#'   independently within each period. If `TRUE`, each selected cluster retains
#'   all observed periods.
#' @param conf Numeric value between zero and one giving the confidence level
#'   for percentile intervals.
#' @param seed Optional integer giving the random seed. When `NULL`, draws come from the system RNG state.
#'
#' @return A named list of parameters and characteristics of the time series.
#'   In general, outputs can be passed directly to the matching arguments of
#'   [simulateTS()]. When `bootstrap = TRUE`, the list additionally
#'   contains `bootstrap`, whose `summary` element reports, for every
#'   diagnostic, the number of replicates in which it was defined
#'   (`n_valid`) and the bootstrap mean, estimated bias, standard error, and
#'   confidence interval calculated over those replicates. Diagnostics that are
#'   undefined, such as `nu_group`
#'   when `groups = NULL`, are omitted from `summary`. Predictor coefficients
#'   appear as `gamma[entry]` and `nu_gamma[entry]`. `draws` contains every
#'   replicate, with `NA` values for replicates that failed and for
#'   parameters a replicate could not estimate.
#'   `design` records resampling settings.
#'
#' @details
#' Unit temporal variation (`nu_unit`), temporal persistence (`rho`), and
#' stable unit heterogeneity (`sigma_unit`) are estimated jointly by maximum
#' likelihood. `rho` is bounded at \eqn{\pm 0.99}. When T is small or `rho` is large, bootstrap intervals
#' will widen to reflect uncertainty about the decomposition between stable and persistent components.
#' Observed unit proportions receive the Haldane-Anscombe continuity
#' correction to avoid infinite logits (Haldane 1956; Anscombe 1956).
#'
#' The aggregate, group, and predictor components each receive their own
#' persistence, estimated by a no-intercept AR(1) regression on the component's
#' mean-centered series: the period intercept (`rho_beta`), the group effects
#' pooled across all levels (`rho_group`), and the predictor coefficients
#' pooled across all entries (`rho_gamma`). Each is bounded at \eqn{\pm 0.99}
#' and converts that component's series to its stationary standard deviation
#' (`nu_beta`, `nu_group`, `nu_gamma`). `rho_group` is `NA` when
#' `groups = NULL`, and `rho_gamma` is `NA` when `predictors = NULL`. These
#' persistences can be passed to the matching arguments of [simulateTS()].
#'
#' Shock prevalence (`p`) and volatility heterogeneity (`cv_h`) are calculated
#' from fourth moments of the unit innovations. When T is small, moment
#' estimates can fall outside the admissible range and are capped at 1 or
#' 0 (`p`) or at 0 (`cv_h`).
#'
#' Every bootstrap replicate refits the period-specific logistic regressions
#' before reconstructing the unit residual series. The default
#' `"unit_period"` procedure treats the observed units and periods as fixed and
#' conditions on their realized sample sizes. The `"period"` procedure is
#' appropriate when observations are sampled independently within each period
#' and unit sample sizes are allowed to vary, including the possibility that
#' sparsely sampled units are absent from individual replicates.
#'
#' The `"unit_period"`, `"period"`, `"unit"`, and `"unstratified"` procedures
#' differ only in which sample sizes are treated as fixed.
#' `"unit_period"` fixes every unit-period sample size. `"period"` permits
#' sparsely sampled units to disappear from particular replicates, whereas
#' `"unit"` permits sparsely sampled periods to disappear within particular
#' units. `"unstratified"` permits both period and unit sample sizes to vary.
#' The appropriate choice depends on which allocations the original sampling
#' design fixed.
#'
#' The `"cluster"` procedure corresponds to designs that first sample primary
#' sampling units such as localities, schools, or organizations. It keeps the
#' observations within each selected primary sampling unit together as
#' one empirical block and captures uncertainty about which primary sampling
#' units were selected. This is the appropriate available procedure for the
#' cluster-sampled polling problem studied by Auslen (2024) when PSU and
#' sampling-stratum identifiers are available. Designs requiring replication
#' of additional sampling stages should instead use design-based replicate
#' weights or specialized software for complex sampling designs.
#'
#' By default, the cluster procedures resample primary sampling units
#' independently within each period and the sampling strata supplied through
#' `strata`. Set `cluster_across_time = TRUE` only when primary sampling units
#' persist across periods. In that case, a selected primary sampling unit brings
#' its complete observed temporal history into the replicate. Thus,
#' `cluster_across_time` determines whether cluster selection is independent
#' across periods or persistent over time.
#'
#' Clustered designs should use their actual sampling strata and primary
#' sampling units whenever those variables are available. The cluster
#' procedures retain the original sampling weights; they do not reconstruct
#' design-based replicate weights for unequal-probability or more complex
#' sampling designs.
#'
#' Time periods themselves are never resampled because their ordering defines
#' the adjacent-period transitions used to estimate temporal persistence. The
#' function likewise does not resample units as though they were
#' drawn from a hypothetical population of units.
#'
#' @references
#' Anscombe, F. J. 1956. "On Estimating Binomial Response Relations."
#' *Biometrika* 43(3-4): 461-464. \doi{10.1093/biomet/43.3-4.461}.
#'
#' Auslen, Michael. 2024. "Improving Subnational Opinion Estimation from
#' Cluster-Sampled Polls." *State Politics & Policy Quarterly* 24(4): 447-467.
#' \doi{10.1017/spq.2024.16}.
#'
#' Haldane, J. B. S. 1956. "The Estimation and Significance of the Logarithm
#' of a Ratio of Frequencies." *Annals of Human Genetics* 20(4): 309-311.
#' \doi{10.1111/j.1469-1809.1955.tb01285.x}.
#'
#' @examples
#' set.seed(123)
#' example_data <- tidyr::crossing(period = 1:5, unit = letters[1:4], person = 1:30) |>
#'   dplyr::mutate(group = rep(c("a", "b"), length.out = dplyr::n()),
#'                 x = rep(seq(-1, 1, length.out = 4), each = 30, times = 5),
#'                 y = stats::rbinom(dplyr::n(), 1,
#'                                   stats::plogis(-0.5 + 0.3*x + 0.1*period)))
#'
#' diagnoseTS(example_data, outcome = "y", time = "period", unit = "unit",
#'            groups = "group", predictors = "x")
#'
#' diagnoseTS(example_data, outcome = "y", time = "period", unit = "unit",
#'            groups = "group", predictors = "x", bootstrap = TRUE,
#'            reps = 5, seed = 123)
#'
#' @importFrom rlang .data
#' @export

diagnoseTS <- function(data, outcome, time, unit, groups = NULL, predictors = NULL,
                       standardize = FALSE, weight = NULL, bootstrap = FALSE, reps = 1000,
                       resample = c("unit_period", "period", "unit",
                                    "unstratified", "cluster"),
                       cluster = NULL, strata = NULL,
                       cluster_across_time = FALSE, conf = 0.95, seed = NULL) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }

  column_args <- c(outcome, time, unit, groups, predictors, weight)
  missing_columns <- setdiff(column_args, names(data))

  if (length(missing_columns) > 0) {
    stop("Columns not found in `data`: ", paste(missing_columns, collapse = ", "),
         call. = FALSE)
  }

  if (length(outcome) != 1 || length(time) != 1 || length(unit) != 1 ||
      (!is.null(weight) && length(weight) != 1)) {
    stop("Supply exactly one outcome, time, unit, and optional weight column.",
         call. = FALSE)
  }

  .check.time(data[[time]], time)
  data[[outcome]] <- .coerce.outcome(data[[outcome]], outcome)

  observed_periods <- unique(data[[time]][!is.na(data[[outcome]])])
  observed_periods <- observed_periods[!is.na(observed_periods)]
  period_count <- length(observed_periods)

  if (period_count < 3) {
    stop("Outcome `", outcome, "` is observed in ", period_count,
         " periods. At least three periods are required.",
         call. = FALSE)
  }

  #collect every data condition that warrants caution and report them together in one warning

  notes <- character()

  if (period_count == 3) {
    notes <- c(notes, "The outcome is observed in only three periods. Estimates of shock prevalence and volatility heterogeneity may be unstable.")
  }

  notes <- c(notes, .check.spacing(observed_periods))

  if (!is.logical(standardize) || length(standardize) != 1 ||
      is.na(standardize)) {
    stop("`standardize` must be either `TRUE` or `FALSE`.", call. = FALSE)
  }

  if (!is.logical(bootstrap) || length(bootstrap) != 1 || is.na(bootstrap)) {
    stop("`bootstrap` must be either `TRUE` or `FALSE`.", call. = FALSE)
  }

  result <- .diagnose.once(data, outcome, time, unit, groups, predictors,
                           standardize, weight)

  if (is.finite(result$p) && result$p %in% c(0, 1)) {
    notes <- c(notes, paste0("Shock prevalence (`p`) was truncated at ", result$p,
                             " because its moment estimate fell outside [0, 1], which is common in short series."))
  }

  if (is.finite(result$cv_h) && result$cv_h == 0) {
    notes <- c(notes, "Volatility heterogeneity (`cv_h`) was truncated at 0 because its moment estimate was negative, which is common in short series.")
  }

  if (bootstrap) {
    result$bootstrap <- .bootstrap.diagnostics(data, result, outcome, time, unit,
                                               groups, predictors, standardize,
                                               weight, reps,
                                               resample, cluster, strata,
                                               cluster_across_time, conf, seed)
    notes <- c(notes, attr(result$bootstrap, "notes"))
    attr(result$bootstrap, "notes") <- NULL
  }

  if (length(notes) > 0) {
    warning(paste(c("diagnoseTS() flagged the following:",
                    paste0("- ", notes)), collapse = "\n"),
            call. = FALSE)
  }

  result
}
