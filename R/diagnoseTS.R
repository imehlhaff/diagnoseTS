#' Diagnose Features of a Repeated Cross-Sectional Time Series
#'
#' Fits a separate logistic regression in each period, uses
#' differences between observed and fitted unit-level logits to
#' construct residual unit series, and then calculates nine
#' empirical characteristics of the time series:
#'
#' 1. state temporal variation (`nu_state`), the stationary standard
#' deviation of residual unit effects over time;
#' 2. temporal persistence (`rho`), the extent to which residual
#' unit differences carry forward between adjacent periods;
#' 3. shock prevalence (`p`), where higher values indicate frequent
#' incremental changes and lower values indicate rarer, more abrupt
#' changes;
#' 4. national variance share (`lambda`), the proportion of
#' temporal variance attributable to changes in the period
#' intercept;
#' 5. average outcome prevalence (`pi_bar`), the weighted proportion
#' of observations for which the outcome equals \eqn{1};
#' 6. stable unit heterogeneity (`sigma_state`), the standard
#' deviation across units in their mean residual effects;
#' 7. unit volatility heterogeneity (`cv_h`), the coefficient of
#' variation across units in their temporal innovation scales;
#' 8. time-series length (`T`), the number of observed periods; and
#' 9. period-specific sample sizes (`sample_sizes`), the number of
#' complete observations used in each period's auxiliary regression.
#'
#' @param data Data frame containing individual binary responses.
#' @param outcome Character string naming the binary outcome column.
#' @param time Character string naming the time-period column.
#' @param unit Character string naming the geographic unit column.
#' @param groups Character vector naming categorical individual-level
#'   predictors. The default fits no group terms.
#' @param predictors Character vector naming observed geographic
#'   unit-level predictors. Numeric predictors should be centered if
#'   the period intercept is to represent an average national level.
#'   The default uses no unit-level predictors.
#' @param weight Optional character string naming a sampling-weight
#'   column.
#' @param bootstrap Logical indicating whether to estimate uncertainty
#'   via bootstrapping.
#' @param reps Integer giving number of bootstrap iterations.
#' @param resample Character string. Can be one of: `"unit_period"`, `"period"`,
#'   `"unit"`, `"unstratified"`, or `"cluster"`. `"unit_period"` resamples
#'   respondents within each unit-period combination. `"period"` preserves each
#'   period's total sample size while allowing unit sample sizes to vary.
#'   `"unit"` preserves each geographic unit's total sample size while allowing
#'   period sample sizes to vary. `"unstratified"` preserves only the overall
#'   sample size. `"cluster"` resamples entire primary sampling units while
#'   retaining their observed respondents as a block.
#' @param cluster Optional character string giving the primary-sampling-unit
#'   column. Required when `resample = "cluster"`.
#' @param strata Optional character vector giving the survey-design strata
#'   within which observations should be resampled. The period column
#'   is added automatically unless `cluster_across_time = TRUE`.
#' @param cluster_across_time Logical indicating whether the same sampled
#'   clusters persist across periods. If `FALSE`, clusters are resampled
#'   independently within each period. If `TRUE`, each selected cluster retains
#'   all observed periods.
#' @param conf Numeric value between zero and one giving the confidence level
#'   for percentile intervals.
#' @param seed Optional integer to override system seed.
#'
#' @return A named list containing `first_period`, `last_period`, `T`,
#'   `num_units`, `pi_bar`, `rho`, `nu_beta`, `nu_state`, `nu_group`, `lambda`,
#'   `sigma_state`, `p`, and `cv_h`. It also contains `sample_sizes`, a numeric
#'   vector whose names are the observed periods. `nu_beta` and `nu_group` are
#'   the stationary standard deviations of the period intercept and demographic
#'   group effects, respectively. When `bootstrap = TRUE`, the list additionally
#'   contains `bootstrap`, whose `summary` element reports the bootstrap mean,
#'   estimated bias, standard error, and percentile interval for every
#'   stochastic diagnostic; `draws` contains every replicate; and `design`
#'   records the resampling settings.
#'
#' @details
#' Every bootstrap replicate refits the period-specific logistic regressions
#' before reconstructing the unit residual series. The default
#' `"unit_period"` procedure treats the observed units and periods as fixed and
#' conditions on their realized sample sizes. The `"period"` procedure is
#' appropriate when respondents are sampled independently within each wave and
#' geographic sample sizes are allowed to vary, including the possibility that
#' sparsely sampled units are absent from individual replicates.
#'
#' The `"unit_period"`, `"period"`, `"unit"`, and `"unstratified"` procedures
#' differ only in which respondent sample sizes are treated as fixed.
#' `"unit_period"` fixes every unit-period sample size. `"period"` permits
#' sparsely sampled units to disappear from particular replicates, whereas
#' `"unit"` permits sparsely sampled periods to disappear within particular
#' units. `"unstratified"` permits both period and unit sample sizes to vary.
#' The appropriate choice depends on which allocations the original sampling
#' design fixed.
#'
#' The `"cluster"` procedure corresponds to surveys that first sample primary
#' sampling units such as localities, neighborhoods, or schools. It keeps the
#' observed respondents within each selected primary sampling unit together as
#' one empirical block and captures uncertainty about which primary sampling
#' units were selected. This is the appropriate available procedure for the
#' cluster-sampled polling problem studied by Auslen (2024) when PSU and
#' sampling-stratum identifiers are available. Surveys requiring replication
#' of additional sampling stages should instead use design-based replicate
#' weights or specialized survey software.
#'
#' By default, the cluster procedures resample primary sampling units
#' independently within each period and the sampling strata supplied through
#' `strata`. Set `cluster_across_time = TRUE` only when primary sampling units
#' persist across periods. In that case, a selected primary sampling unit brings
#' its complete observed temporal history into the replicate. Thus,
#' `cluster_across_time` determines whether cluster selection is independent
#' across periods or persistent over time.
#'
#' Clustered surveys should use their actual sampling strata and primary
#' sampling units whenever those variables are available. The cluster
#' procedures retain the original survey weights; they do not reconstruct
#' design-based replicate weights for unequal-probability or more complex
#' survey designs.
#'
#' Time periods themselves are never resampled because their ordering defines
#' the adjacent-period transitions used to estimate temporal persistence. The
#' function likewise does not resample geographic units as though they were
#' drawn from a hypothetical population of units.
#'
#' @references
#' Auslen, Michael. 2024. "Improving Subnational Opinion Estimation from
#' Cluster-Sampled Polls." *State Politics & Policy Quarterly* 24(4): 447-467.
#' \doi{10.1017/spq.2024.16}.
#'
#' @examples
#' set.seed(123)
#' example_data <- tidyr::crossing(year = 1:5, state = letters[1:4], person = 1:30) |>
#'   dplyr::mutate(group = rep(c("a", "b"), length.out = dplyr::n()),
#'                 x = rep(seq(-1, 1, length.out = 4), each = 30, times = 5),
#'                 y = stats::rbinom(dplyr::n(), 1,
#'                                   stats::plogis(-0.5 + 0.3*x + 0.1*year)))
#'
#' diagnoseTS(example_data, outcome = "y", time = "year", unit = "state",
#'            groups = "group", predictors = "x")
#'
#' diagnoseTS(example_data, outcome = "y", time = "year", unit = "state",
#'            groups = "group", predictors = "x", bootstrap = TRUE,
#'            reps = 5, seed = 123)
#'
#' @importFrom rlang .data
#' @export

diagnoseTS <- function(data, outcome, time, unit, groups = NULL, predictors = NULL,
                       weight = NULL, bootstrap = FALSE, reps = 1000,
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

  period_count <- sum(!is.na(unique(data[[time]][!is.na(data[[outcome]])])))

  if (period_count < 3) {
    stop("Outcome `", outcome, "` is observed in ", period_count,
         " periods. At least three periods are required.",
         call. = FALSE)
  }

  if (period_count == 3) {
    warning("The outcome is observed in only three periods. Estimates of shock prevalence and volatility heterogeneity may be unstable.",
            call. = FALSE)
  }

  if (!is.logical(bootstrap) || length(bootstrap) != 1 || is.na(bootstrap)) {
    stop("`bootstrap` must be either `TRUE` or `FALSE`.", call. = FALSE)
  }

  result <- .diagnose.once(data, outcome, time, unit, groups, predictors, weight)

  if (!bootstrap) {
    return(result)
  }

  result$bootstrap <- .bootstrap.diagnostics(data, result, outcome, time, unit,
                                             groups, predictors, weight, reps,
                                             resample, cluster, strata,
                                             cluster_across_time, conf, seed)
  result
}
