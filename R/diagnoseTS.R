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
#'
#' @return A named list containing `first_period`, `last_period`, `T`,
#'   `num_units`, `pi_bar`, `rho`, `nu_beta`, `nu_state`, `nu_group`, `lambda`,
#'   `sigma_state`, `p`, and `cv_h`. It also contains `sample_sizes`, a numeric
#'   vector whose names are the observed periods. `nu_beta` and `nu_group` are
#'   the stationary standard deviations of the period intercept and demographic
#'   group effects, respectively.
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
#' @importFrom rlang .data
#' @export

diagnoseTS <- function(data, outcome, time, unit, groups = NULL, predictors = NULL,
                       weight = NULL) {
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
