#' CES State-Year Benchmark Estimates
#'
#' Disaggregated full-sample Cooperative Election Study means for 29 policy
#' issues. Rows are issue-state-years. Provides estimates that are both
#' unweighted and weighted using CES-provided sampling weights.
#'
#' @format A tibble with 20,910 rows and 7 variables:
#' \describe{
#'   \item{issue}{Variable identifier. Harmonized abortion-access and same-sex
#' marriage series are named `abortion` and `lgbt`. All others follow CES
#' naming conventions.}
#'   \item{issue_label}{Issue description.}
#'   \item{state}{State abbreviation.}
#'   \item{year}{Survey year.}
#'   \item{estimate}{Disaggregated issue-state-year benchmark estimate.}
#'   \item{n_resp}{Number of issue-state-year respondents.}
#'   \item{weighted}{Binary indicator equal to \eqn{1} when `estimate` uses CES weights and \eqn{0} otherwise.}
#' }
#' @source Dagonel, Angelo, 2023, "Cumulative CES Policy Preferences",
#' doi:10.7910/DVN/OSXDQO, Harvard Dataverse, V3.
"ces_benchmark"

#' State presidential vote share
#'
#' State-level Republican share of two-party presidential vote for elections from
#' 2004 through 2020. CES benchmark uses the most recent election available in each
#' state-year. Simulation benchmark averages the five elections within each state and
#' standardizes across states.
#'
#' @format A tibble with 255 rows and 3 variables:
#' \describe{
#'   \item{state}{State abbreviation.}
#'   \item{year}{Presidential election year.}
#'   \item{republican_share}{Republican share of two-party presidential vote.}
#' }
"pres_vote"
