# diagnoseTS: Diagnose and Benchmark Time Series Characteristics

Calculates features of repeated cross-sectional binary outcomes that can affect the performance of dynamic measurement models. The package also supplies benchmark public opinion datasets for model evaluation.

## Installation

Once the package is released on CRAN, install the stable version with:

```r
install.packages("diagnoseTS")
library(diagnoseTS)
```

To install the development version from GitHub, first install `devtools` if necessary:

```r
install.packages("devtools")
```

Then, run the following code:

```r
devtools::install_github("imehlhaff/diagnoseTS")
```

## Citation

To cite `diagnoseTS` in publications and working papers, please use:

Mehlhaff, Isaac D. "Leveraging Time Series Information to Improve Small-Area Estimation," Working Paper (December 2026) [https://imehlhaff.net/assets/pdf/MRP.pdf](https://imehlhaff.net/assets/pdf/MRP.pdf).

For BibTeX users:

```
@unpublished{Mehlhaff2026,
  type = {Working {{Paper}}},
  title = {{{Leveraging Time Series Information}} to {{Improve Small-Area Estimation}}},
  author = {Mehlhaff, Isaac D.},
  year = {2026},
  month = dec,
  url = {https://imehlhaff.net/assets/pdf/MRP.pdf}
}
```

## Usage

### Obtaining IPUMS Data

Using the benchmark datasets for any type of model conducting poststratification requires the Census-based poststratification frame. Due to licensing restrictions, IPUMS USA data cannot be redistributed, so users must either supply their own IPUMS extract or an IPUMS API key that will allow the package to download the appropriate extract on the fly.

To construct the poststratification frame without a downloaded IPUMS extract: register for [IPUMS USA](https://usa.ipums.org/usa/), sign in, create an API key from the account page, and save it in the `IPUMS_API_KEY` environment variable. The `ipumsr` helper below writes the key to `.Renviron`:

```r
ipumsr::set_ipums_api_key("your-api-key", save = TRUE)
```

Then, restart R. With the key configured, you can omit `ipums` entirely:

```r
ces <- getCES()
simulation <- getSim("temporal_persistence")
```

On the first call, the package defines the extract and downloads it from IPUMS (note this can take at least several minutes), builds the poststratification frame, merges in presidential voting data, and caches both the source extract and aggregated frame. Subsequent calls reuse those cached files. `getCES()` requests all four reference samples. `getSim()` requests only the 2012–2016 ACS five-year sample, unless the larger CES extract is already cached and can be reused.

To create and download the extract manually:

1. Register for an [IPUMS USA](https://usa.ipums.org/usa/) account, sign in, and select **Get Data** and then **Select Data**.
2. Open **Select Samples**, clear the default selections, and select precisely these four U.S. samples: **2006 ACS**, **2007–2011 ACS 5-year**, **2012–2016 ACS 5-year**, and **2017–2021 ACS 5-year**. Do not select the corresponding PRCS samples or the 2011, 2016, or 2021 one-year ACS samples. This one extract is sufficient for both CES and simulated benchmarks.
3. Add `YEAR`, `MULTYEAR`, `STATEICP`, `PERWT`, `SEX`, `AGE`, `RACE`, `HISPAN`, and `EDUCD` to the data cart. `YEAR` and `PERWT` may already be included automatically; verify that all nine variables appear before submitting the extract.
4. Keep the default rectangular person-level data structure. Do not select any other modifications.
5. Submit the extract and wait for the completion email. Then, download the data as compressed Stata (`.dta.gz`, recommended), CSV (`.csv.gz`), SPSS (`.sav.gz`), or SAS (`.sas7bdat.gz`).
6. Pass the downloaded data-file path through the `ipums` argument of `getCES()`, `getSim()`, or `buildPoststrat()`. If you instead choose the fixed-width `.dat.gz` format, also download the DDI codebook from the extract page and leave the `.dat.gz` and `.xml` files together with their original common file stem.

### Diagnosing Time Series Characteristics

The main function accepts one binary outcome time series. Column names are supplied as character strings so calls can be constructed programmatically. The time column must be numeric, `Date`, `POSIXct`, or an ordered factor whose levels give the temporal order. Consecutive observed periods are treated as equidistant, that is, missing time periods are not allowed.

```r
library(diagnoseTS)

diagnostics <- diagnoseTS(data, outcome = "outcome", time = "period", unit = "unit",
                          groups = c("group_1", "group_2"),
                          predictors = "unit_predictor", weight = "weight")
```

Unit-level predictors may be numeric or categorical. Numeric predictors are centered within each period at their mean across units, so the period intercept represents the level of an average unit. Set `standardize = TRUE` to also divide them by their standard deviation across units. In general, outputs for parameter values can be passed directly to `simulateTS()`.

The named elements of `diagnostics` use the following shorthand notation to identify parameter values:

1. unit temporal variation (`nu_unit`), the stationary standard deviation of residual unit effects over time;
2. temporal persistence (`rho`), the extent to which residual unit differences carry forward between adjacent periods, along with the corresponding persistence of the period intercept (`rho_beta`), the dynamic group effects (`rho_group`), and the predictor coefficients (`rho_gamma`);
3. shock prevalence (`p`), where higher values indicate frequent incremental changes and lower values indicate rarer, more abrupt changes;
4. aggregate variance share (`lambda`), the proportion of temporal variance attributable to changes in the period intercept shared by all units;
5. average outcome prevalence (`pi_bar`), the weighted proportion of observations for which the outcome equals one;
6. stable unit heterogeneity (`sigma_unit`), the standard deviation across units in their stable residual effects;
7. unit volatility heterogeneity (`cv_h`), the coefficient of variation across units in their temporal innovation scales;
8. predictor coefficients (`gamma`), the average over periods of each unit-level predictor's coefficient;
9. predictor coefficient variation (`nu_gamma`), the stationary standard deviation of each coefficient around its over-time average;
10. time-series length (`T`), the number of observed periods; and
11. period-specific sample sizes (`sample_sizes`), the number of complete observations used in each period's auxiliary regression.

The output also reports the first and last observed periods, the number of units, and two additional temporal scales. `nu_beta` is the stationary standard deviation of the period intercept, while `nu_group` is the stationary standard deviation of the group effects.

`nu_unit`, `rho`, and `sigma_unit` are estimated jointly by maximum likelihood. `rho` is bounded at ±0.99 and is also used for `p` and `cv_h`. The period intercept, group effects, and predictor coefficients each receive their own persistence (`rho_beta`, `rho_group`, `rho_gamma`), estimated from the component's mean-centered series and bounded at ±0.99, which converts `nu_beta`, `nu_group`, and `nu_gamma` to the stationary scale. `rho_group` is `NA` without groups and `rho_gamma` is `NA` without predictors. When T is small or `rho` is large, bootstrap intervals widen to reflect uncertainty about the decomposition between stable and persistent components. Observed unit proportions receive the Haldane-Anscombe continuity correction to avoid infinite logits.

### Estimating Diagnostic Uncertainty

Set `bootstrap = TRUE` in `diagnoseTS()` to estimate uncertainty by resampling the underlying observations and rerunning the complete diagnostic procedure. The usual parameter estimates remain at the top level of the returned list. Its additional `bootstrap` element contains every bootstrap draw and a summary with bootstrap standard errors, bias estimates, and percentile confidence intervals. Each summary row also reports `n_valid`, the number of replicates in which that diagnostic could be calculated. A replicate can fail when resampling removes a unit, group level, or consecutive transition that the diagnostics require.

By default, observations are resampled within unit-period combinations, treating the observed units, periods, and unit-period sample sizes as fixed:

```r
uncertainty <- diagnoseTS(data, outcome = "outcome", time = "period",
                          unit = "unit",
                          groups = c("group_1", "group_2"),
                          predictors = "unit_predictor", weight = "weight",
                          bootstrap = TRUE, reps = 1000, seed = 123)
```

Use `resample = "period"` when observations were sampled independently within each period and unit sample sizes should vary across replicates. This procedure preserves the total sample size in every period but does not preserve the sample size of each unit. Sparsely sampled units can therefore disappear from particular period-level bootstrap samples. The default `resample = "unit_period"` avoids that problem by conditioning on the observed sample size in every unit-period.

The four observation-level procedures condition on different features of the observed sample:

| Setting | Sample sizes held fixed | Sample sizes allowed to vary |
|---|---|---|
| `resample = "unit_period"` | Every unit-period sample size | Composition of observations within unit-periods |
| `resample = "period"` | Every period sample size | Unit sample sizes within periods |
| `resample = "unit"` | Every unit sample size | Period sample sizes within units |
| `resample = "unstratified"` | Overall sample size only | Period and unit sample sizes |

Use the procedure corresponding to the allocations held fixed by the original sampling design. Period-stratified sampling can omit sparsely sampled units from individual periods; unit-stratified sampling can similarly omit sparsely sampled periods within individual units.

For cluster-sampled data, identify the primary sampling unit and the strata used to select it:

```r
uncertainty <- diagnoseTS(data, outcome = "outcome", time = "period",
                          unit = "unit", bootstrap = TRUE, reps = 1000,
                          resample = "cluster", cluster = "psu",
                          strata = c("stratum_1", "stratum_2"), seed = 123)
```

`resample = "cluster"` corresponds to a design that first samples primary sampling units such as localities, schools, or organizations. The bootstrap resamples those PSUs within the supplied sampling strata and keeps each PSU's observations together as an empirical block:

| Sampling design | Settings | Bootstrap interpretation |
|---|---|---|
| New PSUs are sampled in each period and their observations remain together as a block | `resample = "cluster"`, `cluster_across_time = FALSE` | Resamples PSU selection independently within every period |
| The same PSUs persist across periods and their observations remain together as a block | `resample = "cluster"`, `cluster_across_time = TRUE` | Resamples complete PSU histories |

This procedure addresses the central problem in Auslen's cluster-sampled polling application: estimates may depend heavily on which small number of localities happened to be selected. See Michael Auslen, ["Improving Subnational Opinion Estimation from Cluster-Sampled Polls"](https://doi.org/10.1017/spq.2024.16), *State Politics & Policy Quarterly* 24(4): 447-467. Designs that need to reproduce additional sampling stages, unequal selection probabilities, or finite-population corrections should instead use published replicate weights or specialized software for complex sampling designs.

`cluster_across_time` determines whether PSU selection is independent across periods or whether the same selected PSUs persist over time. Cluster resampling requires the sampling-design variables themselves. Sampling weights alone cannot recover uncertainty from unobserved clustering.

### Generating New Benchmark Series

The simulated benchmark datasets retrieved by `getSim()` provide the benefit of comparability across proposed models and continuity in research agendas. But researchers may wish to generate custom benchmarks that adhere to certain features. `simulateTS()` generates repeated-cross-sectional binary time series using the same data-generating process as the simulated benchmarks. Its main arguments correspond directly to the features returned by `diagnoseTS()`: `nu_unit`, `rho`, `rho_beta`, `rho_group`, `rho_gamma`, `p`, `lambda`, `pi_bar`, `sigma_unit`, `cv_h`, `gamma`, `nu_gamma`, `T`, and `sample_sizes`. `rho` governs the unit paths; `rho_beta`, `rho_group`, and `rho_gamma` govern the aggregate intercept, group, and predictor-coefficient paths and default to `rho`. Defaults use simple midpoint values rather than the paper's empirical calibration.

When no population is supplied, `simulateTS()` uses the 2012--2016 ACS five-year sample, which is identical to the population used in the benchmarks retrieved by `getSim()`:

```r
simulation <- simulateTS(ipums = "~/ipums/usa_00001.dta.gz")

sample <- simulation$data[[1]]$sample
truth <- simulation$data[[1]]$pop_truth
poststrat <- simulation$poststrat
```

The sample and `pop_truth` identify units and periods with columns `unit` and `period`. Use `samp_id` to select one draw, or change `replicates` when fewer or more repeated samples are needed.

```r
first_sample <- dplyr::filter(sample, samp_id == 1)
```

Users may instead specify their own population containing arbitrary unit identifiers and group variables. One or more unit-level predictors, numeric or categorical, may also be supplied, each taking one value within every unit. When they are omitted, `simulateTS()` tries to use the presidential-vote predictor for units identified by U.S. state abbreviations, or otherwise assigns a value of zero.

```r
population <- tidyr::crossing(region = c("a", "b", "c"),
                              sex = c("female", "male")) |>
  dplyr::mutate(population = c(600, 550, 400, 450, 300, 200),
                predictor = rep(c(-1, 0, 1), each = 2))

simulation <- simulateTS(rho = 0.7, p = 0.4, pi_bar = 0.35,
                         T = 5, sample_sizes = c(500, 750, 1000, 1250, 1500),
                         replicates = 10, population = population,
                         groups = "sex", unit = "region",
                         population_count = "population",
                         predictor = "predictor")
```

`lambda` and `nu_unit` are the only two parameters that cannot vary independently, as they jointly determine the variance of the over-time innovations. When the user specifies only `lambda`, `simulateTS()` holds total temporal variance constant and reallocates it between the two components. When the user specifies `nu_unit`, it derives the aggregate temporal scale needed to obtain the requested `lambda`. Consequently, `lambda = 1` requires `nu_unit = 0`.

Note that these parameters define the population data-generating process. Except for exact design elements like sample size or time series length, diagnostics calculated from any finite sample will vary around the specified values because temporal changes and binary outcomes retain a stochastic element. The standard Census demographic categories receive rounded CES-calibrated stable effects. Unrecognized categories in a manually specified population receive stable effects of zero but retain the default level of dynamic group variation.

## Retrieving Benchmark Data

Due to their size, both CES and simulated time series benchmarks are stored in Harvard Dataverse. The repository address and publication version are configured internally and require no user input.

`getCES()` downloads the cleaned CES benchmark data, then constructs its poststratification frame locally:

```r
ces <- getCES(ipums = "~/ipums/usa_00001.dta.gz")

survey <- ces$data
poststrat <- ces$poststrat
```

CES outcome columns use the common-variable names in the CES cumulative file except for `abortion` and `lgbt`, which are harmonized time series constructed from multiple survey items. The returned respondent data are the exact input used before outcome-specific aggregation to grouped-binomial counts and contain the state-year presidential-vote predictor.

By default, demographic cells are defined by `sex_race`, `age`, and `educ`. Users may instead select any combination of: `sex`, `race`, `sex_race`, `age`, and `educ`. An empty vector, `groups = character()`, produces state-only cells. For example:

```r
ces <- getCES(ipums = "~/ipums/usa_00001.dta.gz", groups = c("sex", "age"))
```

The poststratification frame contains the Census-derived state-year-demographic cells, presidential vote share, and within-state population weights. The simulation frame instead uses the generic column names expected by `simulateTS()`: `unit`, `count`, `within_unit_weight`, and `overall_weight`. `buildPoststrat()` can also construct either frame directly when the Dataverse inputs are not needed:

```r
ces_poststrat <- buildPoststrat("~/ipums/usa_00001.dta.gz", benchmark = "ces")

sim_poststrat <- buildPoststrat("~/ipums/usa_00001.dta.gz", benchmark = "simulation")
```

When poststratification is not needed, set `poststrat = FALSE`. The benchmark data are still downloaded and include the presidential-vote predictor, but the function neither requests IPUMS data nor constructs a population frame:

```r
ces <- getCES(poststrat = FALSE)
simulation <- getSim("temporal_persistence", poststrat = FALSE)
```

`getSim()` accepts a descriptive analysis name. IPUMS extracts are handled the same as in `getCES()`:

```r
persistence <- getSim("temporal_persistence", ipums = "~/ipums/usa_00001.dta.gz")

persistence$design
condition <- persistence$data[[1]]
sample <- condition$sample
poststrat <- persistence$poststrat
```

The accepted analysis names are:

- `temporal_persistence`
- `aggregate_variance_share`
- `unit_volatility`
- `abruptness`
- `outcome_prevalence`
- `unit_heterogeneity`
- `volatility_heterogeneity`
- `time_series_length`
- `sample_size`

`getSim()` loads all simulation conditions for the selected analysis, constructs the poststratification frame, and returns immediately usable grouped-binomial samples. For `time_series_length`, it constructs separate samples containing periods 1 through each endpoint. For `sample_size`, it constructs separate samples with each target-period sample size and full samples in all later periods. The five expanded time-series-length samples occupy about 262 MB, the five expanded sample-size samples occupy about 418 MB, and the five-condition analyses occupy about 437 MB after construction. Temporary transformations and parallel model workers require additional memory.

Downloaded files remain in the user's private cache at `tools::R_user_dir("diagnoseTS", "data")`, or whatever local path is specified using the `cache_dir` argument to `buildPoststrat()`, `getCES()`, or `getSim()`. Set `refresh = TRUE` to overwrite cached files by redownloading and reconstructing the frame(s). Users are responsible for complying with the [IPUMS terms of use](https://www.ipums.org/about/terms).
