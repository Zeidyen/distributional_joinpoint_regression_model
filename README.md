# djoinpoint

Distributional joinpoint regression for population health surveillance, in R.

Joinpoint regression, as in the NCI Joinpoint software, models the trend of one number per year,
usually a mean or the prevalence above a threshold. It cannot tell whether a trend changed in the
typical value or in the tails of the distribution. `djoinpoint` summarises each year's distribution
by three features and gives each feature its own joinpoint model:

| Feature  | Definition                       | A positive trend means                               |
|----------|----------------------------------|------------------------------------------------------|
| `median` | log median                       | the typical value is rising                          |
| `upper`  | log(upper percentile / median)   | the upper tail is pulling away from the median       |
| `lower`  | log(median / lower percentile)   | the lower tail is pulling away from the median       |

For each feature you get the usual Joinpoint outputs: the joinpoint years, the annual percent
change (APC) in each segment, and average annual percent changes (AAPCs), all with 95% intervals.

> **Status:** development version 0.1.0. Fitting from a table of yearly features, and plotting
> the fits, work and are validated. Computing the features from survey microdata
> (`dj_features()`), the common-joinpoint test and group comparisons are being added.

## Installation

```r
# install.packages("remotes")
remotes::install_github("Zeidyen/distributional_joinpoint_regression_model")
```

The package needs R 4.1 or later and the `survey` package.

## Example

Adult body mass index in the US Behavioral Risk Factor Surveillance System (BRFSS), 1995–2024,
age-standardised. The data are bundled with the package.

```r
library(djoinpoint)

ft  <- dj_features_table(brfss_bmi)
fit <- dj_fit(ft, steps = 2011, seed = 1)
summary(fit)
```

```text
Distributional joinpoint regression (intervals allow for AR(1) year effects with rho = 0.45)

lower  [joinpoints: none; dispersion 1.61]
 period         estimate 95% CI
 1995-2024      +0.172   (+0.156, +0.189)
 AAPC 1995-2024 +0.172   (+0.156, +0.189)
 AAPC 2015-2024 +0.172   (+0.156, +0.189)

median  [joinpoints: 2005 (2003-2007); dispersion 3.19]
 period         estimate 95% CI
 1995-2005      +0.464   (+0.420, +0.517)
 2005-2024      +0.249   (+0.221, +0.274)
 AAPC 1995-2024 +0.323   (+0.306, +0.339)
 AAPC 2015-2024 +0.249   (+0.221, +0.274)

upper  [joinpoints: 2003 (1999-2012); dispersion 0.92]
 period         estimate 95% CI
 1995-2003      +0.704   (+0.489, +1.188)
 2003-2024      +0.269   (+0.168, +0.347)
 AAPC 1995-2024 +0.389   (+0.330, +0.451)
 AAPC 2015-2024 +0.269   (+0.168, +0.347)
```

Estimates are percent per year. Median BMI growth slowed in 2005, from 0.46% to 0.25% a year.
The upper tail (99th percentile relative to the median) pulled away fastest before 2003 and more
slowly after. The lower tail widened at a steady 0.17% a year with no joinpoint.

```r
plot(fit, xlab = "Survey year")
```

![Joinpoint fits for the median and both tails of adult BMI, BRFSS 1995-2024](man/figures/README-brfss.png)

Each panel shows the yearly estimates with 95% sampling intervals, the fitted joinpoint model, a
95% band for the fitted trend, and the joinpoint years. The dashed line marks the 2011 step.

`steps = 2011` adds a fixed step for the 2011 change in BRFSS weighting and sampling, so that it
is not mistaken for a change in trend. To save the results, `dj_table(fit)` returns one data frame
with estimates, parametric and bootstrap intervals, p-values and joinpoints, ready for
`write.csv()`.

## Your own data

Build a table with one row per year and feature, then pass it to `dj_features_table()`:

```r
ft <- dj_features_table(my_table, period = "year", feature = "feature",
                        estimate = "estimate", se = "se")
fit <- dj_fit(ft)
```

Estimates must be on the log scale (log median, log of the percentile ratios), so that slopes are
growth rates. The standard errors should be design-based. Any set of features can be used; they
do not have to be named `median`, `upper` and `lower`.

## Main options of `dj_fit()`

| Argument | Default | Meaning |
|---|---|---|
| `kmax`   | 3     | largest number of joinpoints per feature |
| `gap`    | 3     | minimum number of years between joinpoints and from the ends of the series |
| `steps`  | none  | years of known breaks in the series (e.g. a change in survey method), fitted as fixed steps |
| `rho`    | 0.45  | upper bound for year-to-year autocorrelation used in intervals; `rho = 0` assumes independent years, as Joinpoint does by default |
| `ranges` | whole series and last 10 years | periods for AAPCs, as a list of `c(start, end)` |
| `nperm`  | 4999  | permutations per test when choosing the number of joinpoints |
| `nboot`  | 999   | bootstrap replicates for intervals |
| `seed`   | none  | random seed, for reproducible results |

## Method in brief

- Each feature is fitted by weighted least squares with weights 1/SE² and a dispersion factor for
  variation between years beyond sampling error.
- The number of joinpoints is chosen by the sequential permutation tests of Kim et al. (2000),
  assuming independent years, over all joinpoint sets on whole years.
- Intervals for APCs, AAPCs and joinpoint years come from a residual bootstrap that re-estimates
  the joinpoints in each replicate, as in the Joinpoint software (Kim et al. 2022), alongside
  parametric t intervals.
- By default the intervals allow for serially correlated year effects. The model is whitened by
  a Prais–Winsten transform at `rho = 0.45`, an upper bound for the autocorrelation. Year effects
  in large surveys are often correlated from one year to the next, and the autocorrelation cannot
  be estimated reliably from 30 points. In simulation, fixing it at an upper bound kept tests and
  intervals close to their nominal error rates, at the cost of power and wider intervals.

## Bundled data

| Dataset | Contents |
|---|---|
| `brfss_bmi`      | US adult BMI features, BRFSS 1995–2024, age-standardised |
| `brfss_bmi_sex`  | the same for men and women separately |
| `birthweight_us` | US singleton birth-weight features, natality files 1985–2025 |

The data are derived from public CDC and NCHS files; see `?brfss_bmi` and `?birthweight_us`.

## Validation

The fitting engine reproduces, to within 1e-8, the independent Python implementation used for the
paper: residual sums of squares for every joinpoint set, the selected joinpoints, dispersion
factors and APC/AAPC estimates with parametric intervals, with and without the autocorrelation
correction. The checks are in `tests/`.

## Citation

Anafo AY, Odoi B. Distributional joinpoint regression for population health surveillance.
Manuscript in preparation.

## References

Kim HJ, Fay MP, Feuer EJ, Midthune DN (2000). Permutation tests for joinpoint regression with
applications to cancer rates. *Statistics in Medicine* 19:335–351.

Kim HJ, Chen HS, Byrne J, Wheeler B, Feuer EJ (2022). Twenty years since Joinpoint 1.0: two
major enhancements, their justification, and impact. *Statistics in Medicine* 41:3102–3130.

Clegg LX, Hankey BF, Tiwari R, Feuer EJ, Edwards BK (2009). Estimating average annual per cent
change in trend analysis. *Statistics in Medicine* 28:3670–3682.

## License

GPL (>= 3)
