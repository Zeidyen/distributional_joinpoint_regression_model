# djoinpoint: design (agreed 18 Dec 2026)

An R package for distributional joinpoint regression (Anafo & Odoi, *Distributional joinpoint
regression for population health surveillance*). Audience: surveillance statisticians,
epidemiologists and national health agencies who use NCI Joinpoint and R's `survey` package.

Decisions agreed with the user:
- R first; Python later only if asked.
- Version 1 accepts individual-level survey data as well as yearly summary tables.

## Workflow and API (version 1)

```r
library(djoinpoint); library(survey)
des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~wt, data = brfss, nest = TRUE)

ft  <- dj_features(des, ~bmi, period = ~year,
                   probs = c(lower = 0.10, median = 0.50, upper = 0.90),
                   standardise = dj_standard(~agegrp + sex, reference = 2000))   # optional
fit <- dj_fit(ft, kmax = 3, steps = 2011, rho = 0.45)        # joinpoints per feature
summary(fit); plot(fit); dj_table(fit)                         # NCI-style output
dj_common_test(fit, "median", "upper")                         # do two features share a turning point?
dj_compare_groups(ft_men, ft_women, "median")                  # gap trend, parallelism, common joinpoint
```

| Function | Input | Output |
|---|---|---|
| `dj_features()` | a `survey.design` object (or a data frame plus optional weights for census data), outcome formula, period formula | `dj_features`: per period, the log median, log(upper/median) and log(median/lower), with design-based SEs and their within-period covariance |
| `dj_features_table()` | a user's own yearly table (period, feature, estimate, se) | `dj_features`, for agencies holding aggregates only |
| `dj_standard()` | cell formula plus reference shares or a reference period | spec for direct standardisation of the whole distribution (weights rescaled within cells) |
| `dj_fit()` | `dj_features` | `dj_fit`: one joinpoint model per feature (number chosen by Kim et al. permutation tests), APC/AAPC with parametric and bootstrap intervals, joinpoint-year intervals |
| `dj_common_test()` | `dj_fit` plus two feature names | `dj_test`: multi-joinpoint common-joinpoint test (joint permutation), p-value, separate and restricted joinpoints |
| `dj_compare_groups()` | two `dj_features` (disjoint groups) | `dj_groups`: difference-series trend, parallelism test, common-joinpoint test |
| `summary`, `print`, `plot`, `dj_table` | any of the above | tables in NCI Joinpoint style; base-graphics figures as in the paper; data frames for export |

## Methods (ported from the validated Python engine, jp_engine.py)

- **Features.**
  - Weighted quantile $Q(\lambda) = \inf\{y: F(y) \ge \lambda\}$.
  - Woodruff linearisation: influence values $-\hat D(\lambda)\, w_i\{1(y_i \le Q) - \lambda\}/\sum w$, with $\hat D$ from the difference quotient at $\Delta = \min(1.96\,\mathrm{SE}\{F\}, \lambda/2, (1-\lambda)/2)$.
  - Influence values are zero outside each period, and their joint design covariance comes from `survey::svytotal()` on the full design. That gives the domain covariance and handles strata, clusters, finite-population correction and lonely PSUs as `survey` does.
  - Features are contrasts of the log quantiles.
- **Joinpoint model.**
  - WLS with weights $1/s_t^2$ and dispersion $\phi$.
  - Fixed steps; joinpoints on whole periods from the 3rd to the 4th-last, at least 3 apart; `kmax = 3`.
  - Exhaustive grid search with base columns projected out, so each set needs only a $k \times k$ inverse.
- **Selection.** Kim et al. (2000) sequential min-vs-max permutation tests at $\alpha/(k_{\max}-k_a)$.
- **Inference.**
  - APC and AAPC (Clegg 2009) with t intervals and residual-bootstrap intervals (joinpoints re-estimated with k fixed).
  - **Default `rho = 0.45`: Prais–Winsten whitening at an upper bound for year-to-year autocorrelation**, the paper's primary inference. `rho = 0` reproduces the independence (NCI default) analysis.
- **Common-joinpoint test.** Statistic (10) of the paper; joint permutation of the restricted residuals; whitened at `rho`; 1,999 permutations by default.
- **Groups.** Difference series (zero covariance between groups by default), parallelism permutation test, gap trend.

## Defaults

- `probs = c(0.10, 0.50, 0.90)`. Outer percentiles (0.05/0.95, 0.01/0.99) are recommended when samples allow.
- `kmax = 3`, `gap = 3`, `rho = 0.45`, `alpha = 0.05`.
- Permutations: 4,999 for selection (raised from 499 on 19 Dec 2026, so that selection depends less on the seed), 1,999 for the common test. Bootstrap: 999.
- A `seed` argument on every stochastic function, for reproducible results.

## Implementation

- Pure R: no compiled code, so it installs anywhere and passes CRAN easily.
- Imports: `survey`, `stats`, `graphics`. Suggests: `testthat`, `knitr`, `rmarkdown`.
- The grid search loops over joinpoint sets (at most ~5,500 for T = 41) with matrix operations across permutations. That is fast enough without C++. Revisit only if profiling says so.
- Plain base-graphics plots, matching the paper's figures.

## Validation (before any release)

1. **Deterministic parts must match the Python engine to about 1e-8**, on the paper's BRFSS and birth-weight feature series:
   - residual sums of squares for every joinpoint set, best sets for each k, $\phi$;
   - APC/AAPC estimates and parametric intervals at rho = 0 and 0.45;
   - the restricted and separate fits of the common-joinpoint test.
2. **Stochastic parts must agree within Monte Carlo error** with large numbers of replicates:
   - selected numbers of joinpoints;
   - permutation p-values;
   - bootstrap intervals.
3. **Features: `dj_features()` on BRFSS microdata must reproduce year_summaries.py** (weighted percentiles and Woodruff SEs) for selected years, and `svyquantile` point estimates.
4. **testthat suite** covering the above on bundled data, plus edge cases: no joinpoint selected, a feature with k = 0 in the common test, ties, short series.

## Documentation

- Every exported function has a help page with a runnable example.
- Vignettes:
  1. *Getting started*, from yearly summary tables: BRFSS BMI features 1995-2024.
  2. *From survey microdata*: a bundled synthetic stratified, clustered survey.
  3. *Birth weight from census records*.
- Bundled data are small yearly feature tables derived from public data, plus one synthetic microdata set.

## Milestones

1. Engine (fit, selection, inference, whitening) plus validation against Python.
2. `dj_features()` from survey designs, with standardisation, plus validation.
3. Common-joinpoint test and group comparison.
4. Reporting: summary, tables, plots.
5. Documentation, vignettes, `R CMD check` clean, README.
6. Later, on the user's decision: GitHub, then CRAN.

Progress (19 Dec 2026): milestones 1-4 are done and validated. For milestone 5, the README,
survey_sim and the tests are done (R CMD check is clean); the vignettes remain. The package is
on GitHub (public).

## Out of scope for version 1

The GB2 variant, de-heaping (documented as a preprocessing step), monthly series and
year-block inference, Python, and a GUI.
