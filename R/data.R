#' US adult body mass index: distributional features, 1995-2024
#'
#' Yearly features of the distribution of body mass index (BMI) among US adults, from the
#' Behavioral Risk Factor Surveillance System (BRFSS), as analysed by Anafo and Odoi. BMI was
#' recomputed from reported height and weight after de-heaping (multiple imputation of
#' rounded weights), the distribution was age-standardised to the BRFSS 2000 age-sex structure,
#' and standard errors are design-based (Woodruff linearisation, Rubin's rules).
#' The 2011 change to raking weights and cell-telephone sampling should enter models as a
#' fixed step (`steps = 2011`).
#'
#' @format A data frame with 90 rows and 4 columns:
#' \describe{
#'   \item{period}{Survey year.}
#'   \item{feature}{`median`: log median BMI; `upper`: log(99th percentile / median);
#'     `lower`: log(median / 10th percentile).}
#'   \item{estimate}{Feature value.}
#'   \item{se}{Design-based standard error.}
#' }
#' @source Centers for Disease Control and Prevention, BRFSS annual survey data,
#'   \url{https://www.cdc.gov/brfss/annual_data/annual_data.htm}.
"brfss_bmi"

#' US adult body mass index by sex: distributional features, 1995-2024
#'
#' As [brfss_bmi], separately for men and women, each age-standardised within sex.
#'
#' @format A data frame with 180 rows and 5 columns: `group` (`men` or `women`) and the columns
#'   of [brfss_bmi].
#' @source As [brfss_bmi].
"brfss_bmi_sex"

#' US singleton birth weight: distributional features, 1985-2025
#'
#' Yearly features of the birth-weight distribution of all singleton births to US residents,
#' from the public-use natality files of the National Center for Health Statistics. Recorded
#' weights were spread over their recording-resolution interval (ounces or grams) before
#' percentiles were taken. Births are a census, so the standard errors describe a superpopulation
#' and are very small; the dispersion factor of the joinpoint model carries the year-to-year
#' variation.
#'
#' @format A data frame with 123 rows and 4 columns:
#' \describe{
#'   \item{period}{Year of birth.}
#'   \item{feature}{`median`: log median birth weight; `lower`: log(median / 5th percentile);
#'     `upper`: log(95th percentile / median).}
#'   \item{estimate}{Feature value.}
#'   \item{se}{Standard error (simple-random-sampling form).}
#' }
#' @source National Center for Health Statistics, natality public-use files,
#'   \url{https://www.cdc.gov/nchs/data_access/vitalstatsonline.htm}.
"birthweight_us"

#' Synthetic survey microdata
#'
#' A simulated repeated cross-sectional survey for trying [dj_features()]: 20 yearly samples
#' (2005-2024), each with 6 strata of 10 clusters (primary sampling units) of 40 respondents.
#' The outcome `y` is a positive, right-skewed measurement resembling body mass index. By
#' construction, its median grows by 0.8% a year until 2014 and is flat after, its upper
#' tail widens from 2012, and its lower tail is constant. The population ages over the period and
#' older people are oversampled, so the weights and age standardisation both matter. Strata are
#' numbered separately in each year, as each year is an independent sample. The data are
#' artificial; `data-raw/make_survey_sim.R` in the source package generates them.
#'
#' @format A data frame with 48,000 rows and 7 columns:
#' \describe{
#'   \item{year}{Survey year.}
#'   \item{stratum}{Stratum, unique to its year.}
#'   \item{psu}{Primary sampling unit, numbered within stratum.}
#'   \item{weight}{Survey weight.}
#'   \item{sex}{`men` or `women`.}
#'   \item{agegrp}{Age group: `18-44`, `45-64` or `65+`.}
#'   \item{y}{Outcome.}
#' }
#' @examples
#' library(survey)
#' des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, data = survey_sim, nest = TRUE)
#' des
"survey_sim"
