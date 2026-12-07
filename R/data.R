#' Simulated panel for the examples
#'
#' A simulated panel of 200 units with 3 rows each, from a two-class LC-SUR
#' model with two equations, created by [sim_lcsur()] (the script is
#' `data-raw/lcsur_example.R` in the package sources). Class membership
#' follows a logit on the unit-level covariate `z` (coefficients 0.3 and 1
#' for class 1, class 2 the reference). In class 1 the coefficient of `x1`
#' in equation `y1` varies across units (normal, SD 0.4).
#'
#' @format A data frame with 600 rows and 6 columns:
#' \describe{
#'   \item{id}{the unit identifier.}
#'   \item{z}{a unit-level membership covariate.}
#'   \item{x1, x2}{the regressors of equations `y1` and `y2`.}
#'   \item{y1, y2}{the responses.}
#' }
#' The attributes `"truth"` (the true parameters, named as `coef()` of the
#' matching fit) and `"classes"` (the true class of each unit) hold the
#' simulation truth.
#' @source Simulated with [sim_lcsur()].
#' @seealso [lcsur()], [sim_lcsur()]
#' @examples
#' head(lcsur_example)
#' attr(lcsur_example, "truth")
"lcsur_example"

#' Daily travel of adults in the 2025 National Household Travel Survey
#'
#' Daily distance and travel time of adults in a random subset of 1,500
#' households of the 2025 National Household Travel Survey (NHTS), the
#' US national survey of personal travel run by the Federal Highway
#' Administration (FHWA). Each row is an adult (age 18 or more) who made
#' at least one trip on the household's assigned 24-hour travel day.
#' Adults of the same household share the household's travel day,
#' vehicles and income, so the household is a natural unit for
#' `group_var` (all its adults in one class) or for random parameters.
#'
#' Distance and time come from the trip file: `log_miles` and
#' `log_minutes` are the logs of the sums of `TRPMILES` and `TRVLCMIN`
#' over the person's trips. Two selections apply and should be mentioned
#' when the data are used: adults with no trip on the travel day are
#' dropped (the outcomes are conditional on travelling), and so are
#' adults with an airplane trip or a trip of unknown duration. Rows with
#' a missing covariate are dropped. The two outcomes are strongly
#' correlated (about 0.76), which is what SUR exploits.
#'
#' @format A data frame with 2,547 rows (adults) and 20 columns:
#' \describe{
#'   \item{household}{household identifier, 1 to 1500 (renumbered).}
#'   \item{person}{person number within the household (`PERSONID`).}
#'   \item{log_miles}{log of the person's total trip distance on the
#'     travel day, in miles.}
#'   \item{log_minutes}{log of the person's total travel time on the
#'     travel day, in minutes.}
#'   \item{trips}{number of trips on the travel day.}
#'   \item{age}{age in years (imputed where missing; 89 means 89 or
#'     older).}
#'   \item{female}{1 if female (imputed where missing), else 0.}
#'   \item{worker}{1 if a worker, else 0.}
#'   \item{driver}{1 if a driver, else 0.}
#'   \item{college}{1 if the person has a bachelor's degree or higher,
#'     else 0.}
#'   \item{weekend}{1 if the travel day was a Saturday or Sunday, else 0
#'     (household level).}
#'   \item{hh_size}{number of household members.}
#'   \item{hh_vehicles}{number of household vehicles.}
#'   \item{hh_drivers}{number of drivers in the household.}
#'   \item{income}{household income in thousands of US dollars: the
#'     midpoint of the reported bracket (imputed where missing), with 250
#'     for the open top bracket of $200,000 or more.}
#'   \item{rural}{1 if the home is in a rural area, else 0.}
#'   \item{rail}{1 if the home's metropolitan area has heavy rail, else
#'     0.}
#'   \item{region}{census region of the home, a factor with levels
#'     `Northeast`, `Midwest`, `South` and `West`.}
#'   \item{weight}{the final 7-day person weight (`WTPERFIN`). It varies
#'     within a household.}
#'   \item{hh_weight}{the final household weight (`WTHHFIN`), constant
#'     within a household, for use with `group_var = "household"`.}
#' }
#' The household variables (`weekend` to `region`, and `hh_weight`) are
#' constant within a household, so they can enter `membership` with
#' `group_var = "household"`.
#'
#' The subset is for illustration: it is not designed for population
#' estimates, and the survey weights are those of the full sample.
#'
#' @source Federal Highway Administration (2025). *2025 National
#'   Household Travel Survey*, U.S. Department of Transportation,
#'   Washington, DC. Public-use CSV files from
#'   <https://nhts.ornl.gov/downloads>; codebook at
#'   <https://nhts.ornl.gov/documentation>. The data are a work of the US
#'   government, listed on data.gov under the U.S. Government Works terms
#'   (<https://www.usa.gov/government-works>), and may be redistributed;
#'   FHWA asks users to cite the survey as above. Built by
#'   `data-raw/nhts_travel.R` in the package sources.
#' @seealso [lcsur()], [ce_budget], [lcsur_example]
#' @examples
#' head(nhts_travel)
#' # Adults per household
#' table(table(nhts_travel$household))
#' \donttest{
#' # Two classes of households, with household-level membership covariates
#' fit <- lcsur(
#'   list(log_miles ~ worker + age + rural + weekend + driver,
#'        log_minutes ~ worker + age + rail + weekend),
#'   data = nhts_travel, classes = 2,
#'   membership = ~ log(income) + hh_vehicles,
#'   group_var = "household", n_starts = 5, seed = 1
#' )
#' summary(fit)
#' }
"nhts_travel"

#' Budget shares in the 2025 Consumer Expenditure Interview Survey
#'
#' Budget shares of groceries, housing and transportation of 1,000
#' consumer units (CUs, roughly households) over two to four quarterly
#' interviews, from the 2025 Consumer Expenditure Survey (CE) Interview
#' public-use microdata of the US Bureau of Labor Statistics (BLS). Each
#' row is one interview. The CU is the natural unit for `group_var`, and
#' the panel supports random coefficients, for example a CU-specific
#' slope on log total spending in an almost-ideal-demand-style share
#' system.
#'
#' Spending in an interview covers the three months before it: each
#' category is the sum of its "PQ" (previous calendar quarter) and "CQ"
#' (current calendar quarter) parts in the CE family file (FMLI). The
#' shares divide grocery spending (`GROCER`), housing (`HOUS`) and
#' transportation (`TRANS`) by total spending (`TOTEXP`); everything else
#' is the omitted "other" share, so the three equations do not sum to one
#' and none has to be dropped. Interviews with non-positive total spending
#' or a missing value were dropped, and so were CUs with fewer than two
#' usable interviews, a selection that favours CUs that stayed in the
#' survey; say so when using the data. A share can be zero (89 interviews
#' report no transportation spending, 20 no grocery and 7 no housing
#' spending). The 2025 files hold interviews from February 2025 to March
#' 2026, and BLS omits October and November 2025 because of the lapse in
#' federal appropriations.
#'
#' @format A data frame with 2,451 rows (interviews) and 20 columns:
#' \describe{
#'   \item{cu}{consumer-unit identifier, 1 to 1000 (renumbered).}
#'   \item{interview}{interview number, 1 to 4 (`INTERI`).}
#'   \item{year, month}{year and month of the interview.}
#'   \item{w_food}{share of grocery spending in total spending (BLS
#'     summary variable `GROCER`, which from 2024 replaces food at home
#'     and includes all grocery-store purchases).}
#'   \item{w_housing}{share of housing (BLS summary variable `HOUS`).}
#'   \item{w_transport}{share of transportation (BLS summary variable
#'     `TRANS`).}
#'   \item{log_exp}{log of total spending in the three months, US
#'     dollars.}
#'   \item{log_size}{log of the number of CU members.}
#'   \item{children}{number of members under 18.}
#'   \item{earners}{number of income earners.}
#'   \item{vehicles}{number of owned vehicles.}
#'   \item{age_ref}{age of the reference person at the interview.}
#'   \item{college}{1 if the reference person has a bachelor's degree or
#'     higher, else 0.}
#'   \item{rural}{1 if the CU is in a rural area, else 0 (value at the
#'     CU's first interview in the data).}
#'   \item{region}{census region, a factor with levels `Northeast`,
#'     `Midwest`, `South` and `West` (value at the CU's first interview in
#'     the data). `NA` for the 89 rows where BLS suppresses the region.}
#'   \item{log_income}{log of family income before taxes over the last 12
#'     months (with BLS imputation, `FINCBTXM`); `NA` if not positive.}
#'   \item{weight}{the calibration final weight of the interview
#'     (`FINLWT21`). It varies within a CU.}
#'   \item{age_first}{`age_ref` at the CU's first interview in the data,
#'     constant within a CU.}
#'   \item{cu_weight}{the mean of `weight` over the CU's interviews,
#'     constant within a CU, for use with `group_var = "cu"`.}
#' }
#' `rural`, `region`, `age_first` and `cu_weight` are constant within a
#' CU, so they can enter `membership` with `group_var = "cu"`.
#'
#' The subset is for illustration: it is not designed for population
#' estimates, and the weights are those of the full sample.
#'
#' @source US Bureau of Labor Statistics, Consumer Expenditure Survey,
#'   Interview Survey public-use microdata, 2025
#'   (<https://www.bls.gov/cex/pumd_data.htm>, file `intrvw25.zip`;
#'   variable definitions in the CE PUMD data dictionary). BLS material is
#'   in the public domain and may be used without permission; BLS asks
#'   that it be cited as the source
#'   (<https://www.bls.gov/opub/copyright-information.htm>). Built by
#'   `data-raw/ce_budget.R` in the package sources.
#' @seealso [lcsur()], [nhts_travel], [lcsur_example]
#' @examples
#' head(ce_budget)
#' # Interviews per consumer unit
#' table(table(ce_budget$cu))
#' \donttest{
#' # One class, with a CU-specific (random) slope on log total spending in
#' # the grocery equation
#' fit <- lcsur(
#'   list(w_food ~ log_exp + log_size,
#'        w_housing ~ log_exp + log_size + rural,
#'        w_transport ~ log_exp + log_size + vehicles),
#'   data = ce_budget, classes = 1, group_var = "cu",
#'   rpar_formula = list(w_food = ~ log_exp), seed = 1
#' )
#' rpar_summary(fit)
#' }
"ce_budget"
