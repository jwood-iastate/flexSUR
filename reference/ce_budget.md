# Budget shares in the 2025 Consumer Expenditure Interview Survey

Budget shares of groceries, housing and transportation of 1,000 consumer
units (CUs, roughly households) over two to four quarterly interviews,
from the 2025 Consumer Expenditure Survey (CE) Interview public-use
microdata of the US Bureau of Labor Statistics (BLS). Each row is one
interview. The CU is the natural unit for `group_var`, and the panel
supports random coefficients, for example a CU-specific slope on log
total spending in an almost-ideal-demand-style share system.

## Usage

``` r
ce_budget
```

## Format

A data frame with 2,451 rows (interviews) and 20 columns:

- cu:

  consumer-unit identifier, 1 to 1000 (renumbered).

- interview:

  interview number, 1 to 4 (`INTERI`).

- year, month:

  year and month of the interview.

- w_food:

  share of grocery spending in total spending (BLS summary variable
  `GROCER`, which from 2024 replaces food at home and includes all
  grocery-store purchases).

- w_housing:

  share of housing (BLS summary variable `HOUS`).

- w_transport:

  share of transportation (BLS summary variable `TRANS`).

- log_exp:

  log of total spending in the three months, US dollars.

- log_size:

  log of the number of CU members.

- children:

  number of members under 18.

- earners:

  number of income earners.

- vehicles:

  number of owned vehicles.

- age_ref:

  age of the reference person at the interview.

- college:

  1 if the reference person has a bachelor's degree or higher, else 0.

- rural:

  1 if the CU is in a rural area, else 0 (value at the CU's first
  interview in the data).

- region:

  census region, a factor with levels `Northeast`, `Midwest`, `South`
  and `West` (value at the CU's first interview in the data). `NA` for
  the 89 rows where BLS suppresses the region.

- log_income:

  log of family income before taxes over the last 12 months (with BLS
  imputation, `FINCBTXM`); `NA` if not positive.

- weight:

  the calibration final weight of the interview (`FINLWT21`). It varies
  within a CU.

- age_first:

  `age_ref` at the CU's first interview in the data, constant within a
  CU.

- cu_weight:

  the mean of `weight` over the CU's interviews, constant within a CU,
  for use with `group_var = "cu"`.

`rural`, `region`, `age_first` and `cu_weight` are constant within a CU,
so they can enter `membership` with `group_var = "cu"`.

The subset is for illustration: it is not designed for population
estimates, and the weights are those of the full sample.

## Source

US Bureau of Labor Statistics, Consumer Expenditure Survey, Interview
Survey public-use microdata, 2025
(<https://www.bls.gov/cex/pumd_data.htm>, file `intrvw25.zip`; variable
definitions in the CE PUMD data dictionary). BLS material is in the
public domain and may be used without permission; BLS asks that it be
cited as the source
(<https://www.bls.gov/opub/copyright-information.htm>). Built by
`data-raw/ce_budget.R` in the package sources.

## Details

Spending in an interview covers the three months before it: each
category is the sum of its "PQ" (previous calendar quarter) and "CQ"
(current calendar quarter) parts in the CE family file (FMLI). The
shares divide grocery spending (`GROCER`), housing (`HOUS`) and
transportation (`TRANS`) by total spending (`TOTEXP`); everything else
is the omitted "other" share, so the three equations do not sum to one
and none has to be dropped. Interviews with non-positive total spending
or a missing value were dropped, and so were CUs with fewer than two
usable interviews, a selection that favours CUs that stayed in the
survey; say so when using the data. A share can be zero (89 interviews
report no transportation spending, 20 no grocery and 7 no housing
spending). The 2025 files hold interviews from February 2025 to March
2026, and BLS omits October and November 2025 because of the lapse in
federal appropriations.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[nhts_travel](https://jwood-iastate.github.io/flexSUR/reference/nhts_travel.md),
[lcsur_example](https://jwood-iastate.github.io/flexSUR/reference/lcsur_example.md)

## Examples

``` r
head(ce_budget)
#>   cu interview year month     w_food w_housing w_transport  log_exp  log_size
#> 1  1         3 2025     2 0.31887755 0.2257653 0.036597331 9.229358 0.6931472
#> 2  1         4 2025     5 0.21054336 0.2024455 0.027532594 9.421330 0.6931472
#> 3  2         3 2025     2 0.09855485 0.2934534 0.110621496 9.669583 1.0986123
#> 4  2         4 2025     5 0.16653551 0.3789689 0.093699101 9.522282 1.0986123
#> 5  3         3 2025     2 0.19452805 0.3525991 0.008162016 9.595756 0.6931472
#> 6  3         4 2025     5 0.11302382 0.5213006 0.022025155 9.755741 0.6931472
#>   children earners vehicles age_ref college rural  region log_income   weight
#> 1        0       0        6      70       0     0 Midwest   11.33328 10827.92
#> 2        0       0        7      70       0     0 Midwest   11.32190 25231.54
#> 3        0       2        1      63       1     0    West   11.76778 18256.04
#> 4        0       2        1      63       1     0    West   11.73607 27261.17
#> 5        0       1        1      34       1     0   South   11.46531 83414.22
#> 6        0       1        1      34       1     0   South   11.70544 84717.42
#>   age_first cu_weight
#> 1        70  18029.73
#> 2        70  18029.73
#> 3        63  22758.61
#> 4        63  22758.61
#> 5        34  84065.82
#> 6        34  84065.82
# Interviews per consumer unit
table(table(ce_budget$cu))
#> 
#>   2   3   4 
#> 615 319  66 
# \donttest{
# One class, with a CU-specific (random) slope on log total spending in
# the grocery equation
fit <- lcsur(
  list(w_food ~ log_exp + log_size,
       w_housing ~ log_exp + log_size + rural,
       w_transport ~ log_exp + log_size + vehicles),
  data = ce_budget, classes = 1, group_var = "cu",
  rpar_formula = list(w_food = ~ log_exp), seed = 1
)
rpar_summary(fit)
#> $terms
#>   component   label equation    term distribution   location location_se
#> 1         1 Class 1   w_food log_exp       normal -0.0573408 0.002983615
#>         scale     scale_se       mean     mean_se          sd        sd_se
#> 1 0.005887627 0.0002100736 -0.0573408 0.002983615 0.005887627 0.0002100736
#>       median   median_se         p05      p05_se         p95      p95_se
#> 1 -0.0573408 0.002983615 -0.06702508 0.002927913 -0.04765651 0.003077343
#>   share_positive share_positive_se at_boundary
#> 1   1.025777e-22      6.802466e-22       FALSE
#> 
#> $Omega
#> $Omega$Component1
#> $Omega$Component1$sd
#> w_food:log_exp 
#>    0.005887627 
#> 
#> $Omega$Component1$cor
#>                w_food:log_exp
#> w_food:log_exp              1
#> 
#> $Omega$Component1$cor_se
#>                w_food:log_exp
#> w_food:log_exp              0
#> 
#> 
#> 
# }
```
