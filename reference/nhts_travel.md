# Daily travel of adults in the 2025 National Household Travel Survey

Daily distance and travel time of adults in a random subset of 1,500
households of the 2025 National Household Travel Survey (NHTS), the US
national survey of personal travel run by the Federal Highway
Administration (FHWA). Each row is an adult (age 18 or more) who made at
least one trip on the household's assigned 24-hour travel day. Adults of
the same household share the household's travel day, vehicles and
income, so the household is a natural unit for `group_var` (all its
adults in one class) or for random parameters.

## Usage

``` r
nhts_travel
```

## Format

A data frame with 2,547 rows (adults) and 20 columns:

- household:

  household identifier, 1 to 1500 (renumbered).

- person:

  person number within the household (`PERSONID`).

- log_miles:

  log of the person's total trip distance on the travel day, in miles.

- log_minutes:

  log of the person's total travel time on the travel day, in minutes.

- trips:

  number of trips on the travel day.

- age:

  age in years (imputed where missing; 89 means 89 or older).

- female:

  1 if female (imputed where missing), else 0.

- worker:

  1 if a worker, else 0.

- driver:

  1 if a driver, else 0.

- college:

  1 if the person has a bachelor's degree or higher, else 0.

- weekend:

  1 if the travel day was a Saturday or Sunday, else 0 (household
  level).

- hh_size:

  number of household members.

- hh_vehicles:

  number of household vehicles.

- hh_drivers:

  number of drivers in the household.

- income:

  household income in thousands of US dollars: the midpoint of the
  reported bracket (imputed where missing), with 250 for the open top
  bracket of \$200,000 or more.

- rural:

  1 if the home is in a rural area, else 0.

- rail:

  1 if the home's metropolitan area has heavy rail, else 0.

- region:

  census region of the home, a factor with levels `Northeast`,
  `Midwest`, `South` and `West`.

- weight:

  the final 7-day person weight (`WTPERFIN`). It varies within a
  household.

- hh_weight:

  the final household weight (`WTHHFIN`), constant within a household,
  for use with `group_var = "household"`.

The household variables (`weekend` to `region`, and `hh_weight`) are
constant within a household, so they can enter `membership` with
`group_var = "household"`.

The subset is for illustration: it is not designed for population
estimates, and the survey weights are those of the full sample.

## Source

Federal Highway Administration (2025). *2025 National Household Travel
Survey*, U.S. Department of Transportation, Washington, DC. Public-use
CSV files from <https://nhts.ornl.gov/downloads>; codebook at
<https://nhts.ornl.gov/documentation>. The data are a work of the US
government, listed on data.gov under the U.S. Government Works terms
(<https://www.usa.gov/government-works>), and may be redistributed; FHWA
asks users to cite the survey as above. Built by
`data-raw/nhts_travel.R` in the package sources.

## Details

Distance and time come from the trip file: `log_miles` and `log_minutes`
are the logs of the sums of `TRPMILES` and `TRVLCMIN` over the person's
trips. Two selections apply and should be mentioned when the data are
used: adults with no trip on the travel day are dropped (the outcomes
are conditional on travelling), and so are adults with an airplane trip
or a trip of unknown duration. Rows with a missing covariate are
dropped. The two outcomes are strongly correlated (about 0.76), which is
what SUR exploits.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[ce_budget](https://jwood-iastate.github.io/flexSUR/reference/ce_budget.md),
[lcsur_example](https://jwood-iastate.github.io/flexSUR/reference/lcsur_example.md)

## Examples

``` r
head(nhts_travel)
#>   household person log_miles log_minutes trips age female worker driver college
#> 1         1      1  2.477378    4.127134     6  78      0      1      1       1
#> 2         1      2  3.683364    4.663439     3  77      1      1      1       1
#> 3         2      1  2.213754    3.401197     3  24      1      1      1       1
#> 4         2      2  3.645972    5.105945     3  26      0      0      1       1
#> 5         3      1  1.570697    3.526361     4  85      0      0      1       0
#> 6         4      1  4.384773    4.976734     4  42      1      1      1       1
#>   weekend hh_size hh_vehicles hh_drivers income rural rail    region   weight
#> 1       0       2           2          2   87.5     0    1 Northeast 31047.50
#> 2       0       2           2          2   87.5     0    1 Northeast 36784.82
#> 3       0       2           1          2   42.5     0    1 Northeast 32663.10
#> 4       0       2           1          2   42.5     0    1 Northeast 20735.01
#> 5       0       2           2          2   62.5     0    0 Northeast 13923.80
#> 6       0       2           2          2  112.5     1    0 Northeast 51455.69
#>   hh_weight
#> 1  27124.89
#> 2  27124.89
#> 3  20142.11
#> 4  20142.11
#> 5  16451.37
#> 6  53162.93
# Adults per household
table(table(nhts_travel$household))
#> 
#>   1   2   3   4   5   6 
#> 630 739  96  27   5   3 
# \donttest{
# Two classes of households, with household-level membership covariates
fit <- lcsur(
  list(log_miles ~ worker + age + rural + weekend + driver,
       log_minutes ~ worker + age + rail + weekend),
  data = nhts_travel, classes = 2,
  membership = ~ log(income) + hh_vehicles,
  group_var = "household", n_starts = 5, seed = 1
)
summary(fit)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(log_miles ~ worker + age + rural + weekend + driver, 
#>       log_minutes ~ worker + age + rail + weekend), data = nhts_travel, classes = 2, 
#>       membership = ~log(income) + hh_vehicles, group_var = "household", n_starts = 5, 
#>       seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.71, posterior share 0.71) ==
#> Equation log_miles:
#>               Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.0976385  0.1167558  26.531   <2e-16 ***
#> worker       0.1326971  0.0599233   2.214   0.0268 *  
#> age         -0.0006875  0.0015709  -0.438   0.6616    
#> rural        0.2453655  0.0256472   9.567   <2e-16 ***
#> weekend      0.1206829  0.0572900   2.107   0.0352 *  
#> driver       0.0667937  0.0601840   1.110   0.2671    
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) 4.117635   0.078617  52.376  < 2e-16 ***
#> worker      0.075382   0.045260   1.666   0.0958 .  
#> age         0.001087   0.001190   0.913   0.3612    
#> rail        0.095143   0.020078   4.739 2.15e-06 ***
#> weekend     0.034258   0.043577   0.786   0.4318    
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      0.9897      0.6831
#> log_minutes    0.6831      0.5660
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.913
#> log_minutes     0.913       1.000
#> 
#> == Class 2 (prior share 0.29, posterior share 0.29) ==
#> Equation log_miles:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.210415   0.234565   5.160 2.47e-07 ***
#> worker       0.258134   0.132686   1.945   0.0517 .  
#> age         -0.004839   0.003417  -1.416   0.1567    
#> rural        0.172784   0.149057   1.159   0.2464    
#> weekend     -0.114268   0.125578  -0.910   0.3629    
#> driver       0.636574   0.150130   4.240 2.23e-05 ***
#> Equation log_minutes:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.811426   0.172548  22.089   <2e-16 ***
#> worker       0.170693   0.101697   1.678   0.0933 .  
#> age         -0.004498   0.002633  -1.708   0.0876 .  
#> rail         0.185573   0.082236   2.257   0.0240 *  
#> weekend     -0.105599   0.097952  -1.078   0.2810    
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      1.8040      0.8272
#> log_minutes    0.8272      1.1870
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.565
#> log_minutes     0.565       1.000
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -1.25032    0.35590  -3.513 0.000443 ***
#> log(income)  0.29918    0.07943   3.767 0.000165 ***
#> hh_vehicles  0.44859    0.07919   5.665 1.47e-08 ***
#> 
#> Log-likelihood: -5690.996 (df = 31)
#> AIC: 11443.99   BIC: 11608.7   ICL: 12275.46
#> Entropy: 333.4   relative entropy: 0.6794
#> Best log-likelihood reached by 5 of 5 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# }
```
