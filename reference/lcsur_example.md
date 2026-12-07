# Simulated panel for the examples

A simulated panel of 200 units with 3 rows each, from a two-class LC-SUR
model with two equations, created by
[`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md)
(the script is `data-raw/lcsur_example.R` in the package sources). Class
membership follows a logit on the unit-level covariate `z` (coefficients
0.3 and 1 for class 1, class 2 the reference). In class 1 the
coefficient of `x1` in equation `y1` varies across units (normal, SD
0.4).

## Usage

``` r
lcsur_example
```

## Format

A data frame with 600 rows and 6 columns:

- id:

  the unit identifier.

- z:

  a unit-level membership covariate.

- x1, x2:

  the regressors of equations `y1` and `y2`.

- y1, y2:

  the responses.

The attributes `"truth"` (the true parameters, named as
[`coef()`](https://rdrr.io/r/stats/coef.html) of the matching fit) and
`"classes"` (the true class of each unit) hold the simulation truth.

## Source

Simulated with
[`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md).

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md)

## Examples

``` r
head(lcsur_example)
#>   id           z         x1         x2        y1        y2
#> 1  1  0.57579327  1.6005361 -0.1667465 -3.444586 2.5090033
#> 2  1  0.57579327 -1.1899842  0.1356511 -2.656912 0.3682626
#> 3  1  0.57579327  0.2421738  0.7183818 -1.488265 2.6999202
#> 4  2 -0.09694217  0.2069781 -0.4787711 -3.580788 2.2872945
#> 5  2 -0.09694217  0.3241233 -0.2329064 -2.894067 1.2796062
#> 6  2 -0.09694217  0.4802950 -0.3873836 -1.583999 0.9932936
attr(lcsur_example, "truth")
#>         Component1:y1:(Intercept)                  Component1:y1:x1 
#>                             -2.00                              0.50 
#>         Component1:y2:(Intercept)                  Component1:y2:x2 
#>                              2.00                             -0.50 
#>         Component2:y1:(Intercept)                  Component2:y1:x1 
#>                              2.00                             -1.00 
#>         Component2:y2:(Intercept)                  Component2:y2:x2 
#>                             -2.00                              1.00 
#> Membership:Component1:(Intercept)           Membership:Component1:z 
#>                              0.30                              1.00 
#>            Component1:Sigma:y1:y1            Component1:Sigma:y1:y2 
#>                              1.00                              0.30 
#>            Component1:Sigma:y2:y2            Component2:Sigma:y1:y1 
#>                              1.00                              0.60 
#>            Component2:Sigma:y1:y2            Component2:Sigma:y2:y2 
#>                             -0.18                              0.60 
#>               Component1:SD:y1:x1 
#>                              0.40 
```
