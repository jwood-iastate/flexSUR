# CLAUDE.md — flexSUR (working name)

Standing instructions for Claude Code in this repository. Read this file
at the start of every session. The full design is in
`docs/DEVELOPMENT_SPEC.md`; read the section for the current phase
before writing code.

## What this package is

An R package for **latent-class (finite-mixture) seemingly unrelated
regression (LC-SUR)**: M continuous outcomes, each with its own
regression equation and its own regressors, correlated within each
latent class via a class-specific error covariance matrix. Class
membership follows a multinomial logit on concomitant variables that may
differ from the equation regressors. Specifications can differ by
equation, by class, and by class-membership logit. Optionally,
coefficients also vary randomly across units within classes (random
parameters). The set of random terms can differ by equation and by
class. Normal random parameters are integrated analytically; other
distributions use maximum simulated likelihood with Halton draws.
Estimation is by maximum likelihood with an ECM algorithm, followed by
direct maximization (“polishing”).

The methodological basis is Galimberti & Soffritti (2020), *Seemingly
unrelated clusterwise linear regression*, ADAC 14(2), 235–260,
<doi:10.1007/s11634-019-00369-4>. This package extends that model with
concomitant variables (mixture of experts), class-specific equation
specifications, restrictions, panels and weights.

## Structural reference

`jwood-iastate/flexCountReg` (MIT license) is the architectural model.
Clone it read-only to `../flexCountReg` if it is not already there:

``` R
git clone --depth 1 https://github.com/jwood-iastate/flexCountReg ../flexCountReg
```

The most relevant files are `R/mixture_spec.R`, `R/mixture_fit.R`,
`R/mixture_likelihood.R`, `R/mixture_methods.R`, `R/mixture_rpar.R`,
`R/countregrp.R`, `R/halton_dists.R`, `R/corr_haltons.R`,
`R/countreg_mv.R`, `R/tidiers.R`, `inst/validation/finite-mixtures/` and
`tests/testthat/test-mixture-*.R`. For random parameters, match
flexCountReg’s argument names (`rpar_formula`, `rpardists`,
`correlated`, `rpar_draws`), distribution codes and parametrization, and
its sign-normalization logic. Follow its **patterns**: one engine behind
two vocabularies, a named free-parameter vector with a parameter map, a
validated control object, a start table, label ordering, the
`normal/robust/boot` standard errors, the start-table and seed
discipline, and the validation scripts. Do not copy it wholesale.
Adapting small helpers is fine (MIT); add a comment crediting the
source.

## Hard rules

1.  **Work phase by phase** (see SPEC §9). At the end of each phase: run
    the checks below, update `NEWS.md`, summarize what was done, list
    open issues, and **stop for review**. Do not start the next phase
    unasked.
2.  **No GPL code.** `flexmix`, `MoEClust`, `systemfit`, `mclust` and
    similar packages are test oracles only (in `Suggests`, used behind
    `skip_if_not_installed()`). Never copy or translate their source.
3.  **Never invent references.** Cite only entries in
    `inst/REFERENCES.bib`. If a new reference is needed, ask the
    maintainer to add it with a verified DOI.
4.  **No new hard dependencies** (`Imports`) without asking. Allowed
    from the start: `stats`, `utils`, `methods`, `maxLik`, `generics`,
    `tibble`, `Rdpack`. Allowed in `Suggests`: `testthat (>= 3.0.0)`,
    `knitr`, `rmarkdown`, `systemfit`, `flexmix`, `MoEClust`, `nnet`,
    `numDeriv`, `mvtnorm`, `sandwich`, `withr`, `covr`, `spelling`,
    `lme4`, `randtoolbox`. Halton draws are implemented internally;
    `randtoolbox` is only a test oracle.
5.  **Every numerical claim has a test.** Likelihoods are checked
    against an independent computation, gradients against `numDeriv`,
    and special cases against the oracles in SPEC §8.2. Every bug fix
    comes with a regression test.
6.  **Never edit validation results by hand.** CSV/TXT outputs under
    `inst/validation/` are written only by their scripts.
7.  **Do not change the user’s RNG stream.** Any function that draws
    random numbers takes a `seed`, saves and restores `.Random.seed`,
    and records the seed it used in the returned object. This includes
    random-parameter draws: the same `seed` must reproduce the same
    draws and the same fit.
8.  **Do not silently change results.** If a change alters estimates for
    an existing test fixture, say so explicitly and explain why.

## Checks before declaring a phase done

``` r

devtools::document()
devtools::test()                 # all pass, no unexpected skips
devtools::check(args = "--as-cran", error_on = "warning")
covr::package_coverage()         # report the number; target >= 85% for R/
```

Report the results (pass counts, NOTEs and coverage) in your phase
summary.

## Code conventions

- R \>= 4.5. Base pipe `|>` is allowed. Assignment `<-`. 80-column
  lines. tidyverse style.
- Exported functions use snake_case. Internal helpers are prefixed
  `.fsur_` (e.g. `.fsur_design()`, `.fsur_estep()`).
- File layout: one topic per file (`R/spec.R`, `R/design.R`,
  `R/likelihood.R`, `R/mstep.R`, `R/membership.R`, `R/starts.R`,
  `R/fit.R`, `R/vcov.R`, `R/methods.R`, `R/predict.R`, `R/tidiers.R`,
  `R/select.R`, `R/simulate.R`, `R/control.R`, `R/utils.R`,
  `R/rpar_spec.R`, `R/rpar_analytic.R`, `R/rpar_sim.R`, `R/draws.R`).
- Errors use `stop(..., call. = FALSE)` and say what was wrong and how
  to fix it, naming the argument and the valid values. Warnings say what
  was done instead.
- No [`print()`](https://rdrr.io/r/base/print.html) or
  [`cat()`](https://rdrr.io/r/base/cat.html) outside print methods.
  `verbose = TRUE` progress goes through
  [`message()`](https://rdrr.io/r/base/message.html).
- Linear algebra: never form `solve(A) %*% b`; use
  [`chol()`](https://rdrr.io/r/base/chol.html)/[`backsolve()`](https://rdrr.io/r/base/backsolve.html)
  or [`qr.solve()`](https://rdrr.io/r/base/qr.html). Compute
  log-densities on the log scale with log-sum-exp. Never form per-unit
  block-diagonal design matrices (see SPEC §5.3), and never form a
  unit’s full T·M × T·M marginal covariance (use the Woodbury forms in
  SPEC §5.9).
- roxygen2 with markdown. Every exported function has `@param`,
  `@returns`, `@examples` (fast, \< 5 s), `@references` (with
  `\insertRef{key}{flexSUR}` from Rdpack) and `@seealso`.
- Parameter names follow SPEC §4.4 exactly. Tests depend on them.
- Long-running examples and tests: `\donttest{}` / `skip_on_cran()`.

## Repository layout

    DESCRIPTION  NAMESPACE  NEWS.md  LICENSE(.md)  README.Rmd  _pkgdown.yml
    R/  man/  tests/testthat/  vignettes/  data/  data-raw/
    inst/REFERENCES.bib  inst/CITATION  inst/WORDLIST
    inst/validation/<study>/{study.R, info.txt, summary.csv}
    docs/DEVELOPMENT_SPEC.md  (excluded via .Rbuildignore)
    .github/workflows/{R-CMD-check.yaml, test-coverage.yaml, pkgdown.yaml}

Add `^docs$`, `^data-raw$`, `^\.claude$`, `^CLAUDE\.md$`,
`^_pkgdown\.yml$`, `^README\.Rmd$`, `^\.github$` and the validation
replicate CSVs to `.Rbuildignore`. (Note: pkgdown also uses `docs/` by
default. Set `destination: pkgdown-site` in `_pkgdown.yml` so it does
not clash.)

## When unsure

Ask. Prefer a short question over a guess when the choice is
user-visible (argument names, defaults, output layout) or statistical
(identifiability, which estimator). Implementation details are yours to
decide; record non-obvious decisions in comments and in the phase
summary.
