## Submission

This is the first submission of flexSUR, which estimates latent class
(finite mixture) seemingly unrelated regression models, optionally with
random parameters within classes.

## Test environments

* Local: Windows 11, R 4.6.2
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel,
  release, oldrel-1 and R 4.5.0), and Ubuntu (release) with hard
  dependencies only

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Check time

The slow tests (numerical-derivative, quadrature, oracle and recovery
checks) are skipped on CRAN with `skip_on_cran()`; they run on GitHub
Actions. The examples and vignettes use small numbers of starts and
draws. Locally (Windows 11, R 4.6.2), `R CMD check --as-cran` with
`NOT_CRAN=false` takes 5.7 minutes, mostly the tests, the examples (run
twice, the second time with `--run-donttest`) and re-building the
vignette outputs.

Possibly misspelled words in DESCRIPTION are surnames of cited authors
(Galimberti, Soffritti, Zellner, Dayton, Macready, Meng, Rubin, Greene,
Hensher) and standard terms (Halton, lognormal).

## Reverse dependencies

This is a new package, so there are no reverse dependencies.
