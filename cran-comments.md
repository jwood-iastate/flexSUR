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

The slow tests are skipped on CRAN with `skip_on_cran()`, and the slow
examples are in `\donttest{}` and use small data; `R CMD check --as-cran`
with `NOT_CRAN=false` takes about 5 minutes locally (vignettes 36 s,
examples with `--run-donttest` 18 s).

Possibly misspelled words in DESCRIPTION are surnames of cited authors
(Galimberti, Soffritti, Zellner, Dayton, Macready, Meng, Rubin, Greene,
Hensher) and standard terms (Halton, lognormal).

## Reverse dependencies

This is a new package, so there are no reverse dependencies.
