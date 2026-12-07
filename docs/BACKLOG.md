# Backlog

Work agreed with the maintainer for later phases. `docs/` is excluded from
the build.

## End of Phase 10: real example datasets

Done 2026-12-07: `nhts_travel` (2025 NHTS) and `ce_budget` (2025 CE
Interview), built by `data-raw/`. The notes below are kept for the
record; the other candidates remain open.

Bundle one or two real datasets next to the synthetic `lcsur_example`
(suggestion 1 of the maintainer's list, done in Phase 8). Requirements:
a licence compatible with redistribution in an MIT package (public domain
or a permissive open licence, verified at the source, not from secondary
summaries); compact `.rda` files (xz, about 100 KB each, the package tarball
well under 5 MB); a `data-raw/` script that downloads and subsets the
public-use files; `R/data.R` documentation citing the agency or paper and
the licence terms; citations only through `inst/REFERENCES.bib` (keys with
verified DOIs added by the maintainer).

Candidates (to evaluate):

* NHTS (FHWA; US federal, public domain to verify). Continuous outcomes
  such as household VMT and travel time; persons within households, or
  multi-day logs, for random parameters. Trip counts are counts, so not a
  good SUR outcome.
* CE Public-Use Microdata (BLS; public domain to verify). Budget shares of
  3-4 categories (AIDS); shares sum to one, so drop one equation. Up to 4
  quarterly interviews per consumer unit give a panel for random slopes.
* MEPS (AHRQ). Check the data-use agreement's redistribution terms before
  anything else. Spending has many zeros and heavy skew: log positive
  amounts (a selected sample) or another outcome.
* Maintainer's vetted shortlist (2026-12-06), all US federal sources:
  - CE Interview PUMD (BLS), top pick for panel + random parameters:
    consumer units over up to 4 quarters; AIDS budget shares of food at
    home, housing/utilities and transportation (drop "other"); random
    slopes on log total expenditure. Aggregate UCC codes into broad
    non-zero categories. Note: keeping only units with all 4 interviews
    is a selected sample; say so in the documentation.
  - NHTS (FHWA), top pick for clustered random parameters: persons within
    households (`group_var` = household); log daily VMT and log daily
    travel time per person-day (trip miles and minutes aggregated).
    Conditioning on positive travel is a selection; asinh() is the
    alternative.
  - FARS (NHTSA) + FHWA Highway Statistics state panel, compact (48
    states x 15 years = 720 rows; fast enough for examples): daytime vs
    nighttime (or single- vs multi-vehicle) fatality rates. Caveat: VMT
    is not published by time of day, so day/night rates share the total
    VMT (or population) denominator; check for zero counts in small
    states.
  - BEA Regional Economic Accounts state panel (clean-room update of the
    Munnell data): goods- vs services-producing GSP. Caveat: BEA does not
    publish state capital stocks (Munnell constructed them); find a public
    source for capital, and labor from BLS.
  - Variable names quoted in the shortlist (QINTRVMO, NEWID, TRPMILES,
    TRVLCMIN, HOUSEID, PERSONID) must be checked against the current
    codebooks.
* Classic panels rebuilt from their original sources, not copied from
  GPL-licensed packages (AER, Ecdat, plm): Grunfeld investment data, the
  Munnell state productivity panel (`Produc`), the state traffic
  fatalities panel (`Fatalities`; US government sources). Do not use
  `BudgetUK` (UK Family Expenditure Survey microdata, likely licensed by
  the UK Data Service).
