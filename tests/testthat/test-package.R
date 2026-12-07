# Phase 0 smoke tests: the package loads and its reference database and
# citation are usable.

test_that("the package namespace loads", {
  expect_true(isNamespaceLoaded("flexSUR"))
  expect_identical(utils::packageName(asNamespace("flexSUR")), "flexSUR")
})

test_that("REFERENCES.bib is installed and parses with Rdpack", {
  bib <- system.file("REFERENCES.bib", package = "flexSUR")
  expect_true(nzchar(bib))
  ref <- Rdpack::get_bibentries(package = "flexSUR")
  keys <- names(ref)
  # Keys cited in the package documentation and the specification
  expect_true(all(c("galimberti2020", "zellner1962", "dayton1988",
                    "meng1993", "greene2013") %in% keys))
  expect_false(anyDuplicated(keys) > 0)
})

test_that("the citation entry is valid", {
  # Read the file directly: citation() needs an installed package, which
  # devtools::test() (load_all) does not provide.
  cit_file <- system.file("CITATION", package = "flexSUR")
  expect_true(nzchar(cit_file))
  cit <- utils::readCitationFile(
    cit_file, meta = list(Version = getNamespaceVersion("flexSUR"),
                          Encoding = "UTF-8"))
  expect_s3_class(cit, "citation")
  expect_match(format(cit, style = "text"), "flexSUR")
})
