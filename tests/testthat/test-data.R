# Bundled datasets: structure and the invariants their documentation
# states (built by data-raw/*.R from public-use files).

test_that("nhts_travel has the documented structure", {
  d <- nhts_travel
  expect_s3_class(d, "data.frame")
  expect_identical(dim(d), c(2547L, 20L))
  expect_identical(
    names(d),
    c("household", "person", "log_miles", "log_minutes", "trips", "age",
      "female", "worker", "driver", "college", "weekend", "hh_size",
      "hh_vehicles", "hh_drivers", "income", "rural", "rail", "region",
      "weight", "hh_weight")
  )
  expect_false(anyNA(d))
  expect_identical(sort(unique(d$household)), 1:1500)
  expect_false(anyDuplicated(d[, c("household", "person")]) > 0)
  expect_true(all(d$age >= 18 & d$age <= 89))
  expect_true(all(d$trips >= 1))
  expect_true(all(is.finite(d$log_miles) & is.finite(d$log_minutes)))
  expect_true(all(d$weight > 0 & d$hh_weight > 0))
  for (v in c("female", "worker", "driver", "college", "weekend", "rural",
              "rail")) {
    expect_true(all(d[[v]] %in% 0:1), info = v)
  }
  expect_identical(levels(d$region),
                   c("Northeast", "Midwest", "South", "West"))
  expect_true(all(d$income %in%
                    c(5, 12.5, 20, 30, 42.5, 62.5, 87.5, 112.5, 137.5, 175,
                      250)))
})

test_that("nhts_travel household variables are constant within households", {
  d <- nhts_travel
  hh_vars <- c("weekend", "hh_size", "hh_vehicles", "hh_drivers", "income",
               "rural", "rail", "region", "hh_weight")
  for (v in hh_vars) {
    n_val <- tapply(as.character(d[[v]]), d$household,
                    function(z) length(unique(z)))
    expect_true(all(n_val == 1L), info = v)
  }
  # Adults per household never exceed the household size.
  expect_true(all(table(d$household) <= tapply(d$hh_size, d$household,
                                                 `[`, 1)))
})

test_that("nhts_travel fits with households as units", {
  skip_on_cran()
  fit <- lcsur(
    list(log_miles ~ worker + age, log_minutes ~ worker + age),
    data = nhts_travel, classes = 1, group_var = "household",
    stderr = "none"
  )
  expect_identical(nobs(fit), 1500L)
  expect_true(is.finite(as.numeric(logLik(fit))))
})

test_that("ce_budget has the documented structure", {
  d <- ce_budget
  expect_s3_class(d, "data.frame")
  expect_identical(dim(d), c(2451L, 20L))
  expect_identical(
    names(d),
    c("cu", "interview", "year", "month", "w_food", "w_housing",
      "w_transport", "log_exp", "log_size", "children", "earners",
      "vehicles", "age_ref", "college", "rural", "region", "log_income",
      "weight", "age_first", "cu_weight")
  )
  expect_identical(sort(unique(d$cu)), 1:1000)
  expect_false(anyDuplicated(d[, c("cu", "interview")]) > 0)
  expect_true(all(table(d$cu) >= 2L & table(d$cu) <= 4L))
  expect_true(all(d$interview %in% 1:4))
  shares <- as.matrix(d[, c("w_food", "w_housing", "w_transport")])
  expect_true(all(shares >= 0 & shares <= 1))
  expect_true(all(rowSums(shares) <= 1 + 1e-12))
  expect_identical(as.integer(colSums(shares == 0)), c(20L, 7L, 89L))
  expect_true(all(is.finite(d$log_exp)))
  expect_false(anyNA(d[, setdiff(names(d), c("region", "log_income"))]))
  expect_identical(sum(is.na(d$region)), 89L)
  expect_identical(levels(d$region),
                   c("Northeast", "Midwest", "South", "West"))
  expect_true(all(d$weight > 0 & d$cu_weight > 0))
  for (v in c("college", "rural")) expect_true(all(d[[v]] %in% 0:1))
})

test_that("ce_budget unit-level variables are constant within CUs", {
  d <- ce_budget
  for (v in c("rural", "region", "age_first", "cu_weight")) {
    n_val <- tapply(as.character(d[[v]]), d$cu,
                    function(z) length(unique(z)))
    expect_true(all(n_val == 1L), info = v)
  }
  first <- !duplicated(d$cu)
  expect_identical(d$age_first[first], d$age_ref[first])
  expect_equal(d$cu_weight[first],
               as.numeric(tapply(d$weight, d$cu, mean)))
})

test_that("ce_budget fits with CUs as units and a random slope", {
  skip_on_cran()
  f <- list(w_food ~ log_exp + log_size, w_housing ~ log_exp + log_size)
  fit0 <- lcsur(f, data = ce_budget, classes = 1, group_var = "cu",
                stderr = "none")
  fit1 <- lcsur(f, data = ce_budget, classes = 1, group_var = "cu",
                rpar_formula = list(w_food = ~ log_exp), seed = 1,
                stderr = "none")
  expect_identical(nobs(fit1), 1000L)
  # The random slope nests the fixed one, so it cannot fit worse.
  expect_gte(as.numeric(logLik(fit1)), as.numeric(logLik(fit0)) - 1e-6)
})
