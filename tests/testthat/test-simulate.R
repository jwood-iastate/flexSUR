test_that("sim_lcsur() is reproducible and leaves the RNG alone", {
  set.seed(3)
  before <- .Random.seed
  a <- sim_lcsur(n = 50, seed = 11)
  expect_identical(.Random.seed, before)
  b <- sim_lcsur(n = 50, seed = 11)
  expect_identical(a, b)
  expect_identical(attr(a, "seed"), 11L)
  c0 <- sim_lcsur(n = 50)
  expect_identical(.Random.seed, before)
  expect_identical(sim_lcsur(n = 50, seed = attr(c0, "seed")), c0)
  expect_named(a, c("id", "x1", "x2", "y1", "y2"))
  expect_length(attr(a, "classes"), 50L)
})

test_that("sim_lcsur() truth is named like coef() and is recovered", {
  d <- sim_lcsur(n = 1500, classes = 2, seed = 2,
                 membership = c("(Intercept)" = 0.3, z = 1))
  fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), d, classes = 2,
               membership = ~ z, n_starts = 2, seed = 1)
  truth <- attr(d, "truth")
  expect_identical(names(truth), names(coef(fit)))
  z <- (coef(fit) - truth) / sqrt(diag(vcov(fit)))
  expect_lt(max(abs(z)), 4)
  # Panel with rows per unit, three classes and three equations
  d3 <- sim_lcsur(n = 30, n_per_unit = 2, classes = 3, equations = 3,
                  seed = 1)
  expect_equal(nrow(d3), 60L)
  expect_identical(d3$id, rep(1:30, each = 2))
  expect_true(all(c("y1", "y2", "y3", "x3") %in% names(d3)))
})

test_that("sim_lcsur() takes per-class random terms by class name", {
  # Regression test: a list naming only Class1 used to fail for K = 2
  d <- sim_lcsur(n = 40, n_per_unit = 3, seed = 1,
                 rpar = list(Class1 = list(y1 = c(x1 = 0.4))))
  uc <- attr(d, "unit_coefs")
  expect_false(is.null(uc))
  truth <- attr(d, "truth")
  expect_true("Component1:SD:y1:x1" %in% names(truth))
  expect_false("Component2:SD:y1:x1" %in% names(truth))
  expect_error(sim_lcsur(n = 10, rpar = list(Class1 = list(y1 = c(x9 = 1))),
                         seed = 1), "coefficient")
  expect_error(sim_lcsur(n = 10, rpardists = c("y1:x1" = "zz"),
                         rpar = list(Class1 = list(y1 = c(x1 = 1))),
                         seed = 1), "distribution")
  expect_error(sim_lcsur(n = 10, membership = list(c(a = 1), c(b = 1)),
                         seed = 1), "membership")
  expect_error(sim_lcsur(n = 10, Sigma = diag(3), seed = 1), "Sigma")
})

test_that("simulate() is reproducible, leaves the RNG alone and matches
          the predictive moments", {
  fit <- p8_fit()
  set.seed(5)
  before <- .Random.seed
  s <- simulate(fit, nsim = 200, seed = 3)
  expect_identical(.Random.seed, before)
  expect_identical(simulate(fit, nsim = 2, seed = 3)[1:2], s[1:2])
  expect_length(s, 200L)
  expect_named(s[[1]], c("y1", "y2"))
  expect_equal(dim(attr(s, "classes")), c(200L, 200L))
  expect_identical(attr(s, "seed"), 3L)
  arr <- simplify2array(lapply(s, as.matrix))
  m <- apply(arr, c(1, 2), mean)
  v <- apply(arr, c(1, 2), var)
  pv <- predict(fit, type = "variance", diag_only = TRUE)
  zm <- (m - predict(fit)) / sqrt(pv / 200)
  expect_lt(abs(mean(zm)), 0.2)
  expect_lt(abs(sd(as.vector(zm)) - 1), 0.1)
  expect_lt(abs(mean(v / pv) - 1), 0.05)
  # Class shares follow the prior probabilities
  expect_equal(mean(attr(s, "classes") == 1), mean(class_probs(fit)[, 1]),
               tolerance = 0.02)
})
