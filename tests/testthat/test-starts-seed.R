test_that("fitting never changes the caller's random-number stream", {
  d <- sim_sur(100)
  set.seed(99)
  before <- .Random.seed
  lcsur(sur_forms(), d, classes = 1)
  expect_identical(.Random.seed, before)
  lcsur(sur_forms(), d, classes = 1, stderr = "boot", bootstraps = 5)
  expect_identical(.Random.seed, before)
  lcsur(sur_forms(), d, classes = 1, stderr = "boot", bootstraps = 5,
        seed = 3)
  expect_identical(.Random.seed, before)
})

test_that("a drawn seed is stored and reproduces the fit", {
  d <- sim_sur(100)
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
  a <- lcsur(f, d, classes = 1, stderr = "boot", bootstraps = 10)
  expect_true(is.integer(a$model$seed) && length(a$model$seed) == 1L)
  b <- lcsur(f, d, classes = 1, stderr = "boot", bootstraps = 10,
             seed = a$model$seed)
  expect_identical(vcov(a), vcov(b))
  expect_identical(coef(a), coef(b))
})

test_that("the RNG state is restored even if none existed", {
  d <- sim_sur(50)
  withr::local_preserve_seed()
  if (exists(".Random.seed", envir = globalenv())) {
    rm(".Random.seed", envir = globalenv())
  }
  lcsur(y1 ~ x1, d, classes = 1)
  expect_false(exists(".Random.seed", envir = globalenv()))
})

test_that("the start table records the start", {
  d <- sim_sur(100)
  fit <- lcsur(sur_forms(), d, classes = 1)
  st <- fit$model$starts
  expect_identical(nrow(st), 1L)
  expect_identical(st$strategy, "ols")
  expect_identical(st$status, "converged")
  expect_true(st$reached_best)
  expect_true(st$selected)
  expect_true(st$loglik >= st$loglik_screen - 1e-8)
  expect_true(all(c("start", "strategy", "seed", "loglik", "iterations",
                    "status", "reached_best") %in% names(st)))
})

test_that("user starting values are accepted and validated", {
  d <- sim_sur(100)
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
  a <- lcsur(f, d, classes = 1)
  b <- lcsur(f, d, classes = 1, start = coef(a, "regression") + 0.1)
  expect_identical(b$model$starts$strategy, "user")
  expect_equal(coef(a), coef(b), tolerance = 1e-6)
  c2 <- lcsur(f, d, classes = 1, start = coef(a) * 1.05)
  expect_equal(coef(a), coef(c2), tolerance = 1e-6)
  expect_error(lcsur(f, d, classes = 1, start = 1:3), "named numeric")
  expect_error(lcsur(f, d, classes = 1, start = c(coef(a), bad = 1)),
               "Unknown name")
  expect_error(lcsur(f, d, classes = 1, start = coef(a)[-1]),
               "every regression coefficient")
  expect_error(lcsur(f, d, classes = 1, start = coef(a)[-5]),
               "all of the covariance parameters or none")
  bad <- coef(a)
  bad["Component1:Sigma:y1:y2"] <- 10
  expect_error(lcsur(f, d, classes = 1, start = bad), "positive definite")
})

test_that("mixture fits keep the caller's RNG and reproduce from the seed", {
  skip_on_cran()
  d <- sim_mix(200)
  set.seed(5)
  before <- .Random.seed
  a <- lcsur(mix_forms(), d, classes = 2, n_starts = 4)
  expect_identical(.Random.seed, before)
  b <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = a$model$seed)
  expect_identical(coef(a), coef(b))
  expect_identical(a$model$starts, b$model$starts)
  fb <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 9,
              stderr = "boot", bootstraps = 4)
  expect_identical(.Random.seed, before)
  fb2 <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 9,
               stderr = "boot", bootstraps = 4)
  expect_identical(vcov(fb), vcov(fb2))
})

test_that("the mixture start table records every start", {
  d <- sim_mix(200)
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 7, seed = 3,
               control = lcsur_control(n_polish = 2))
  st <- fit$model$starts
  expect_identical(nrow(st), 7L)
  expect_identical(st$start, 1:7)
  expect_identical(st$strategy,
                   rep(c("residual_kmeans", "random_partition",
                         "random_soft"), length.out = 7))
  expect_false(anyNA(st$seed))
  expect_identical(anyDuplicated(st$seed), 0L)
  expect_identical(sum(st$selected), 1L)
  expect_lte(sum(st$polished), 2L)
  expect_true(all(st$polished[st$selected]))
  expect_equal(st$loglik[st$selected], fit$loglik, tolerance = 1e-10)
  expect_true(all(is.na(st$loglik[!st$polished])))
  expect_true(all(st$loglik_screen <= fit$loglik + 1e-6))
  expect_true(st$reached_best[st$selected])
  expect_true(all(st$status %in% c("converged", "maxit", "degenerate",
                                   "error")))
  # A single strategy
  f1 <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 3,
              control = lcsur_control(start_strategies = "random_soft"))
  expect_identical(f1$model$starts$strategy, rep("random_soft", 3))
  expect_equal(f1$loglik, fit$loglik, tolerance = 1e-6)
})

test_that("mixture user starts: partition, posteriors, parameter vector", {
  skip_on_cran()
  d <- sim_mix(200)
  ref <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1)
  p1 <- lcsur(mix_forms(), d, classes = 2, n_starts = 1, start = d$cl)
  expect_identical(p1$model$starts$strategy, "user")
  expect_equal(p1$loglik, ref$loglik, tolerance = 1e-8)
  tau <- .fsur_onehot(d$cl, 2) * 0.8 + 0.1
  p2 <- lcsur(mix_forms(), d, classes = 2, n_starts = 1, start = tau)
  expect_equal(p2$loglik, ref$loglik, tolerance = 1e-8)
  p3 <- lcsur(mix_forms(), d, classes = 2, n_starts = 1,
              start = coef(ref) * 1.02)
  expect_equal(p3$loglik, ref$loglik, tolerance = 1e-8)
  expect_equal(coef(p3), coef(ref), tolerance = 1e-5)
  # Regression coefficients only, then more starts after the user's
  p4 <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
              start = coef(ref, "regression"))
  expect_identical(p4$model$starts$strategy,
                   c("user", "residual_kmeans", "random_partition"))
  expect_equal(p4$loglik, ref$loglik, tolerance = 1e-8)
  # A factor partition
  p5 <- lcsur(mix_forms(), d, classes = 2, n_starts = 1,
              start = factor(d$cl))
  expect_equal(p5$loglik, ref$loglik, tolerance = 1e-8)
  expect_error(lcsur(mix_forms(), d, classes = 2, start = d$cl[-1]),
               "one entry \\(row\\) per row")
  expect_error(lcsur(mix_forms(), d, classes = 2, start = d$cl + 1),
               "component numbers 1..2")
  expect_error(lcsur(mix_forms(), d, classes = 2, start = tau * 2),
               "posterior probabilities")
  expect_error(lcsur(mix_forms(), d, classes = 2, start = list(1)),
               "named numeric vector")
})

test_that("membership values in a named start are used", {
  d <- sim_mix(200)
  ref <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1)
  prob <- make_prob(mix_forms(), d, K = 2)
  prob$eig_lo <- 1e-8
  th <- .fsur_start_theta(coef(ref), ref$model$beta[1], prob)
  expect_equal(.fsur_loglik(th, prob), ref$loglik, tolerance = 1e-10)
})

test_that("k-means starts use the residuals of the one-class SUR fit", {
  d <- sim_mix(200)
  one <- lcsur(mix_forms(), d, classes = 1)
  prob <- make_prob(mix_forms(), d, K = 2)
  base <- .fsur_baseline(prob, lcsur_control())
  E1 <- cbind(d$y1, d$y2) - cbind(
    cbind(1, d$x1) %*% one$model$beta[[1]][[1]],
    cbind(1, d$x2, d$x3) %*% one$model$beta[[1]][[2]])
  expect_equal(unname(base$E_sur), unname(E1), tolerance = 1e-6)
  expect_equal(unname(base$Sigma_sur), unname(sigma(one)[[1]]),
               tolerance = 1e-6)
})
