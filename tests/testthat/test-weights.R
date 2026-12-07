# Weights: frequency weights equal replicated units; sampling weights give
# a pseudo-likelihood with robust standard errors (as in flexCountReg).

test_that("integer weights equal replicated rows (one class)", {
  d <- sim_sur(n = 120, seed = 1)
  w <- withr::with_seed(2, sample(1:3, 120, replace = TRUE))
  a <- lcsur(sur_forms(), d, classes = 1, weights = w)
  b <- lcsur(sur_forms(), d[rep(seq_len(120), w), ], classes = 1)
  expect_equal(a$loglik, b$loglik, tolerance = 1e-10)
  expect_equal(coef(a), coef(b), tolerance = 1e-7)
  expect_equal(vcov(a), vcov(b), tolerance = 1e-5)
  expect_equal(vcov(a, type = "robust"), vcov(b, type = "robust"),
               tolerance = 1e-5)
  expect_equal(BIC(a), BIC(b))
  expect_equal(a$BIC, b$BIC, tolerance = 1e-10)
  expect_equal(AIC(a), AIC(b))
  expect_equal(nobs(a), 120L)
  expect_equal(a$model$n_bic, sum(w))
  expect_output(print(a), "120 units, frequency weights")
  # A weight column gives the same fit
  d$w <- w
  a2 <- lcsur(sur_forms(), d, classes = 1, weights = "w")
  expect_equal(coef(a2), coef(a))
})

test_that("integer weights equal replicated rows (mixture)", {
  skip_on_cran()
  d <- sim_moe(n = 250, seed = 3)
  w <- withr::with_seed(4, sample(1:3, 250, replace = TRUE))
  dr <- d[rep(seq_len(250), w), ]
  # The likelihood and gradient at any parameter value
  pa <- make_prob(mix_forms(), d, K = 2, membership = ~ z, weights = w)
  pb <- make_prob(mix_forms(), dr, K = 2, membership = ~ z)
  th <- random_theta(pa, seed = 5)
  expect_equal(.fsur_loglik(th, pa), .fsur_loglik(th, pb), tolerance = 1e-10)
  expect_equal(.fsur_gradient(th, pa), .fsur_gradient(th, pb),
               tolerance = 1e-8)
  # The fits
  a <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, weights = w,
             n_starts = 6, seed = 1)
  b <- lcsur(mix_forms(), dr, classes = 2, membership = ~ z, n_starts = 6,
             seed = 1)
  expect_equal(a$loglik, b$loglik, tolerance = 1e-8)
  expect_equal(coef(a), coef(b), tolerance = 1e-4)
  expect_equal(sqrt(diag(vcov(a))), sqrt(diag(vcov(b))), tolerance = 1e-3)
  expect_equal(a$class_sizes$posterior_sum, b$class_sizes$posterior_sum,
               tolerance = 1e-5)
  expect_equal(a$class_sizes$prior_mean, b$class_sizes$prior_mean,
               tolerance = 1e-5)
  expect_equal(a$class_sizes$modal, b$class_sizes$modal)
  expect_equal(a$ICL, b$ICL, tolerance = 1e-6)
  expect_equal(a$relative_entropy, b$relative_entropy, tolerance = 1e-6)
})

test_that("the weighted membership step matches nnet::multinom", {
  skip_if_not_installed("nnet")
  d <- sim_moe(n = 300, seed = 6)
  w <- withr::with_seed(7, stats::runif(300, 0.2, 3))
  prob <- make_prob(mix_forms(), d, K = 2, membership = ~ z, weights = w)
  tau <- .fsur_onehot(d$cl, 2)
  g <- .fsur_gamma_update(prob, prob$wu * tau)
  mn <- nnet::multinom(factor(cl, levels = c(2, 1)) ~ z, data = d,
                       weights = w, trace = FALSE, reltol = 1e-14)
  expect_equal(unname(g[[1]]), unname(stats::coef(mn)), tolerance = 1e-5)
})

test_that("zero weights drop units from the likelihood", {
  d <- sim_moe(n = 200, seed = 8)
  w <- rep(1, 200)
  w[1:20] <- 0
  a <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, weights = w,
             n_starts = 4, seed = 2)
  b <- lcsur(mix_forms(), d[-(1:20), ], classes = 2, membership = ~ z,
             n_starts = 4, seed = 2)
  expect_equal(a$loglik, b$loglik, tolerance = 1e-8)
  expect_equal(coef(a), coef(b), tolerance = 1e-4)
  expect_equal(a$model$n_bic, 180)
  expect_equal(nobs(a), 200L)
})

test_that("weighted gradients match numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- sim_moe(n = 150, seed = 9)
  w <- withr::with_seed(10, stats::runif(150, 0, 2))
  for (cv in c("unrestricted", "diagonal_equal")) {
    prob <- make_prob(mix_forms(), d, cv, K = 2, membership = ~ z + u,
                      weights = w)
    th <- random_theta(prob, seed = 11)
    expect_equal(.fsur_gradient(th, prob),
                 numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
                 tolerance = 1e-6, ignore_attr = TRUE)
  }
})

test_that("frequency weights: sandwich and bootstrap", {
  skip_if_not_installed("sandwich")
  d <- sim_sur(n = 100, seed = 12)
  w <- withr::with_seed(13, sample(1:4, 100, replace = TRUE))
  a <- lcsur(sur_forms(), d, classes = 1, weights = w)
  expect_equal(sandwich::sandwich(a), vcov(a, type = "robust"),
               tolerance = 1e-8, ignore_attr = TRUE)
  expect_error(lcsur(sur_forms(), d, classes = 1, weights = w + 0.5,
                     stderr = "boot"), "whole numbers")
  skip_on_cran()
  b <- lcsur(sur_forms(), d, classes = 1, weights = w, stderr = "boot",
             bootstraps = 40, seed = 3)
  expect_equal(b$model$boot$failures, 0L)
  se_b <- sqrt(diag(vcov(b)))
  se_n <- sqrt(diag(a$vcov))
  expect_true(all(abs(log(se_b / se_n)) < log(1.6)))
  b2 <- lcsur(sur_forms(), d, classes = 1, weights = w, stderr = "boot",
              bootstraps = 40, seed = 3)
  expect_identical(vcov(b), vcov(b2))
})

test_that("sampling weights give robust standard errors invariant to scale", {
  d <- sim_moe(n = 200, seed = 14)
  w <- withr::with_seed(15, stats::runif(200, 0.5, 2))
  a <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, weights = w,
             weight_type = "sampling", n_starts = 4, seed = 1)
  expect_identical(a$model$stderr, "robust")
  expect_identical(a$vcov_type, "robust")
  expect_equal(a$model$n_bic, 200L)
  expect_equal(a$BIC, -2 * a$loglik + a$df * log(200))
  b <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, weights = 10 * w,
             weight_type = "sampling", n_starts = 4, seed = 1)
  expect_equal(coef(b), coef(a), tolerance = 1e-5)
  expect_equal(vcov(b), vcov(a), tolerance = 1e-4)
  # The meat: sum (w s)(w s)' times G / (G - 1)
  m <- a$model
  U <- m$scores
  Vt <- m$bread_theta %*% crossprod(U) %*% m$bread_theta * 200 / 199
  expect_equal(m$vcov_theta, Vt, tolerance = 1e-10, ignore_attr = TRUE)
  expect_output(print(a), "sampling weights")
  expect_output(print(summary(a)), "pseudo-likelihood")
  expect_warning(lcsur(mix_forms(), d, classes = 1, weights = w,
                       weight_type = "sampling", stderr = "normal"),
                 "not valid")
  expect_error(lcsur(mix_forms(), d, classes = 1, weights = w,
                     weight_type = "sampling", stderr = "boot"),
               "with weight_type = \"sampling\"", fixed = TRUE)
  # Without weights, weight_type has no effect
  f <- lcsur(mix_forms(), d, classes = 1, weight_type = "sampling")
  expect_identical(f$model$weight_type, "frequency")
  expect_identical(f$model$stderr, "normal")
})

test_that("invalid weights give informative errors", {
  d <- sim_sur(n = 50, seed = 16)
  f <- sur_forms()
  expect_error(lcsur(f, d, classes = 1, weights = c("a", "b")),
               "`weights` must be the name of one column")
  expect_error(lcsur(f, d, classes = 1, weights = "nope"),
               "`weights` must be the name of one column")
  d$fw <- factor(rep(1:2, 25))
  expect_error(lcsur(f, d, classes = 1, weights = "fw"), "must be numeric")
  expect_error(lcsur(f, d, classes = 1, weights = rep(-1, 50)),
               "non-negative")
  expect_error(lcsur(f, d, classes = 1, weights = rep(0, 50)),
               "positive total")
  expect_error(lcsur(f, d, classes = 1, weights = c(Inf, rep(1, 49))),
               "finite")
  expect_error(lcsur(f, d, classes = 1, weights = rep(1, 50),
                     weight_type = "survey"), "`weight_type` must be")
  expect_error(lcsur(f, d, classes = 1, weights = matrix(1, 50, 1)),
               "numeric vector")
  # Missing weights drop the rows
  w <- rep(1, 50)
  w[3] <- NA
  a <- lcsur(f, d, classes = 1, weights = w)
  expect_equal(nobs(a), 49L)
  expect_equal(unname(a$model$na.action), 3L)
})
