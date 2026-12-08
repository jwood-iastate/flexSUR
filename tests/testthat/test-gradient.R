# The analytic score against numDeriv::grad (relative tolerance 1e-5).

test_that("the analytic gradient matches numDeriv for every covariance type", {
  skip_if_not_installed("numDeriv")
  d <- sim_sur(70)
  forms <- list(y1 = y1 ~ x1 + f + offset(x3), y2 = y2 ~ x2 + x3,
                y3 = y3 ~ x1 + x2)
  for (cv in cov_types) {
    prob <- make_prob(forms, d, cv)
    for (s in 1:2) {
      th <- random_theta(prob, s)
      ga <- .fsur_gradient(th, prob)
      gn <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
      expect_equal(unname(ga), gn, tolerance = 1e-5, info = paste(cv, s))
    }
  }
})

test_that("the gradient is correct for one equation and at the estimates", {
  skip_if_not_installed("numDeriv")
  d <- sim_sur(50)
  prob <- make_prob(y1 ~ x1 + x2, d)
  th <- random_theta(prob, 4)
  expect_equal(unname(.fsur_gradient(th, prob)),
               numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
               tolerance = 1e-5)
  fit <- lcsur(sur_forms(), sim_sur(100), classes = 1)
  expect_lt(fit$model$numerical$max_gradient, 1e-6)
})

test_that("unit scores sum to the gradient", {
  d <- sim_sur(60)
  prob <- make_prob(sur_forms(), d)
  th <- random_theta(prob, 2)
  S <- .fsur_scores(th, prob)
  expect_identical(dim(S), c(60L, length(th)))
  expect_equal(colSums(S), .fsur_gradient(th, prob))
})

test_that("the delta-method Jacobian matches numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- sim_sur(40)
  for (cv in cov_types) {
    prob <- make_prob(sur_forms(), d, cv)
    th <- random_theta(prob, 3)
    Ja <- .fsur_natural_jacobian(th, prob$map)
    Jn <- numDeriv::jacobian(function(t) .fsur_natural(t, prob$map), th)
    expect_equal(unname(Ja), Jn, tolerance = 1e-7, info = cv)
  }
})

test_that("pack and unpack are inverse operations", {
  d <- sim_sur(40)
  for (cv in cov_types) {
    prob <- make_prob(sur_forms(), d, cv)
    th <- random_theta(prob, 5)
    p <- .fsur_unpack(th, prob$map)
    expect_equal(.fsur_pack(p$beta, p$Sigma, prob$map), th, info = cv)
  }
})

test_that("the mixture gradient matches numDeriv, membership included", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- sim_mix(100)
  for (K in 2:3) {
    for (cv in cov_types) {
      prob <- make_prob(mix_forms(), d, cv, K = K)
      th <- random_theta(prob, 10 + K)
      g <- .fsur_gradient(th, prob)
      gn <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
      expect_equal(unname(g), gn, tolerance = 1e-5, info = paste(K, cv))
    }
  }
})

test_that("unit scores sum to the gradient for a mixture", {
  d <- sim_mix(80)
  prob <- make_prob(mix_forms(), d, K = 2)
  th <- random_theta(prob, 3)
  expect_equal(colSums(.fsur_scores(th, prob)), .fsur_gradient(th, prob))
})
