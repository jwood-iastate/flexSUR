# Closed-form CM-steps equal numerical maxima of the log-likelihood.

test_that("the GLS step maximizes the likelihood over beta given Sigma", {
  d <- sim_sur(150)
  prob <- make_prob(sur_forms(), d)
  th <- random_theta(prob, 1)
  pars <- .fsur_unpack(th, prob$map)
  cache <- .fsur_gls_cache(prob, 1L, prob$w)
  beta <- .fsur_gls_solve(cache, pars$Sigma[[1]])
  reg <- which(prob$map$table$block == "regression")
  th_gls <- .fsur_pack(list(beta), pars$Sigma, prob$map)
  obj <- function(b) {
    t <- th
    t[reg] <- b
    -.fsur_loglik(t, prob)
  }
  gr <- function(b) {
    t <- th
    t[reg] <- b
    -.fsur_gradient(t, prob)[reg]
  }
  opt <- stats::optim(th[reg], obj, gr, method = "BFGS",
                      control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(unname(th_gls[reg]), unname(opt$par), tolerance = 1e-6)
  expect_gte(.fsur_loglik(th_gls, prob), -opt$value - 1e-8)
})

test_that("GLS with a diagonal Sigma is OLS by equation", {
  d <- sim_sur(100)
  prob <- make_prob(sur_forms(), d)
  cache <- .fsur_gls_cache(prob, 1L, prob$w)
  beta <- .fsur_gls_solve(cache, diag(c(1, 5, 0.3)))
  for (m in 1:3) {
    ols <- stats::lm(sur_forms()[[m]], d)
    expect_equal(unname(beta[[m]]), unname(coef(ols)), tolerance = 1e-10)
  }
})

test_that("the covariance step maximizes over Sigma given beta", {
  d <- sim_sur(150)
  for (cv in c("unrestricted", "diagonal")) {
    prob <- make_prob(sur_forms(), d, cv)
    th <- random_theta(prob, 2)
    pars <- .fsur_unpack(th, prob$map)
    up <- .fsur_sigma_update(prob, pars$beta, matrix(1, prob$n, 1), cv,
                             1e-10, 1e10)
    expect_false(up$active)
    th_up <- .fsur_pack(pars$beta, up$Sigma, prob$map)
    cvi <- which(prob$map$table$block == "covariance")
    opt <- stats::optim(th[cvi], function(s) {
      t <- th
      t[cvi] <- s
      -.fsur_loglik(t, prob)
    }, function(s) {
      t <- th
      t[cvi] <- s
      -.fsur_gradient(t, prob)[cvi]
    }, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
    expect_equal(unname(th_up[cvi]), unname(opt$par), tolerance = 1e-5,
                 info = cv)
    # Closed form: the residual cross-product divided by n
    E <- prob$Y - .fsur_means(pars$beta[[1]], prob$X[[1]], prob$offset[[1]],
                              prob$n)
    S <- crossprod(E) / prob$n
    if (cv == "diagonal") S <- diag(diag(S))
    expect_equal(unname(up$Sigma[[1]]), unname(S), info = cv)
  }
})

test_that("the eigenvalue bound clips the covariance matrix", {
  S <- matrix(c(4, 1.9, 1.9, 1), 2)
  b <- .fsur_eigen_bound(S, 0.5, 3)
  expect_true(b$active)
  ev <- eigen(b$Sigma, symmetric = TRUE)$values
  expect_equal(range(ev), c(0.5, 3))
  expect_equal(eigen(b$Sigma)$vectors[, 1]^2,
               eigen(S)$vectors[, 1]^2)
  b2 <- .fsur_eigen_bound(S, 1e-6, 1e6)
  expect_false(b2$active)
  expect_identical(b2$Sigma, S)
})
