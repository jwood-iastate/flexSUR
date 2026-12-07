test_that("the ECM log-likelihood never decreases", {
  d <- sim_sur(200)
  for (cv in cov_types) {
    prob <- make_prob(sur_forms(), d, cv)
    ct <- lcsur_control(em_tol = 1e-14, em_maxit = 50)
    cache <- .fsur_gls_cache(prob, 1L, prob$w)
    th0 <- .fsur_start_theta(NULL, list(.fsur_gls_solve(cache, diag(3))),
                             prob)
    run <- .fsur_ecm1(th0, prob, ct, cache)
    expect_true(all(diff(run$trace) >= -1e-10 * abs(run$trace[-1])),
                info = cv)
  }
})

test_that("ECM stays monotone when the eigenvalue bound is active", {
  d <- sim_sur(200)
  prob <- make_prob(sur_forms(), d)
  prob$eig_lo <- 0.4
  prob$eig_hi <- 0.8
  ct <- lcsur_control(em_tol = 1e-14, em_maxit = 30)
  cache <- .fsur_gls_cache(prob, 1L, prob$w)
  th0 <- .fsur_start_theta(NULL, list(.fsur_gls_solve(cache, diag(3))), prob)
  run <- .fsur_ecm1(th0, prob, ct, cache)
  expect_true(run$eig_active)
  expect_true(all(diff(run$trace) >= -1e-10 * abs(run$trace[-1])))
  S <- .fsur_unpack(run$theta, prob$map)$Sigma[[1]]
  ev <- eigen(S, symmetric = TRUE)$values
  expect_true(all(ev >= 0.4 - 1e-10 & ev <= 0.8 + 1e-10))
})

test_that("ECM stops at em_maxit with status 'maxit'", {
  d <- sim_sur(100)
  f <- lcsur(sur_forms(), d, classes = 1,
             control = lcsur_control(em_maxit = 1, em_tol = 1e-15))
  expect_identical(f$model$starts$status, "maxit")
  expect_identical(f$model$starts$iterations, 1L)
  # Polishing still reaches the maximum
  g <- lcsur(sur_forms(), d, classes = 1)
  expect_equal(coef(f), coef(g), tolerance = 1e-6)
  # ... so the fit counts as converged (decision 12): ECM stopped at
  # em_maxit, but the polishing converged with a small gradient
  expect_identical(f$model$numerical$ecm_status, "maxit")
  expect_true(f$model$numerical$polish_converged)
  expect_true(f$converged)
  expect_false(any(grepl("did not converge", summary(f)$warnings)))
})

test_that("a solution converges by ECM or polishing, with small gradient", {
  # Regression test for decision 12 (Phase 6 review)
  ok <- list(converged = TRUE, max_grad = 1e-6)
  expect_true(.fsur_solution_converged("converged", ok))
  expect_true(.fsur_solution_converged("maxit", ok))
  expect_true(.fsur_solution_converged("direct", list(converged = NA,
                                                      max_grad = 1e-6)))
  expect_true(.fsur_solution_converged("converged",
                                       list(converged = FALSE,
                                            max_grad = 1e-6)))
  # Neither ECM nor polishing converged
  expect_false(.fsur_solution_converged("maxit", list(converged = FALSE,
                                                      max_grad = 1e-6)))
  expect_false(.fsur_solution_converged("maxit", list(converged = NA,
                                                      max_grad = 1e-6)))
  # A large gradient is never converged
  expect_false(.fsur_solution_converged("converged",
                                        list(converged = TRUE,
                                             max_grad = 1e-2)))
  expect_false(.fsur_solution_converged("converged",
                                        list(converged = TRUE,
                                             max_grad = NA)))
  # Without polishing, ECM must converge
  expect_warning(
    f <- lcsur(sur_forms(), sim_sur(100), classes = 1,
               control = lcsur_control(em_maxit = 1, em_tol = 1e-15,
                                       polish_maxit = 0)),
    "may not have converged")
  expect_false(f$converged)
})

test_that("Newton steps finish a polish that stops with a large gradient", {
  # Regression test (Phase 7 review): maxLik's Newton-Raphson stopped on its
  # relative function tolerance with max |gradient| 2e-4 (S8 replicate 11)
  d <- sim_sur(200)
  f <- lcsur(sur_forms(), d, classes = 1)
  prob <- make_prob(sur_forms(), d, K = 1)
  ct <- lcsur_control()
  th0 <- f$model$theta
  th <- th0 + 0.003 * seq_along(th0) / length(th0)
  expect_gt(max(abs(.fsur_gradient(th, prob))), 1)
  nf <- .fsur_newton_finish(th, prob, ct)
  expect_identical(nf$steps, 2L)
  expect_lt(max(abs(nf$gradient)), 1e-4)
  expect_gt(nf$loglik, .fsur_loglik(th, prob))
  expect_equal(nf$theta, th0, tolerance = 1e-6)
  expect_equal(nf$gradient, .fsur_gradient(nf$theta, prob))
  # At most `maxit` steps; none once the gradient is small
  expect_identical(.fsur_newton_finish(th, prob, ct, maxit = 1L)$steps, 1L)
  expect_identical(.fsur_newton_finish(nf$theta, prob, ct)$steps, 0L)
  # The polisher calls it when its own result has a large gradient
  pol <- .fsur_polish(th, prob, lcsur_control(polish_method = "NR",
                                              polish_maxit = 1))
  expect_match(pol$method, "+Newton", fixed = TRUE)
  expect_lte(pol$max_grad, 1e-4)
  # No step where -H is not positive definite: two equal classes
  d2 <- sim_sur(150)
  p2 <- make_prob(sur_forms(), d2, K = 2)
  t2 <- random_theta(p2, 1)
  c1 <- grep("^Component1:", names(t2))
  t2[sub("^Component1:", "Component2:", names(t2)[c1])] <- t2[c1]
  nf2 <- .fsur_newton_finish(t2, p2, ct)
  expect_identical(nf2$steps, 0L)
  expect_identical(unname(nf2$theta), unname(t2))
})

test_that("the convergence rule needs a small change and an Aitken check", {
  expect_false(.fsur_em_converged(c(-100), 1e-8))
  expect_false(.fsur_em_converged(c(-100, -99), 1e-8))
  expect_true(.fsur_em_converged(c(-100, -100), 1e-8))
  expect_true(.fsur_em_converged(c(-100.1, -100, -100), 1e-8))
  # Small change, but slowly converging: the Aitken limit is far away
  expect_false(.fsur_em_converged(c(-100, -100 + 1e-7,
                                    -100 + 1e-7 + 0.99e-7), 1e-8))
  # Geometric convergence close to the limit
  expect_true(.fsur_em_converged(c(-100 - 1e-8, -100 - 1e-9, -100 - 1e-10),
                                 1e-8))
})

test_that("algorithm = 'direct' reaches the same maximum", {
  d <- sim_sur(120)
  a <- lcsur(sur_forms(), d, classes = 1)
  b <- lcsur(sur_forms(), d, classes = 1,
             control = lcsur_control(algorithm = "direct"))
  expect_identical(b$model$starts$status, "direct")
  expect_equal(coef(a), coef(b), tolerance = 1e-6)
  expect_equal(a$loglik, b$loglik, tolerance = 1e-10)
  # Polishing can be switched off; ECM alone reaches the maximum here
  c0 <- lcsur(sur_forms(), d, classes = 1,
              control = lcsur_control(polish_maxit = 0, em_tol = 1e-14))
  expect_identical(c0$model$numerical$polish_method, "none")
  expect_equal(coef(a), coef(c0), tolerance = 1e-5)
})

# A soft start for a K-component problem: random posteriors through one
# pass of the conditional maximization steps.
soft_start <- function(prob, seed = 1) {
  tau <- withr::with_seed(seed, {
    G <- matrix(stats::rgamma(prob$n * prob$K, 1), prob$n, prob$K)
    G / rowSums(G)
  })
  .fsur_theta_from_tau(prob, tau, list(Sigma0 = diag(prob$M)))
}

test_that("mixture ECM never decreases the log-likelihood", {
  skip_on_cran()
  d <- sim_mix(300)
  ctl <- lcsur_control(em_tol = 1e-12)
  for (K in 2:3) {
    for (cv in cov_types) {
      prob <- make_prob(mix_forms(), d, cv, K = K)
      prob$min_n <- rep(1, K)
      r <- .fsur_ecm(soft_start(prob, K), prob, ctl, 200L)
      expect_true(r$status %in% c("converged", "maxit"), info = cv)
      tr <- r$trace
      expect_true(all(diff(tr) >= -1e-10 * abs(tr[-1])),
                  info = paste(K, cv))
      expect_gt(length(tr), 5L)
    }
  }
})

test_that("ECM stays monotone when the eigenvalue bound is active", {
  d <- sim_mix(300)
  for (cv in cov_types) {
    prob <- make_prob(mix_forms(), d, cv, K = 2)
    prob$min_n <- c(1, 1)
    # The smallest eigenvalue of class 2's covariance is about 0.4
    prob$eig_lo <- 0.6
    prob$eig_hi <- 0.9
    r <- .fsur_ecm(soft_start(prob, 5), prob, lcsur_control(), 200L)
    expect_true(r$eig_active, info = cv)
    tr <- r$trace
    expect_true(all(diff(tr) >= -1e-10 * abs(tr[-1])), info = cv)
    expect_true(.fsur_within_bounds(r$theta, prob))
  }
})

test_that("a vanishing component ends ECM as degenerate", {
  d <- sim_mix(200)
  prob <- make_prob(mix_forms(), d, K = 2)
  th <- soft_start(prob)
  p <- .fsur_unpack(th, prob$map)
  th <- .fsur_pack(p$beta, p$Sigma, prob$map,
                   list(c(`(Intercept)` = 0), c(`(Intercept)` = -40)))
  r <- .fsur_ecm(th, prob, lcsur_control(), 100L)
  expect_identical(r$status, "degenerate")
  expect_error(lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
                     control = lcsur_control(min_class_n = 150)),
               "No start gave a usable solution")
})

test_that("a two-class fit recovers the simulated classes", {
  skip_on_cran()
  d <- sim_mix(400)
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 6, seed = 1)
  expect_true(fit$converged)
  expect_lt(fit$model$numerical$max_gradient, 1e-4)
  cl <- max.col(fit$model$posterior)
  # Size order: class 1 is the larger (share 0.6) simulated class
  expect_gt(mean(cl == d$cl), 0.95)
  cf <- coef(fit)
  expect_equal(unname(cf[c("Component1:y1:x1", "Component2:y1:x1")]),
               c(0.5, -1), tolerance = 0.15)
  expect_equal(fit$class_sizes$posterior_share[1], 0.6, tolerance = 0.1)
  expect_length(fit$model$Sigma, 2L)
  # The number of parameters: 2 x (2 + 3) + 1 + 2 x 3
  expect_identical(fit$df, 17L)
  expect_true(all(c("Membership:Component1:(Intercept)",
                    "Component2:Sigma:y1:y2") %in% names(cf)))
  # Every covariance structure fits and the nested ones are ordered
  ll <- vapply(cov_types, function(cv)
    lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1,
          covariance = cv)$loglik, numeric(1))
  expect_gte(ll[["unrestricted"]], ll[["equal"]] - 1e-6)
  expect_gte(ll[["unrestricted"]], ll[["diagonal"]] - 1e-6)
  expect_gte(ll[["diagonal"]], ll[["diagonal_equal"]] - 1e-6)
  expect_gte(ll[["equal"]], ll[["diagonal_equal"]] - 1e-6)
})

test_that("lcsur and mixsur give the same mixture fit", {
  d <- sim_mix(200)
  a <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 2)
  b <- mixsur(mix_forms(), d, components = 2, n_starts = 4, seed = 2)
  expect_identical(coef(a), coef(b))
  expect_identical(a$class_sizes$label, c("Class 1", "Class 2"))
  expect_identical(b$class_sizes$label, c("Component 1", "Component 2"))
})
