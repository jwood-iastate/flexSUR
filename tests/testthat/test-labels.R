test_that("classes are ordered by size, by first-equation mean or not", {
  skip_on_cran()
  d <- sim_mix(300)
  a <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1)
  expect_true(all(diff(a$class_sizes$posterior_sum) <= 0))
  expect_setequal(a$model$numerical$label_permutation, 1:2)
  b <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1,
             control = lcsur_control(order_by = "first_equation_mean"))
  cf <- coef(b)
  expect_lt(cf[["Component1:y1:(Intercept)"]],
            cf[["Component2:y1:(Intercept)"]])
  expect_equal(b$loglik, a$loglik, tolerance = 1e-10)
  # In this sample the larger class has the larger mean of y1, so the two
  # orders are reversed
  expect_equal(unname(cf["Component1:y1:x1"]),
               unname(coef(a)["Component2:y1:x1"]), tolerance = 1e-6)
  c0 <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1,
              control = lcsur_control(order_by = "none"))
  expect_identical(c0$model$numerical$label_permutation, 1:2)
  expect_equal(c0$loglik, a$loglik, tolerance = 1e-10)
})

test_that("relabelling leaves the likelihood unchanged and permutes priors", {
  d <- sim_mix(100)
  for (cv in cov_types) {
    prob <- make_prob(mix_forms(), d, cv, K = 3)
    th <- random_theta(prob, 7)
    perm <- c(3L, 1L, 2L)
    th2 <- .fsur_permute(th, prob$map, perm)
    expect_equal(.fsur_loglik(th2, prob), .fsur_loglik(th, prob),
                 tolerance = 1e-12)
    e1 <- .fsur_eval(th, prob)
    e2 <- .fsur_eval(th2, prob)
    expect_equal(e2$tau, e1$tau[, perm], tolerance = 1e-12)
    expect_equal(exp(e2$log_prior), exp(e1$log_prior[, perm]),
                 tolerance = 1e-12)
    # And back again
    expect_equal(.fsur_permute(th2, prob$map, order(perm)), th,
                 tolerance = 1e-12)
  }
})

test_that("permutations are complete and alignment recovers a relabelling", {
  skip_on_cran()
  P <- .fsur_perms(4)
  expect_identical(dim(P), c(24L, 4L))
  expect_identical(anyDuplicated(apply(P, 1L, paste, collapse = "")), 0L)
  expect_identical(.fsur_perms(1), matrix(1L, 1L, 1L))

  d <- sim_mix(200)
  fit <- lcsur(mix_forms(), d, classes = 3, n_starts = 4, seed = 1)
  prob <- make_prob(mix_forms(), d, K = 3)
  th0 <- fit$model$theta
  tau0 <- .fsur_eval(th0, prob)$tau
  for (q in list(c(2L, 3L, 1L), c(3L, 2L, 1L), 1:3)) {
    th1 <- .fsur_permute(th0, prob$map, q)
    al <- .fsur_align(tau0, .fsur_eval(th1, prob)$tau)
    expect_identical(as.integer(al$perm), order(q))
    expect_equal(.fsur_permute(th1, prob$map, al$perm), th0,
                 tolerance = 1e-12)
  }
  # Indistinguishable components are flagged
  flat <- matrix(1 / 3, 50, 3)
  expect_true(.fsur_align(flat, flat)$ambiguous)
  # Greedy alignment beyond six components
  K <- 7
  cl <- rep(seq_len(K), each = 10)
  t0 <- .fsur_onehot(cl, K) * 0.9 + 0.1 / K
  q <- c(4L, 7L, 1L, 2L, 6L, 3L, 5L)
  al <- .fsur_align(t0, t0[, q])
  expect_identical(as.integer(al$perm), order(q))
  expect_true(is.na(al$ambiguous))
})

test_that("bootstrap replicates are aligned with the estimates", {
  skip_on_cran()
  d <- sim_mix(300)
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
               stderr = "boot", bootstraps = 20)
  bt <- fit$model$boot
  expect_identical(bt$failures, 0L)
  expect_identical(bt$n_ambiguous, 0L)
  se <- sqrt(diag(vcov(fit)))
  # Switched replicates would put the replicate means of the component
  # coefficients far from the estimates
  z <- (colMeans(bt$natural) - coef(fit)) / se
  expect_true(all(abs(z) < 3))
  se_n <- sqrt(diag(vcov(fit, type = "normal")))
  expect_true(all(se / se_n > 0.4 & se / se_n < 2.5))
})
