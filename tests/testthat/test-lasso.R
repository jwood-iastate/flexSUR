# L1 penalties (Phase 11). Checks: the coordinate-descent solver against
# optim() on the penalized quadratic and its KKT conditions; the ECM is
# monotone in the penalized log-likelihood; the KKT conditions of the
# penalized log-likelihood at the fit (with the analytic gradient, checked
# against numDeriv elsewhere); the adaptive lasso recovers the zeros of
# simulated classes; the path, its BIC and the selected fit agree;
# standard errors of the zeros; shared and restricted coefficients;
# errors; the seed and the caller's RNG stream.

las_data <- function(n = 300, seed = 1) {
  withr::with_seed(seed, {
    d <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n),
                    x3 = stats::rnorm(n), x4 = stats::rnorm(n))
    cl <- sample(1:2, n, replace = TRUE)
    d$y1 <- ifelse(cl == 1, 1 + 2 * d$x1, -1 - 2 * d$x3) +
      stats::rnorm(n, sd = 0.5)
    d$y2 <- ifelse(cl == 1, 1.5 * d$x2, 2 + d$x4) + stats::rnorm(n, sd = 0.5)
  })
  d
}

las_forms <- function() {
  list(y1 = y1 ~ x1 + x2 + x3 + x4, y2 = y2 ~ x1 + x2 + x3 + x4)
}

# A problem with the L1 penalty at `lambda`.
las_prob <- function(formula, data, K, penalty = "lasso", lambda = 1,
                     ...) {
  a <- list(entry = "lcsur", formula = formula, data = data, classes = K,
            membership = ~ 1, covariance = "unrestricted",
            weight_type = "frequency", rpar_engine = "auto",
            rpar_draws = 500, correlated = FALSE, shared_rpar = FALSE,
            n_starts = 1, stderr = NULL,
            stderr_missing = TRUE, bootstraps = 200,
            control = lcsur_control(), keep_data = TRUE, verbose = FALSE,
            penalty = penalty)
  extra <- list(...)
  a[names(extra)] <- extra
  st <- .fsur_settings(a)
  design <- .fsur_design(st, data)
  map <- .fsur_map(st, design)
  prob <- .fsur_problem(st, design, map)
  prob$eig_lo <- 1e-10
  prob$eig_hi <- 1e10
  prob$lasso <- .fsur_lasso_setup(prob, penalty, design)
  prob$lasso$lambda <- lambda
  prob
}

test_that("coordinate descent solves the penalized quadratic", {
  withr::with_seed(3, {
    Z <- matrix(stats::rnorm(60 * 6), 60, 6)
    A <- crossprod(Z) / 10
    b <- stats::rnorm(6, sd = 3)
  })
  pw <- c(0, 2, 2, 0.5, 5, 1)
  x <- .fsur_cd_solve(A, b, pw, numeric(6))
  obj <- function(v) -(sum(b * v) - 0.5 * sum(v * (A %*% v)) -
                         sum(pw * abs(v)))
  ref <- stats::optim(solve(A, b), obj, method = "Nelder-Mead",
                      control = list(maxit = 20000, reltol = 1e-14))
  ref <- stats::optim(ref$par, obj, method = "BFGS",
                      control = list(reltol = 1e-14))
  expect_lte(obj(x), ref$value + 1e-8)
  # KKT: gradient zero at nonzero coordinates, within the penalty at zeros
  g <- b - drop(A %*% x)
  nz <- x != 0
  expect_true(any(!nz))
  expect_equal(g[nz], pw[nz] * sign(x[nz]), tolerance = 1e-8)
  expect_true(all(abs(g[!nz]) <= pw[!nz] + 1e-10))
  # Unpenalized: the solution of A x = b
  expect_equal(.fsur_cd_solve(A, b, numeric(6), numeric(6)), solve(A, b),
               tolerance = 1e-8)
})

test_that("penalized coefficients exclude intercepts and restrictions", {
  d <- las_data(150)
  prob <- las_prob(las_forms(), d, K = 2,
                   restrictions = "Class1:y2:x3 = 0",
                   shared = list(y1 = "x2"))
  pen <- prob$map$table$natural[prob$lasso$idx]
  expect_false(any(grepl("(Intercept)", pen, fixed = TRUE)))
  expect_false("Component1:y2:x3" %in% pen)
  expect_identical(sum(pen == "Shared:y1:x2"), 1L)
  expect_true("Component2:y2:x3" %in% pen)
  expect_equal(unname(prob$lasso$sd[pen == "Shared:y1:x2"]), stats::sd(d$x2))
  expect_error(las_prob(list(y1 ~ 1, y2 ~ 1), d, K = 1),
               "needs regression coefficients to penalize")
})

test_that("ECM is monotone in the penalized log-likelihood", {
  d <- las_data(200)
  for (shared in list(NULL, list(y2 = "x1"))) {
    prob <- las_prob(las_forms(), d, K = 2, lambda = 8, shared = shared)
    # From the unpenalized fit
    th <- lcsur(las_forms(), d, classes = 2, shared = shared, n_starts = 1,
                seed = 1, stderr = "none")$model$theta
    run <- .fsur_ecm(th, prob, lcsur_control(), 200L)
    expect_false(run$status %in% c("error", "degenerate"))
    expect_true(all(diff(run$trace) > -1e-8 * abs(run$trace[-1L])))
    expect_true(any(run$theta[prob$lasso$idx] == 0))
    # The trace is the penalized objective
    expect_equal(run$loglik, .fsur_objective(run$theta, prob))
  }
})

test_that("the fit satisfies the KKT conditions", {
  skip_on_cran()
  d <- las_data(250)
  fit <- lcsur(las_forms(), d, classes = 2, n_starts = 2, seed = 1,
               penalty = "lasso", lambda = 10)
  las <- fit$lasso
  expect_identical(las$chosen, "fixed")
  expect_equal(las$lambda, 10)
  prob <- las_prob(las_forms(), d, K = 2, lambda = 10)
  th <- fit$model$theta
  g <- .fsur_gradient(th, prob)
  idx <- prob$lasso$idx
  lw <- 10 * prob$lasso$w
  b <- th[idx]
  expect_true(any(b == 0))
  expect_identical(sort(fit$lasso$zero),
                   sort(prob$map$table$natural[idx][b == 0]))
  # Nonzero: score = lambda w sign(b); zero: |score| <= lambda w
  expect_equal(unname(g[idx][b != 0]), unname(lw * sign(b))[b != 0],
               tolerance = 1e-4)
  expect_true(all(abs(g[idx][b == 0]) <= lw[b == 0] + 1e-6))
  other <- setdiff(seq_along(th), idx)
  expect_lt(max(abs(g[other])), 1e-4)
  expect_lt(fit$model$numerical$max_gradient, 1e-4)
  expect_true(fit$converged)
  # A larger lambda gives a smaller penalized-coefficient l1 norm
  fit2 <- lcsur(las_forms(), d, classes = 2, n_starts = 2, seed = 1,
                penalty = "lasso", lambda = 40)
  w <- prob$lasso$w
  expect_lt(sum(w * abs(fit2$model$theta[idx])), sum(w * abs(b)))
})

test_that("one class and one equation: lasso with sigma at the solution", {
  d <- las_data(200)
  fit <- lcsur(y1 ~ x1 + x2 + x3 + x4, d, classes = 1, penalty = "lasso",
               lambda = 30)
  b <- coef(fit)[c("Component1:y1:x1", "Component1:y1:x2",
                   "Component1:y1:x3", "Component1:y1:x4")]
  s2 <- unname(coef(fit)["Component1:Sigma:y1:y1"])
  # Given sigma^2, the coefficients are the lasso of y on x with penalty
  # sigma^2 lambda sd(x_j), solved here by coordinate descent on the
  # centred data (the intercept is unpenalized)
  X <- scale(as.matrix(d[c("x1", "x2", "x3", "x4")]), scale = FALSE)
  y <- d$y1 - mean(d$y1)
  sdx <- apply(X, 2, stats::sd)
  ref <- .fsur_cd_solve(crossprod(X), drop(crossprod(X, y)),
                        s2 * 30 * sdx, numeric(4))
  expect_equal(unname(b), ref, tolerance = 1e-5)
  # and sigma^2 is the mean squared residual
  r <- d$y1 - fitted(fit)[, "y1"]
  expect_equal(s2, mean(r^2), tolerance = 1e-6)
})

test_that("the adaptive lasso recovers the zeros and the path agrees", {
  skip_on_cran()
  d <- las_data(400)
  fit <- lcsur(las_forms(), d, classes = 2, n_starts = 3, seed = 2,
               penalty = "adaptive",
               control = lcsur_control(n_lambda = 10))
  las <- fit$lasso
  expect_identical(las$chosen, "BIC")
  path <- las$path
  # n_lambda values evenly spaced on the log scale (and more above them
  # only when the lowest BIC was at the top)
  expect_gte(nrow(path), 10L)
  expect_equal(diff(log(path$lambda)),
               rep(diff(log(path$lambda[1:2])), nrow(path) - 1L))
  expect_equal(path$lambda[10] / path$lambda[1], 1 / 1e-3)
  expect_true(all(path$start %in% c("unpenalized", "zero")))
  expect_identical(which(path$selected), which.min(path$BIC))
  expect_equal(fit$BIC, path$BIC[path$selected])
  expect_equal(fit$loglik, path$loglik[path$selected])
  expect_equal(fit$df, path$df[path$selected])
  expect_equal(las$lambda, path$lambda[path$selected])
  # True nonzero slopes: class with y1 ~ x1, y2 ~ x2; class with y1 ~ x3,
  # y2 ~ x4
  b <- coef(fit)
  nz <- setdiff(las$penalized, las$zero)
  k1 <- if (abs(b["Component1:y1:x1"]) > 1) 1 else 2
  k2 <- 3 - k1
  truth <- c(paste0("Component", k1, c(":y1:x1", ":y2:x2")),
             paste0("Component", k2, c(":y1:x3", ":y2:x4")))
  expect_setequal(nz, truth)
  # Standard errors: none for the zeros, finite for the others
  s <- summary(fit)
  cf <- s$coefficients
  expect_true(all(is.na(cf$std.error[cf$zero])))
  expect_true(all(is.finite(cf$std.error[cf$block == "regression" &
                                           !cf$zero])))
  expect_identical(sort(cf$term[cf$zero]), sort(las$zero))
  V <- vcov(fit)
  expect_true(all(V[las$zero, ] == 0))
  td <- tidy(fit)
  expect_true(all(is.na(td$std.error[td$term %in% las$zero])))
  out <- capture.output(print(s))
  expect_true(any(grepl("Adaptive lasso penalty: lambda = ", out)))
  expect_true(any(grepl("(zero)", out, fixed = TRUE)))
  # Robust standard errors also have zero rows for the zeros
  fr <- lcsur(las_forms(), d, classes = 2, n_starts = 3, seed = 2,
              penalty = "adaptive", lambda = las$lambda, stderr = "robust")
  expect_equal(coef(fr), coef(fit), tolerance = 1e-5)
  expect_true(all(vcov(fr)[las$zero, ] == 0))
  expect_true(all(is.finite(diag(vcov(fr)))))
})

test_that("penalty arguments are checked", {
  d <- las_data(100)
  expect_error(lcsur(las_forms(), d, classes = 1, penalty = "ridge"),
               "`penalty` must be")
  expect_error(lcsur(las_forms(), d, classes = 1, penalty = "lasso",
                     lambda = -1), "`lambda` must be")
  expect_error(lcsur(las_forms(), d, classes = 1, penalty = "lasso",
                     lambda = NA), "`lambda` must be")
  expect_warning(lcsur(las_forms(), d, classes = 1, lambda = 2),
                 "`lambda` is used only with `penalty`")
  expect_error(lcsur(las_forms(), d, classes = 1, penalty = "lasso",
                     stderr = "boot"), "not available with `penalty`")
  expect_error(lcsur(las_forms(), d, classes = 1, penalty = "lasso",
                     control = lcsur_control(algorithm = "direct")),
               "needs algorithm = \"ecm\"")
  expect_error(lcsur_control(n_lambda = 1), "`n_lambda`")
  expect_error(lcsur_control(lambda_min_ratio = 1), "`lambda_min_ratio`")
})

test_that("penalized fits use the seed and leave the RNG stream alone", {
  skip_on_cran()
  d <- las_data(150)
  set.seed(42)
  before <- .Random.seed
  f1 <- lcsur(las_forms(), d, classes = 2, n_starts = 2, seed = 5,
              penalty = "lasso", control = lcsur_control(n_lambda = 4))
  expect_identical(.Random.seed, before)
  f2 <- lcsur(las_forms(), d, classes = 2, n_starts = 2, seed = 5,
              penalty = "lasso", control = lcsur_control(n_lambda = 4))
  expect_identical(coef(f1), coef(f2))
  expect_identical(f1$lasso$path, f2$lasso$path)
  expect_identical(f1$model$seed, 5L)
})
