# Serial correlation within units (Phase 11). Checks: the log-likelihood
# against the multivariate normal density of each unit's whole error
# vector (stationary AR(1) covariances, with gaps); the analytic gradient
# against numDeriv for several covariance structures and shared
# coefficients; rho = 0 gives the model without serial correlation;
# stats::arima() (exact Gaussian ML of a regression with AR(1) errors) as
# the oracle of one class, one equation and one long series; ECM is
# monotone; resampled units keep their serial structure; recovery of the
# autocorrelations; methods; errors; the RNG stream.

ar_data <- function(G = 60, Tn = 5, seed = 1, drop = 0) {
  withr::with_seed(seed, {
    d <- expand.grid(t = seq_len(Tn), id = seq_len(G))
    d$x1 <- stats::rnorm(nrow(d))
    d$x2 <- stats::rnorm(nrow(d))
    d$z <- stats::rnorm(G)[d$id]
    cl <- sample(1:2, G, replace = TRUE)[d$id]
    rho <- list(c(0.6, 0.3), c(-0.3, 0.7))
    Sig <- list(matrix(c(1, 0.5, 0.5, 1), 2),
                matrix(c(0.5, -0.2, -0.2, 0.8), 2))
    E <- matrix(0, nrow(d), 2)
    for (g in seq_len(G)) {
      r <- which(d$id == g)
      k <- cl[r[1L]]
      Gam <- Sig[[k]] / (1 - outer(rho[[k]], rho[[k]]))
      e <- drop(stats::rnorm(2) %*% chol(Gam))
      for (j in seq_along(r)) {
        if (j > 1L) e <- rho[[k]] * e + drop(stats::rnorm(2) %*% chol(Sig[[k]]))
        E[r[j], ] <- e
      }
    }
    d$y1 <- ifelse(cl == 1, 1 + d$x1, -1 + 0.5 * d$x2) + E[, 1]
    d$y2 <- ifelse(cl == 1, 2 * d$x2, 1 - d$x1) + E[, 2]
    if (drop > 0) d <- d[-sample(nrow(d), drop), ]
    # rows out of time order within units
    d <- d[sample(nrow(d)), ]
  })
  rownames(d) <- NULL
  d
}

ar_forms <- function() list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x1 + x2)

# A problem with serial correlation over `t` within `id`.
ar_prob <- function(formula, data, K, covariance = "unrestricted", ...) {
  prob <- make_prob(formula, data, covariance = covariance, K = K,
                    group_var = "id", time_var = "t", ...)
  prob$ar <- .fsur_ar_setup(prob, data$t, "t")
  prob
}

# The log-likelihood from each unit's whole error vector.
ar_direct_loglik <- function(theta, prob, data) {
  p <- .fsur_unpack(theta, prob$map)
  lp <- .fsur_log_prior(theta, prob)
  M <- prob$M
  ll <- 0
  for (g in seq_len(prob$G)) {
    rows <- prob$unit_rows[[g]]
    rows <- rows[order(data$t[rows])]
    tt <- data$t[rows]
    nT <- length(rows)
    lk <- numeric(prob$K)
    for (k in seq_len(prob$K)) {
      mu <- .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]],
                        prob$n)[rows, , drop = FALSE]
      rk <- p$rho[[k]]
      Gam <- p$Sigma[[k]] / (1 - outer(rk, rk))
      V <- matrix(0, M * nT, M * nT)
      for (a in seq_len(nT)) {
        for (b in seq_len(nT)) {
          lag <- abs(tt[a] - tt[b])
          V[(a - 1) * M + seq_len(M), (b - 1) * M + seq_len(M)] <-
            if (tt[a] >= tt[b]) diag(rk^lag, M) %*% Gam else
              Gam %*% diag(rk^lag, M)
        }
      }
      lk[k] <- lp[g, k] + mvtnorm::dmvnorm(
        as.vector(t(prob$Y[rows, , drop = FALSE] - mu)), sigma = V,
        log = TRUE)
    }
    ll <- ll + max(lk) + log(sum(exp(lk - max(lk))))
  }
  ll
}

ar_theta <- function(prob, seed) {
  th <- random_theta(prob, seed)
  th[prob$map$ar_all] <- withr::with_seed(seed + 100, stats::runif(
    length(prob$map$ar_all), -1, 1))
  th
}

test_that("the log-likelihood is that of each unit's error vector", {
  skip_if_not_installed("mvtnorm")
  d <- ar_data(G = 25, drop = 20)
  for (cv in c("unrestricted", "diagonal", "equal")) {
    prob <- ar_prob(ar_forms(), d, K = 2, covariance = cv)
    expect_true(any(prob$ar$h > 1))
    th <- ar_theta(prob, 3)
    expect_equal(.fsur_loglik(th, prob), ar_direct_loglik(th, prob, d),
                 tolerance = 1e-10)
  }
})

test_that("rho = 0 gives the model without serial correlation", {
  d <- ar_data(G = 25, drop = 10)
  prob <- ar_prob(ar_forms(), d, K = 2)
  p0 <- make_prob(ar_forms(), d, K = 2, group_var = "id")
  th <- random_theta(prob, 2)
  th[prob$map$ar_all] <- 0
  th0 <- th[p0$map$names]
  expect_equal(.fsur_loglik(th, prob), .fsur_loglik(th0, p0),
               tolerance = 1e-12)
})

test_that("the analytic gradient matches numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- ar_data(G = 20, drop = 12)
  for (cv in c("unrestricted", "diagonal_equal", "equal")) {
    prob <- ar_prob(ar_forms(), d, K = 2, covariance = cv,
                    shared = list(y2 = "x1"), membership = ~ z)
    th <- ar_theta(prob, 5)
    g <- .fsur_gradient(th, prob)
    gn <- numDeriv::grad(function(x) .fsur_loglik(x, prob), th)
    expect_equal(unname(g), gn, tolerance = 1e-6)
  }
})

test_that("one class and one series: stats::arima() is the oracle", {
  withr::with_seed(11, {
    n <- 300
    x <- stats::rnorm(n)
    e <- stats::arima.sim(list(ar = 0.55), n, sd = 0.8)
    d <- data.frame(id = 1, t = seq_len(n), x = x, y = 1 + 2 * x + e)
  })
  fit <- lcsur(y ~ x, d, classes = 1, group_var = "id", time_var = "t")
  ref <- stats::arima(d$y, order = c(1, 0, 0), xreg = d$x, method = "ML",
                      optim.control = list(reltol = 1e-12))
  expect_equal(fit$loglik, ref$loglik, tolerance = 1e-6)
  cf <- coef(fit)
  expect_equal(unname(cf["Component1:rho:y"]), unname(ref$coef["ar1"]),
               tolerance = 1e-4)
  expect_equal(unname(cf["Component1:y:(Intercept)"]),
               unname(ref$coef["intercept"]), tolerance = 1e-4)
  expect_equal(unname(cf["Component1:y:x"]), unname(ref$coef["d$x"]),
               tolerance = 1e-4)
  expect_equal(unname(cf["Component1:Sigma:y:y"]), ref$sigma2,
               tolerance = 1e-4)
  expect_lt(fit$model$numerical$max_gradient, 1e-4)
})

test_that("ECM is monotone and resampled units keep their structure", {
  d <- ar_data(G = 40, drop = 15)
  # (without polishing: the gradient warning is expected)
  fit <- suppressWarnings(lcsur(
    ar_forms(), d, classes = 2, group_var = "id", time_var = "t",
    n_starts = 2, seed = 3,
    control = lcsur_control(short_em_iter = 2, polish_maxit = 0)))
  tr <- fit$model$numerical$ecm_trace
  expect_gt(length(tr), 3L)
  expect_true(all(diff(tr) > -1e-8 * abs(tr[-1L])))
  prob <- ar_prob(ar_forms(), d, K = 2)
  th <- fit$model$theta
  e <- .fsur_eval(th, prob)
  i <- c(3L, 3L, 1L, 7L)
  pb <- .fsur_subset_problem(prob, i)
  eb <- .fsur_eval(th, pb)
  expect_equal(eb$ll_i, e$ll_i[i], tolerance = 1e-12)
})

test_that("the autocorrelations are recovered", {
  skip_on_cran()
  d <- ar_data(G = 200, Tn = 6, seed = 4, drop = 60)
  fit <- lcsur(ar_forms(), d, classes = 2, group_var = "id", time_var = "t",
               n_starts = 4, seed = 1)
  expect_true(fit$converged)
  r <- coef(fit, block = "ar")
  k1 <- if (coef(fit)["Component1:y1:x1"] > 0.5) 1 else 2
  k2 <- 3 - k1
  est <- c(r[paste0("Component", k1, ":rho:", c("y1", "y2"))],
           r[paste0("Component", k2, ":rho:", c("y1", "y2"))])
  se <- sqrt(diag(vcov(fit, block = "ar")))[names(est)]
  z <- (est - c(0.6, 0.3, -0.3, 0.7)) / se
  expect_true(all(abs(z) < 4))
  s <- summary(fit)
  out <- capture.output(print(s))
  expect_true(any(grepl("AR(1) errors over `t`", out, fixed = TRUE)))
  expect_true(any(grepl("Autocorrelation of the errors", out,
                        fixed = TRUE)))
  expect_true(any(grepl("Innovation covariance", out, fixed = TRUE)))
})

test_that("methods work with serial correlation", {
  skip_on_cran()
  d <- ar_data(G = 40, drop = 10)
  fit <- lcsur(ar_forms(), d, classes = 2, group_var = "id", time_var = "t",
               n_starts = 2, seed = 2)
  set.seed(9)
  before <- .Random.seed
  s1 <- simulate(fit, nsim = 2, seed = 4)
  expect_identical(.Random.seed, before)
  expect_identical(simulate(fit, nsim = 2, seed = 4), s1)
  expect_identical(dim(as.matrix(s1[[1]])), c(nrow(d), 2L))
  dens <- predict(fit, type = "density")
  expect_true(all(is.finite(dens)))
  # Each row on its own: the stationary covariance Gamma
  p <- .fsur_unpack(fit$model$theta, fit$model$pmap)
  pr <- .fsur_new_problem(fit, by_row = TRUE)$prob
  expect_true(all(is.na(pr$ar$prev)))
  cp <- class_probs(fit, conditioning = "posterior")
  expect_equal(unname(as.matrix(cp)), unname(fit$model$posterior),
               tolerance = 1e-8)
  expect_identical(length(coef(fit, block = "ar")), 4L)
  expect_true(all(is.finite(sqrt(diag(vcov(fit, type = "robust"))))))
  # The serial structure on new data needs its periods
  nd <- d
  nd$t <- NULL
  expect_error(class_probs(fit, newdata = nd, conditioning = "posterior"),
               "`time_var` column")
})

test_that("time_var is checked", {
  d <- ar_data(G = 15)
  expect_error(lcsur(ar_forms(), d, classes = 1, time_var = "t"),
               "needs `group_var`")
  expect_error(lcsur(ar_forms(), d, classes = 1, group_var = "id",
                     time_var = c("t", "id")), "`time_var` must be")
  expect_error(lcsur(ar_forms(), d, classes = 1, group_var = "id",
                     time_var = "time"), "not a column")
  expect_error(lcsur(ar_forms(), d, classes = 1, group_var = "id",
                     time_var = "t", family = "t"), "not available with")
  expect_error(lcsur(ar_forms(), d, classes = 1, group_var = "id",
                     time_var = "t", stderr = "boot"),
               "Bootstrap standard errors are not available")
  expect_error(lcsur(ar_forms(), d, classes = 1, group_var = "id",
                     time_var = "t", covariance = "VEV"),
               "eigen-decomposition")
  dd <- d
  dd$t[dd$id == 2][1:2] <- 1
  expect_error(lcsur(ar_forms(), dd, classes = 1, group_var = "id",
                     time_var = "t"), "same `time_var` value")
  dd <- d
  dd$t <- dd$t + 0.5 * (dd$id == 3 & dd$t == 2)
  expect_error(lcsur(ar_forms(), dd, classes = 1, group_var = "id",
                     time_var = "t"), "whole numbers")
  dd <- d
  dd$t <- as.Date("2025-01-01") + dd$t
  f1 <- lcsur(ar_forms(), dd, classes = 1, group_var = "id",
              time_var = "t")
  f2 <- lcsur(ar_forms(), d, classes = 1, group_var = "id", time_var = "t")
  expect_equal(coef(f1), coef(f2))
})

test_that("start values can give the autocorrelations", {
  d <- ar_data(G = 30)
  f0 <- lcsur(ar_forms(), d, classes = 1, group_var = "id", time_var = "t")
  st <- coef(f0)
  f1 <- lcsur(ar_forms(), d, classes = 1, group_var = "id", time_var = "t",
              start = st)
  expect_equal(coef(f1), coef(f0), tolerance = 1e-5)
  st["Component1:rho:y1"] <- 1.2
  expect_error(lcsur(ar_forms(), d, classes = 1, group_var = "id",
                     time_var = "t", start = st), "must be in \\(-1, 1\\)")
})
