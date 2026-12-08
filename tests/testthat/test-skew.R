# Skewed classes (family = "sn", "st"; Phase 11, group 3). Checks: the
# row log-density against numerical integration of the hidden-truncation
# form, delta = 0 gives the normal and t classes, the gradient against
# numDeriv (also with eigen and diagonal covariances and panels), the ECM
# is monotone, the means, covariances and draws, recovery of one-class
# parameters, errors, starts and the RNG.

sk_data <- function(n = 300, seed = 1, nu = NULL, K = 1) {
  withr::with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- stats::rnorm(n)
    z <- rep(stats::rnorm(n / 2), each = 2)
    cl <- if (K == 1) rep(1L, n) else sample(1:2, n, TRUE)
    L <- t(chol(matrix(c(1, 0.4, 0.4, 1), 2)))
    dl <- list(c(2, -1), c(-1.5, 1.5))
    E <- matrix(stats::rnorm(2 * n), n) %*% t(L)
    for (k in unique(cl)) {
      i <- cl == k
      E[i, ] <- E[i, ] + outer(abs(stats::rnorm(sum(i))), dl[[k]])
    }
    if (!is.null(nu)) E <- E / sqrt(stats::rgamma(n, nu / 2, nu / 2))
    b0 <- c(1, 8)[cl]
    data.frame(x1, x2, z, cl, g = rep(seq_len(n / 2), each = 2),
               y1 = b0 + 0.5 * x1 + E[, 1], y2 = -b0 + x2 + E[, 2])
  })
}

sk_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2)

# Log-density of row i by integrating the hidden-truncation form over the
# latent |U0| (and w ~ Gamma(nu/2, nu/2) for st)
sk_num_logdens <- function(e, Sigma, delta, nu = NULL) {
  Si <- solve(Sigma)
  M <- length(e)
  dens_tau <- function(t, w = 1) vapply(t, function(tt) {
    r <- e - delta * tt
    w^(M / 2) * exp(-0.5 * w * drop(t(r) %*% Si %*% r)) /
      ((2 * pi)^(M / 2) * sqrt(det(Sigma))) *
      2 * sqrt(w) * stats::dnorm(sqrt(w) * tt)
  }, numeric(1))
  if (is.null(nu)) {
    return(log(stats::integrate(dens_tau, 0, Inf, rel.tol = 1e-11)$value))
  }
  inner <- function(ws) vapply(ws, function(w)
    stats::integrate(function(t) dens_tau(t, w), 0, Inf,
                     rel.tol = 1e-11)$value * stats::dgamma(w, nu / 2, nu / 2),
    numeric(1))
  log(stats::integrate(inner, 0, Inf, rel.tol = 1e-10)$value)
}

test_that("the row log-density matches numerical integration", {
  skip_on_cran()
  d <- sk_data(40)
  for (fam in c("sn", "st")) {
    prob <- make_prob(sk_forms(), d, K = 1, family = fam)
    th <- random_theta(prob, 3)
    th[prob$map$skew_all] <- c(0.7, -0.4)
    e <- .fsur_eval(th, prob)
    p <- e$pars
    nu <- if (fam == "st") p$tail[[1]]$df
    for (i in c(3, 17)) {
      ei <- e$comps[[1]]$E[i, ]
      expect_equal(e$comps[[1]]$logdens[i],
                   sk_num_logdens(ei, p$Sigma[[1]], p$skew[[1]], nu),
                   tolerance = 1e-7, label = paste(fam, i))
    }
  }
})

test_that("delta = 0 gives the normal and t classes", {
  d <- sk_data(60)
  for (fam in c("sn", "st")) {
    ps <- make_prob(sk_forms(), d, K = 2, family = fam)
    pn <- make_prob(sk_forms(), d, K = 2,
                    family = if (fam == "sn") "normal" else "t")
    th <- random_theta(pn, 5)
    ths <- .fsur_pack(.fsur_unpack(th, pn$map)$beta,
                      .fsur_unpack(th, pn$map)$Sigma, ps$map,
                      .fsur_unpack(th, pn$map)$gamma,
                      tail = .fsur_unpack(th, pn$map)$tail)
    expect_equal(.fsur_loglik(ths, ps), .fsur_loglik(th, pn),
                 tolerance = 1e-10, label = fam)
  }
})

test_that("the gradient matches numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- sk_data(80, K = 2)
  cases <- list(
    list(family = "sn"),
    list(family = "st"),
    list(family = "sn", covariance = "diagonal"),
    list(family = "st", covariance = "VVE"),
    list(family = "sn", membership = ~ z, group_var = "g"))
  for (cs in cases) {
    prob <- do.call(make_prob, c(list(sk_forms(), d, K = 2), cs))
    th <- random_theta(prob, 7)
    th[prob$map$skew_all] <- c(0.8, -0.5, -0.6, 0.9)
    g <- .fsur_gradient(th, prob)
    gn <- numDeriv::grad(function(x) .fsur_loglik(x, prob), th)
    expect_equal(unname(g), gn, tolerance = 1e-6,
                 label = paste(unlist(lapply(cs, format)), collapse = " "))
  }
})

test_that("the ECM is monotone", {
  skip_on_cran()
  d <- sk_data(200, K = 2)
  for (fam in c("sn", "st")) {
    for (cv in c("unrestricted", "equal")) {
      prob <- make_prob(sk_forms(), d, K = 2, family = fam, covariance = cv)
      base <- .fsur_baseline(prob, lcsur_control())
      prob$eig_lo <- base$eig_lo
      prob$eig_hi <- base$eig_hi
      tau <- cbind(d$cl == 1, d$cl == 2) * 0.8 + 0.1
      th <- .fsur_theta_from_tau(prob, tau, base)
      run <- .fsur_ecm(th, prob, lcsur_control(), 400L)
      expect_true(all(diff(run$trace) > -1e-8 * abs(run$trace[-1])),
                  label = paste(fam, cv))
      expect_true(run$status %in% c("converged", "maxit"),
                  label = paste(fam, cv))
    }
  }
})

test_that("means, covariances and draws agree", {
  L <- t(chol(matrix(c(1, 0.3, 0.3, 2), 2)))
  dl <- c(1.5, -0.8)
  for (fam in c("sn", "st")) {
    tk <- if (fam == "st") list(df = 7)
    E <- withr::with_seed(9, .fsur_skew_draw(4e5, L, dl, fam, tk))
    kap <- .fsur_skew_kappa(fam, tk)
    expect_equal(colMeans(E), kap * dl, tolerance = 0.02, label = fam)
    expect_equal(stats::cov(E),
                 .fsur_skew_cov(tcrossprod(L), dl, fam, tk),
                 tolerance = 0.03, label = fam)
  }
  expect_true(is.na(.fsur_skew_kappa("st", list(df = 1))))
  expect_true(all(is.infinite(.fsur_skew_cov(diag(2), dl, "st",
                                             list(df = 2)))))
})

test_that("fitted values are the class means, and the fit prints", {
  d <- sk_data(300)
  fit <- lcsur(sk_forms(), d, classes = 1, family = "sn")
  b <- fit$model$beta$Component1
  dl <- coef(fit, block = "skew")
  mu <- cbind(drop(cbind(1, d$x1) %*% b$y1), drop(cbind(1, d$x2) %*% b$y2))
  expect_equal(unname(fitted(fit)), unname(sweep(mu, 2L,
                                                 sqrt(2 / pi) * dl, `+`)),
               tolerance = 1e-10)
  expect_identical(names(dl), c("Component1:delta:y1", "Component1:delta:y2"))
  out <- utils::capture.output(print(summary(fit)))
  expect_true(any(grepl("Skewness (delta, by equation)", out, fixed = TRUE)))
  expect_true(any(grepl("Scale matrix", out, fixed = TRUE)))
  expect_true(any(grepl("skew-normal errors", out, fixed = TRUE)))
  tb <- tidy(fit)
  expect_true(all(is.finite(tb$statistic[tb$block == "skew"])))
  expect_error(residuals(fit, type = "quantile"), "not available for skewed")
  expect_true(all(is.finite(residuals(fit, type = "mahalanobis"))))
  sim <- simulate(fit, nsim = 2, seed = 3)
  expect_identical(length(sim), 2L)
})

test_that("one-class parameters are recovered", {
  skip_on_cran()
  d <- sk_data(3000, seed = 3)
  fit <- lcsur(sk_forms(), d, classes = 1, family = "sn")
  cf <- coef(fit)
  expect_equal(unname(cf[c("Component1:delta:y1", "Component1:delta:y2")]),
               c(2, -1), tolerance = 0.1)
  expect_equal(unname(cf[c("Component1:y1:x1", "Component1:y2:x2")]),
               c(0.5, 1), tolerance = 0.05)
  dt <- sk_data(3000, seed = 3, nu = 5)
  ft <- lcsur(sk_forms(), dt, classes = 1, family = "st")
  expect_equal(unname(coef(ft, block = "tail")), 5, tolerance = 0.3)
  expect_equal(unname(coef(ft, block = "skew")), c(2, -1), tolerance = 0.1)
})

test_that("two separated skewed classes are recovered", {
  skip_on_cran()
  d <- sk_data(1200, seed = 4, K = 2)
  fit <- lcsur(sk_forms(), d, classes = 2, family = "sn", n_starts = 4,
               seed = 1, stderr = "none")
  dl <- coef(fit, block = "skew")
  # Class 1 of the fit is the one with the smaller y1 intercept
  k1 <- which.min(c(fit$model$beta$Component1$y1[1],
                    fit$model$beta$Component2$y1[1]))
  # The fit is at least as good as the true parameters
  prob <- make_prob(sk_forms(), d, K = 2, family = "sn")
  L <- t(chol(matrix(c(1, 0.4, 0.4, 1), 2)))
  bt <- list(list(c(1, 0.5), c(-1, 1)), list(c(8, 0.5), c(-8, 1)))
  dt <- list(c(2, -1), c(-1.5, 1.5))
  pr <- c(mean(d$cl == 1), mean(d$cl == 2))
  if (k1 == 2L) {
    bt <- rev(bt)
    dt <- rev(dt)
    pr <- rev(pr)
  }
  th <- .fsur_pack(bt, rep(list(tcrossprod(L)), 2), prob$map,
                   as.list(log(pr)), skew = dt)
  expect_gt(fit$loglik, .fsur_loglik(th, prob) - 1e-6)
  est <- c(dl[paste0("Component", k1, ":delta:", c("y1", "y2"))],
           dl[paste0("Component", 3 - k1, ":delta:", c("y1", "y2"))])
  expect_lt(max(abs(unname(est) - c(2, -1, -1.5, 1.5))), 0.5)
})

test_that("skewed classes refuse what they do not support", {
  d <- sk_data(60)
  expect_error(lcsur(sk_forms(), d, classes = 1, family = "sn",
                     missing = "mar"), "not available with missing")
  expect_error(lcsur(sk_forms(), d, classes = 1, family = "sn",
                     rpar_formula = list(y1 = ~ x1)), "need family")
  expect_error(lcsur(sk_forms(), d, classes = 1, family = "skew"),
               "must be \"normal\"")
})

test_that("starts: a given skewness is used, and the RNG is untouched", {
  d <- sk_data(200)
  f0 <- lcsur(sk_forms(), d, classes = 1, family = "sn", stderr = "none")
  st <- coef(f0)
  st[c("Component1:delta:y1", "Component1:delta:y2")] <- c(1, -0.5)
  expect_error(lcsur(sk_forms(), d, classes = 1, family = "sn",
                     start = st[names(st) != "Component1:delta:y2"]),
               "all of the skewness")
  set.seed(42)
  r0 <- stats::runif(1)
  set.seed(42)
  fit <- lcsur(sk_forms(), d, classes = 1, family = "sn", start = st,
               stderr = "none")
  expect_identical(stats::runif(1), r0)
  expect_true(is.finite(fit$loglik))
})
