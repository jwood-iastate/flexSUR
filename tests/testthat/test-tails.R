# Heavy-tailed classes (family = "cn" or "t"; Phase 10, P2). Checks: the
# arguments and parameter names, the unconstrained transforms and their
# Jacobian, the likelihood against brute force with mvtnorm densities
# (complete data, missing responses and panels), the gradient against
# numDeriv, alpha -> 0 and nu -> Inf reproduce the normal likelihood, the
# ECM is monotone, recovery of planted outliers, and the methods.

tl_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

# sim_mix() with a fraction of rows whose errors are inflated
tl_data <- function(n = 300, seed = 1, frac = 0.08, infl = 4) {
  d <- sim_mix(n, seed = seed)
  withr::with_seed(seed + 10, {
    bad <- stats::runif(n) < frac
    d$y1[bad] <- d$y1[bad] + stats::rnorm(sum(bad), sd = infl)
    d$y2[bad] <- d$y2[bad] + stats::rnorm(sum(bad), sd = infl)
  })
  d$bad <- bad
  d
}

# Brute-force log-likelihood: each unit's rows multiply their class
# densities (observed responses only), mixed over classes
tl_brute <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  fam <- prob$map$family
  K <- prob$K
  lp <- .fsur_log_prior(theta, prob)
  Yo <- .fsur_observed_Y(prob)
  G <- prob$G %||% prob$n
  unit <- prob$unit %||% seq_len(prob$n)
  rowdens <- sapply(seq_len(K), function(k) {
    mu <- .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n)
    tk <- p$tail[[k]]
    vapply(seq_len(prob$n), function(i) {
      o <- !is.na(Yo[i, ])
      S <- p$Sigma[[k]][o, o, drop = FALSE]
      y <- Yo[i, o]
      m <- mu[i, o]
      if (fam == "cn") {
        log((1 - tk$alpha) * mvtnorm::dmvnorm(y, m, S) +
              tk$alpha * mvtnorm::dmvnorm(y, m, tk$eta * S))
      } else if (fam == "t") {
        mvtnorm::dmvt(y, m, S, df = tk$df, log = TRUE)
      } else {
        mvtnorm::dmvnorm(y, m, S, log = TRUE)
      }
    }, numeric(1))
  })
  dim(rowdens) <- c(prob$n, K)
  A <- lp + rowsum(rowdens, unit, reorder = TRUE)
  ll <- apply(A, 1L, function(a) max(a) + log(sum(exp(a - max(a)))))
  sum((prob$wu %||% prob$w) * ll)
}

# A valid random theta (moderate tail parameters)
tl_theta <- function(prob, seed = 1) {
  th <- random_theta(prob, seed)
  tab <- prob$map$table
  th[tab$block == "tail"] <- withr::with_seed(seed, stats::runif(
    sum(tab$block == "tail"), -0.5, 1.5))
  th
}

test_that("family is validated and adds named tail parameters", {
  d <- tl_data(60)
  expect_error(make_prob(tl_forms(), d, K = 2, family = "laplace"),
               "`family` must be")
  expect_error(make_prob(tl_forms(), d, K = 2, family = "t",
                         rpar_formula = list(y1 = ~ 1)),
               "need family = \"normal\"")
  pc <- make_prob(tl_forms(), d, K = 2, family = "cn")
  expect_identical(pc$map$table$name[pc$map$tail_all],
                   c("Component1:logitAlpha", "Component1:logEtaM1",
                     "Component2:logitAlpha", "Component2:logEtaM1"))
  expect_identical(pc$map$natural[pc$map$tail_all + pc$map$nat_offset],
                   c("Component1:alpha", "Component1:eta",
                     "Component2:alpha", "Component2:eta"))
  pt <- make_prob(tl_forms(), d, K = 2, family = "t", covariance = "equal")
  expect_identical(pt$map$table$name[pt$map$tail_all],
                   c("Component1:logDF", "Component2:logDF"))
  pn <- make_prob(tl_forms(), d, K = 2)
  expect_length(pn$map$tail_all, 0L)
  expect_identical(pn$map$family, "normal")
})

test_that("tail transforms round-trip and the Jacobian matches numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- tl_data(60)
  for (fam in c("cn", "t")) {
    prob <- make_prob(tl_forms(), d, K = 2, family = fam)
    th <- tl_theta(prob, 3)
    p <- .fsur_unpack(th, prob$map)
    th2 <- .fsur_pack(p$beta, p$Sigma, prob$map, p$gamma, tail = p$tail)
    expect_equal(th2, th, tolerance = 1e-12)
    J <- .fsur_natural_jacobian(th, prob$map)
    Jn <- numDeriv::jacobian(function(x) .fsur_natural(x, prob$map), th)
    expect_equal(unname(J), Jn, tolerance = 1e-7)
    nat <- .fsur_natural(th, prob$map)
    if (fam == "cn") {
      a <- nat[grepl(":alpha$", names(nat))]
      expect_true(all(a > 0 & a < 0.5))
      expect_true(all(nat[grepl(":eta$", names(nat))] > 1))
    }
  }
  # Default starting values when no tail parameters are given
  prob <- make_prob(tl_forms(), d, K = 2, family = "cn")
  p <- .fsur_unpack(tl_theta(prob), prob$map)
  th <- .fsur_pack(p$beta, p$Sigma, prob$map)
  expect_equal(.fsur_unpack(th, prob$map)$tail[[2]],
               list(alpha = 0.05, eta = 5))
})

test_that("the likelihood matches brute force", {
  skip_if_not_installed("mvtnorm")
  d <- tl_data(120)
  for (fam in c("cn", "t")) {
    for (cv in c("unrestricted", "diagonal", "equal")) {
      prob <- make_prob(tl_forms(), d, K = 2, family = fam, covariance = cv)
      th <- tl_theta(prob, 2)
      expect_equal(.fsur_loglik(th, prob), tl_brute(th, prob),
                   tolerance = 1e-10)
    }
  }
})

test_that("the likelihood matches brute force with missing responses and panels", {
  skip_if_not_installed("mvtnorm")
  d <- tl_data(120)
  d$id <- rep(seq_len(40), each = 3)
  d$z <- rep(withr::with_seed(9, stats::rnorm(40)), each = 3)
  d$y1[c(2, 7, 30)] <- NA
  d$y2[c(5, 30 + 1, 77)] <- NA
  for (fam in c("cn", "t")) {
    prob <- make_prob(tl_forms(), d, K = 2, family = fam, missing = "mar",
                      group_var = "id", membership = ~ z)
    th <- tl_theta(prob, 4)
    expect_equal(.fsur_loglik(th, prob), tl_brute(th, prob),
                 tolerance = 1e-10)
  }
})

test_that("the gradient matches numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- tl_data(100)
  d$id <- rep(seq_len(50), each = 2)
  d$y2[c(3, 8, 41)] <- NA
  d$wt <- withr::with_seed(2, stats::runif(100, 0.5, 2))
  cfgs <- list(
    list(family = "cn"),
    list(family = "t"),
    list(family = "cn", covariance = "diagonal", membership = ~ x3),
    list(family = "t", covariance = "equal", missing = "mar"),
    list(family = "cn", missing = "mar", group_var = "id"),
    list(family = "t", shared = list(y1 = "x1"), weights = "wt"))
  for (cf in cfgs) {
    prob <- do.call(make_prob, c(list(tl_forms(), d, K = 2), cf))
    th <- tl_theta(prob, 5)
    g <- .fsur_gradient(th, prob)
    gn <- numDeriv::grad(function(x) .fsur_loglik(x, prob), th)
    expect_equal(unname(g), gn, tolerance = 1e-6, label = toString(cf))
  }
})

test_that("alpha -> 0 and nu -> Inf reproduce the normal likelihood", {
  d <- tl_data(80)
  pn <- make_prob(tl_forms(), d, K = 2)
  th0 <- random_theta(pn, 6)
  p <- .fsur_unpack(th0, pn$map)
  pc <- make_prob(tl_forms(), d, K = 2, family = "cn")
  thc <- .fsur_pack(p$beta, p$Sigma, pc$map, p$gamma,
                    tail = rep(list(list(alpha = 1e-200, eta = 3)), 2))
  expect_equal(.fsur_loglik(thc, pc), .fsur_loglik(th0, pn),
               tolerance = 1e-9)
  # eta -> 1 also gives the normal density
  thc <- .fsur_pack(p$beta, p$Sigma, pc$map, p$gamma,
                    tail = rep(list(list(alpha = 0.3, eta = 1 + 1e-12)), 2))
  expect_equal(.fsur_loglik(thc, pc), .fsur_loglik(th0, pn),
               tolerance = 1e-9)
  pt <- make_prob(tl_forms(), d, K = 2, family = "t")
  tht <- .fsur_pack(p$beta, p$Sigma, pt$map, p$gamma,
                    tail = rep(list(list(df = 1e9)), 2))
  expect_equal(.fsur_loglik(tht, pt), .fsur_loglik(th0, pn),
               tolerance = 1e-6)
})

test_that("the ECM is monotone and reaches a stationary point", {
  d <- tl_data(300)
  for (fam in c("cn", "t")) {
    prob <- make_prob(tl_forms(), d, K = 2, family = fam)
    # Start from the class structure of the data
    tau <- cbind(d$cl == 1, d$cl == 2) * 0.8 + 0.1
    th <- .fsur_theta_from_tau(prob, tau,
                               .fsur_baseline(prob, lcsur_control()))
    run <- .fsur_ecm(th, prob, lcsur_control(), 500L)
    expect_true(all(diff(run$trace) > -1e-8 * abs(run$trace[-1])),
                label = fam)
    expect_identical(run$status, "converged")
    g <- .fsur_gradient(run$theta, prob)
    expect_lt(max(abs(g)), 0.5)
  }
})

test_that("fits recover planted outliers", {
  skip_on_cran()
  d <- tl_data(400, seed = 2, frac = 0.1, infl = 6)
  fn <- lcsur(tl_forms(), d, classes = 2, n_starts = 3, seed = 1)
  fc <- lcsur(tl_forms(), d, classes = 2, family = "cn", n_starts = 3,
              seed = 1)
  ft <- lcsur(tl_forms(), d, classes = 2, family = "t", n_starts = 3,
              seed = 1)
  expect_true(fc$converged)
  expect_true(ft$converged)
  # Heavy tails fit these data better
  expect_gt(as.numeric(logLik(fc)), as.numeric(logLik(fn)) + 10)
  expect_gt(as.numeric(logLik(ft)), as.numeric(logLik(fn)) + 10)
  expect_equal(attr(logLik(fc), "df"), attr(logLik(fn), "df") + 4)
  # The contaminated rows have high outlier probabilities
  po <- predict(fc, type = "outlier")
  expect_length(po, 400L)
  expect_gt(mean(po[d$bad]), 0.5)
  expect_lt(mean(po[!d$bad]), 0.1)
  a <- augment(fc)
  expect_equal(a$.outlier, po)
  expect_false(".outlier" %in% names(augment(ft)))
  expect_error(predict(ft, type = "outlier"), "family = \"cn\"")
  # The regression coefficients are closer to the truth than the normal
  # fit's (class 1 of sim_mix: y1 = 1 + 0.5 x1)
  b <- function(f) {
    cf <- coef(f)
    k <- which.min(abs(c(cf["Component1:y1:(Intercept)"],
                         cf["Component2:y1:(Intercept)"]) - 1))
    cf[paste0("Component", k, ":y1:x1")]
  }
  expect_lt(abs(b(fc) - 0.5), 0.15)
  expect_lt(abs(b(ft) - 0.5), 0.15)
})

test_that("methods report the tail parameters", {
  skip_on_cran()
  d <- tl_data(200, seed = 3)
  fc <- lcsur(tl_forms(), d, classes = 2, family = "cn", n_starts = 2,
              seed = 1)
  cf <- coef(fc, block = "tail")
  expect_named(cf, c("Component1:alpha", "Component1:eta",
                     "Component2:alpha", "Component2:eta"))
  expect_true(all(is.finite(sqrt(diag(vcov(fc))[names(cf)]))))
  td <- tidy(fc)
  expect_true(all(is.na(td$statistic[td$block == "tail"])))
  out <- capture.output(print(summary(fc)))
  expect_true(any(grepl("contaminated-normal errors", out)))
  expect_true(any(grepl("Contamination", out)))
  # Predictive variance: (1 - alpha + alpha eta) Sigma in each class
  nd <- d[1:3, ]
  v <- predict(fc, nd, type = "variance")
  W <- predict(fc, nd, type = "membership")
  mu <- predict(fc, nd, type = "class")
  m <- predict(fc, nd)
  tl <- fc$model$tail
  V1 <- Reduce(`+`, lapply(1:2, function(k) {
    W[1, k] * ((1 - tl[[k]]$alpha + tl[[k]]$alpha * tl[[k]]$eta) *
                 fc$model$Sigma[[k]] + tcrossprod(mu[1, , k]))
  })) - tcrossprod(m[1, ])
  expect_equal(unname(v[[1]]), unname(V1), tolerance = 1e-10)
  # Quantile residuals are standard normal under the model (roughly)
  qr <- residuals(fc, type = "quantile")
  expect_lt(abs(mean(qr)), 0.15)
  expect_lt(abs(stats::sd(qr) - 1), 0.15)
  # simulate() draws contaminated errors; the same seed repeats
  s1 <- simulate(fc, nsim = 2, seed = 4)
  s2 <- simulate(fc, nsim = 2, seed = 4)
  expect_identical(s1, s2)
  # Starting values for the tail parameters
  reg <- coef(fc, block = "regression")
  ft <- lcsur(tl_forms(), d, classes = 2, family = "t", n_starts = 1,
              seed = 1, start = c(reg, "Component2:df" = 3))
  expect_true(is.finite(as.numeric(logLik(ft))))
  expect_error(lcsur(tl_forms(), d, classes = 2, family = "cn",
                     start = c(reg, "Component1:alpha" = 0.7)),
               "alpha must be in")
})

test_that("bootstrap standard errors work with heavy tails", {
  skip_on_cran()
  d <- tl_data(150, seed = 4)
  fb <- lcsur(tl_forms(), d, classes = 1, family = "t", stderr = "boot",
              bootstraps = 20, seed = 2)
  expect_true(all(is.finite(sqrt(diag(vcov(fb))))))
  fr <- lcsur(tl_forms(), d, classes = 2, family = "cn", stderr = "robust",
              n_starts = 2, seed = 2)
  expect_true(all(is.finite(sqrt(diag(vcov(fr))))))
})
