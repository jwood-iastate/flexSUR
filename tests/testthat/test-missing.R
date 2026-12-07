# Responses missing at random within a row (missing = "mar"; Phase 10,
# P5). Checks: the patterns and the rows kept, the likelihood against
# brute force with mvtnorm marginal densities (with and without random
# parameters), the gradient against numDeriv, no missing values reproduce
# missing = "drop", one class with a diagonal covariance equals OLS on the
# available rows, the ECM is monotone, the imputations and residuals, and
# the recovery of a mean under MAR missingness that complete-case analysis
# gets wrong.

ms_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

# Missing values in both responses (some rows lose both)
ms_mix <- function(n = 300, seed = 3) {
  d <- sim_mix(n, seed = seed)
  withr::with_seed(seed + 1, {
    d$y1[sample(n, round(0.15 * n))] <- NA
    d$y2[sample(n, round(0.15 * n))] <- NA
  })
  d
}

ms_panel <- function(G = 40, seed = 5) {
  d <- sim_rpar(G = G, seed = seed)
  d$x2 <- abs(d$x2)
  n <- nrow(d)
  withr::with_seed(seed + 1, {
    d$y1[sample(n, round(0.15 * n))] <- NA
    d$y2[sample(n, round(0.15 * n))] <- NA
  })
  d
}

# Brute-force log-likelihood: for each unit and class, the observed
# responses of its stacked rows are multivariate normal with covariance
# (I_T (x) Sigma_k + Z Omega_k Z')[o, o]
ms_brute <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  rp <- prob$rp
  K <- prob$K
  M <- prob$M
  lp <- .fsur_log_prior(theta, prob)
  mu <- lapply(seq_len(K), function(k)
    .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n))
  Yo <- .fsur_observed_Y(prob)
  G <- prob$G %||% prob$n
  unit <- prob$unit %||% seq_len(prob$n)
  ll <- numeric(G)
  for (g in seq_len(G)) {
    r <- which(unit == g)
    Tg <- length(r)
    a <- numeric(K)
    for (k in seq_len(K)) {
      V <- kronecker(diag(Tg), p$Sigma[[k]])
      if (!is.null(rp) && rp$Q[k]) {
        tk <- rp$terms[[k]]
        Z <- matrix(0, Tg * M, rp$Q[k])
        for (q in seq_len(rp$Q[k])) {
          Z[(seq_len(Tg) - 1) * M + tk$m[q], q] <-
            prob$X[[k]][[tk$m[q]]][r, tk$j[q]]
        }
        V <- V + Z %*% tcrossprod(p$Lr[[k]]) %*% t(Z)
      }
      y <- as.vector(t(Yo[r, , drop = FALSE]))
      m <- as.vector(t(mu[[k]][r, , drop = FALSE]))
      o <- !is.na(y)
      a[k] <- lp[g, k] + mvtnorm::dmvnorm(y[o], m[o], V[o, o, drop = FALSE],
                                          log = TRUE)
    }
    ll[g] <- max(a) + log(sum(exp(a - max(a))))
  }
  sum((prob$wu %||% prob$w) * ll)
}

test_that("rows keep their observed responses", {
  d <- ms_mix()
  both <- is.na(d$y1) & is.na(d$y2)
  prob <- make_prob(ms_forms(), d, K = 2, missing = "mar")
  expect_equal(prob$n, sum(!both))
  expect_equal(prob$miss$n_missing,
               sum(is.na(d$y1) | is.na(d$y2)) - sum(both))
  expect_equal(nrow(prob$miss$obs), 3L)
  Yo <- .fsur_observed_Y(prob)
  expect_equal(Yo[, 1], d$y1[!both])
  expect_equal(Yo[, 2], d$y2[!both])
  # missing = "drop" keeps the complete rows only
  pd <- make_prob(ms_forms(), d, K = 2)
  expect_equal(pd$n, sum(!is.na(d$y1) & !is.na(d$y2)))
  expect_null(pd$miss)
  # Errors
  expect_error(make_prob(ms_forms(), d, missing = "pairwise"),
               "`missing` must be")
  d$y2 <- NA_real_
  expect_error(make_prob(ms_forms(), d, missing = "mar"),
               "missing in every row")
})

test_that("the likelihood and gradient match brute force and numDeriv", {
  d <- ms_mix()
  for (cv in c("unrestricted", "equal", "diagonal")) {
    prob <- make_prob(ms_forms(), d, K = 2, membership = ~ x3,
                      covariance = cv, missing = "mar")
    th <- random_theta(prob, 2)
    expect_equal(.fsur_loglik(th, prob), ms_brute(th, prob),
                 tolerance = 1e-10, info = cv)
    ng <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
    expect_equal(unname(.fsur_gradient(th, prob)), ng, tolerance = 1e-6,
                 info = cv)
  }
})

test_that("random parameters integrate over the observed responses", {
  skip_on_cran()
  d <- ms_panel()
  cfgs <- list(
    ana = list(K = 2, rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
               correlated = TRUE),
    sim = list(K = 2, rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
               rpardists = c("y2:x2" = "ln"), rpar_draws = 20),
    sim_normal = list(K = 1, rpar_formula = list(y1 = ~ 1 + x1),
                      rpar_engine = "simulation", rpar_draws = 20,
                      het_var_formula = ~ z))
  for (nm in names(cfgs)) {
    prob <- do.call(make_prob, c(list(ms_forms(), d, group_var = "id",
                                      missing = "mar"), cfgs[[nm]]))
    th <- random_theta(prob, 4)
    if (nm == "ana") {
      expect_equal(.fsur_loglik(th, prob), ms_brute(th, prob),
                   tolerance = 1e-10)
    }
    ng <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
    expect_equal(unname(.fsur_gradient(th, prob)), ng, tolerance = 1e-6,
                 info = nm)
    # The compiled kernels and the R references agree
    a <- withr::with_options(list(flexSUR.reference_r = TRUE),
                             .fsur_loglik(th, prob))
    expect_equal(.fsur_loglik(th, prob), a, tolerance = 1e-10, info = nm)
  }
  # Normal terms: the simulated likelihood tends to the exact one (at the
  # exact fit's estimates, where the simulation bias is small)
  fa <- lcsur(ms_forms(), d, classes = 1, group_var = "id",
              missing = "mar", rpar_formula = list(y1 = ~ 1 + x1))
  prob_s <- make_prob(ms_forms(), d, group_var = "id", missing = "mar",
                      rpar_formula = list(y1 = ~ 1 + x1),
                      rpar_engine = "simulation", rpar_draws = 4000)
  expect_equal(.fsur_loglik(fa$model$theta, prob_s), fa$loglik,
               tolerance = 2e-4)
})

test_that("without missing responses \"mar\" reproduces \"drop\"", {
  d <- sim_mix(200, seed = 4)
  a <- lcsur(ms_forms(), d, classes = 2, seed = 1, n_starts = 3)
  b <- lcsur(ms_forms(), d, classes = 2, seed = 1, n_starts = 3,
             missing = "mar")
  expect_identical(coef(b), coef(a))
  expect_identical(vcov(b), vcov(a))
  expect_equal(b$model$n_missing, 0L)
})

test_that("one class with a diagonal covariance is OLS on available rows", {
  d <- ms_mix()
  fit <- lcsur(ms_forms(), d, classes = 1, covariance = "diagonal",
               missing = "mar")
  ols <- c(stats::coef(stats::lm(y1 ~ x1, d)),
           stats::coef(stats::lm(y2 ~ x2 + x3, d)))
  expect_equal(unname(coef(fit)[1:5]), unname(ols), tolerance = 1e-6)
  r1 <- stats::residuals(stats::lm(y1 ~ x1, d))
  expect_equal(unname(sigma(fit)[[1]][1, 1]), mean(r1^2), tolerance = 1e-6)
})

test_that("the ECM is monotone with missing responses", {
  d <- ms_mix()
  prob <- make_prob(ms_forms(), d, K = 2, missing = "mar")
  prob$eig_lo <- 1e-8
  prob$eig_hi <- 1e8
  th <- .fsur_pack(
    list(list(c(1, 0.5), c(0, 1, -0.5)), list(c(-2, -1), c(3, -0.5, 1))),
    list(diag(2), diag(2)), prob$map,
    list(c("(Intercept)" = 0), c("(Intercept)" = 0)))
  run <- .fsur_ecm(th, prob, lcsur_control(), maxit = 200L)
  expect_true(all(diff(run$trace) > -1e-8))
  expect_equal(run$status, "converged")
  # With random parameters (analytic engine)
  dp <- ms_panel()
  prob <- make_prob(ms_forms(), dp, group_var = "id", missing = "mar",
                    rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2))
  th <- random_theta(prob, 1)
  th[prob$map$table$block == "rpar"] <- 0.5
  run <- .fsur_ecm(th, prob, lcsur_control(), maxit = 200L)
  expect_true(all(diff(run$trace) > -1e-8))
})

test_that("missing responses are imputed, and their residuals are NA", {
  d <- ms_mix()
  fit <- lcsur(ms_forms(), d, classes = 1, missing = "mar")
  expect_true(any(grepl("missing responses \\(MAR\\)",
                        utils::capture.output(print(fit)))))
  imp <- predict(fit, type = "impute")
  kept <- !(is.na(d$y1) & is.na(d$y2))
  dk <- d[kept, ]
  expect_equal(imp[!is.na(dk$y1), 1], dk$y1[!is.na(dk$y1)])
  # One class: the conditional mean mu_m + s_mo / s_oo (y_o - mu_o)
  S <- sigma(fit)[[1]]
  mu <- predict(fit, newdata = dk)
  i <- which(is.na(dk$y2))
  expect_equal(unname(imp[i, 2]),
               unname(mu[i, 2] + S[2, 1] / S[1, 1] * (dk$y1[i] - mu[i, 1])),
               tolerance = 1e-10)
  # New data, with a row missing both responses (NA)
  nd <- d[1:6, ]
  nd$y1[2] <- NA
  nd$y2[3] <- NA
  nd$y1[4] <- nd$y2[4] <- NA
  ni <- predict(fit, newdata = nd, type = "impute")
  expect_equal(dim(ni), c(6L, 2L))
  expect_true(all(is.na(ni[4, ])))
  expect_equal(ni[1, ], c(y1 = nd$y1[1], y2 = nd$y2[1]))
  r <- residuals(fit)
  expect_equal(is.na(r), cbind(y1 = is.na(dk$y1), y2 = is.na(dk$y2)))
  rq <- residuals(fit, type = "quantile")
  expect_equal(is.na(rq), is.na(r), ignore_attr = TRUE)
  md <- residuals(fit, type = "mahalanobis")
  expect_true(all(is.finite(md)))
  au <- augment(fit)
  expect_true(all(is.na(au$.resid_y2[is.na(au$y2)])))
  # Posterior class probabilities with partly missing responses
  fit2 <- lcsur(ms_forms(), d, classes = 2, missing = "mar", seed = 1,
                n_starts = 2)
  cp <- predict(fit2, newdata = nd, type = "membership",
                conditioning = "posterior")
  expect_true(all(is.finite(cp[-4, ])))
  expect_error(predict(lcsur(ms_forms(), sim_mix(100), classes = 1),
                       type = "impute"), "missing = \"mar\"")
})

test_that("bootstrap and robust standard errors work with missing values", {
  skip_on_cran()
  d <- ms_panel()
  fit <- lcsur(ms_forms(), d, classes = 1, group_var = "id",
               missing = "mar", rpar_formula = list(y1 = ~ x1),
               stderr = "boot", bootstraps = 5, seed = 2)
  expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
  fr <- lcsur(ms_forms(), d, classes = 2, group_var = "id",
              missing = "mar", stderr = "robust", n_starts = 2, seed = 2)
  expect_true(all(is.finite(sqrt(diag(vcov(fr))))))
})

test_that("MAR missingness: the observed-data fit recovers the means", {
  skip_on_cran()
  # y2 is missing when y1 is large (missing at random given y1); the errors
  # are correlated, so complete-case estimates of equation y2 are biased
  withr::local_seed(12)
  n <- 3000
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  e <- matrix(rnorm(2 * n), n, 2) %*% chol(matrix(c(1, 0.7, 0.7, 1), 2))
  d$y1 <- 1 + 0.5 * d$x1 + e[, 1]
  d$y2 <- -1 + 0.8 * d$x2 + e[, 2]
  d$y2[d$y1 > 1.5] <- NA
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
  fm <- lcsur(f, d, classes = 1, missing = "mar")
  fd <- lcsur(f, d, classes = 1)
  b <- coef(fm)["Component1:y2:(Intercept)"]
  se <- sqrt(vcov(fm)["Component1:y2:(Intercept)",
                      "Component1:y2:(Intercept)"])
  expect_lt(abs(b - (-1)) / se, 4)
  bd <- coef(fd)["Component1:y2:(Intercept)"]
  expect_gt(abs(bd - (-1)) / se, 8)
})
