# The log-likelihood equals an independent brute-force computation with
# mvtnorm::dmvnorm() at random parameter values.

brute_loglik <- function(theta, prob, d, forms) {
  map <- prob$map
  tab <- map$table
  M <- length(forms)
  mu <- matrix(0, nrow(d), M)
  Y <- matrix(0, nrow(d), M)
  for (m in seq_len(M)) {
    mf <- stats::model.frame(forms[[m]], d)
    X <- stats::model.matrix(forms[[m]], mf)
    b <- theta[map$reg_theta][map$full_idx[[1]][[m]]]
    off <- stats::model.offset(mf)
    mu[, m] <- X %*% b + (if (is.null(off)) 0 else off)
    Y[, m] <- stats::model.response(mf)
  }
  # Sigma from the covariance parameters, built independently
  cv <- which(tab$block == "covariance")
  L <- matrix(0, M, M)
  for (j in cv) {
    L[tab$row[j], tab$col[j]] <- if (tab$transform[j] == "log")
      exp(theta[j]) else theta[j]
  }
  S <- L %*% t(L)
  sum(vapply(seq_len(nrow(d)), function(i)
    mvtnorm::dmvnorm(Y[i, ], mu[i, ], S, log = TRUE), numeric(1)))
}

test_that("the log-likelihood equals a brute-force dmvnorm sum", {
  skip_if_not_installed("mvtnorm")
  d <- sim_sur(80)
  forms <- list(y1 = y1 ~ x1 + f + offset(0.2 * x3), y2 = y2 ~ x2 + x3,
                y3 = y3 ~ x1:x2)
  for (cv in cov_types) {
    prob <- make_prob(forms, d, cv)
    for (s in 1:3) {
      th <- random_theta(prob, s)
      expect_equal(.fsur_loglik(th, prob), brute_loglik(th, prob, d, forms),
                   tolerance = 1e-10, info = paste(cv, s))
    }
  }
})

test_that("the fitted log-likelihood is Gaussian at the estimates", {
  skip_if_not_installed("mvtnorm")
  d <- sim_sur(100)
  fit <- lcsur(sur_forms(), d, classes = 1)
  prob <- make_prob(sur_forms(), d)
  expect_equal(fit$loglik, brute_loglik(fit$model$theta, prob, d,
                                        sur_forms()), tolerance = 1e-10)
  # posteriors and priors are 1 with one class
  expect_true(all(fit$model$posterior == 1))
  expect_true(all(fit$model$prior == 1))
})

test_that("the likelihood of an invalid parameter vector is -Inf", {
  d <- sim_sur(40)
  prob <- make_prob(list(y1 = y1 ~ x1, y2 = y2 ~ x2), d)
  th <- random_theta(prob)
  th["Component1:logL:y1:y1"] <- 1e6
  expect_identical(.fsur_loglik(th, prob), -Inf)
  expect_true(all(is.na(.fsur_gradient(th, prob))))
})

test_that("the mixture log-likelihood equals a brute-force sum", {
  skip_if_not_installed("mvtnorm")
  d <- sim_mix(120)
  X1 <- cbind(1, d$x1)
  X2 <- cbind(1, d$x2, d$x3)
  Y <- cbind(d$y1, d$y2)
  for (K in 2:3) {
    for (cv in cov_types) {
      prob <- make_prob(mix_forms(), d, cv, K = K)
      th <- random_theta(prob, K)
      p <- .fsur_unpack(th, prob$map)
      g <- vapply(p$gamma, function(x) x[[1L]], numeric(1))
      pk <- exp(g) / sum(exp(g))
      dens <- vapply(seq_len(K), function(k) {
        mu <- cbind(X1 %*% p$beta[[k]][[1]], X2 %*% p$beta[[k]][[2]])
        pk[k] * vapply(seq_len(nrow(Y)), function(i)
          mvtnorm::dmvnorm(Y[i, ], mu[i, ], p$Sigma[[k]]), numeric(1))
      }, numeric(nrow(Y)))
      expect_equal(.fsur_loglik(th, prob), sum(log(rowSums(dens))),
                   tolerance = 1e-10, info = paste(K, cv))
      e <- .fsur_eval(th, prob)
      expect_equal(e$tau, dens / rowSums(dens), tolerance = 1e-10,
                   ignore_attr = TRUE)
    }
  }
})

test_that("the reference class has zero membership coefficients", {
  d <- sim_mix(100)
  prob <- make_prob(mix_forms(), d, K = 3)
  expect_identical(prob$map$ref, 3L)
  expect_identical(grep("^Membership:", prob$map$names, value = TRUE),
                   c("Membership:Component1:(Intercept)",
                     "Membership:Component2:(Intercept)"))
  th <- random_theta(prob, 4)
  expect_identical(.fsur_unpack(th, prob$map)$gamma[[3]],
                   c(`(Intercept)` = 0))
  # A packed vector round-trips, with gamma taken relative to the reference
  p <- .fsur_unpack(th, prob$map)
  g2 <- lapply(p$gamma, function(x) x + 5)
  expect_equal(.fsur_pack(p$beta, p$Sigma, prob$map, g2), th)
})
