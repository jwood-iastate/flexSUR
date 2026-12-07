# Cluster-weighted SUR (cw_formula; Phase 10, P3). Checks: the arguments
# and parameter names, the transforms and their Jacobian, the likelihood
# against brute force (panels, missing responses, every covariate
# structure, heavy tails, random parameters), the gradient against
# numDeriv, the one-class fit separates into the plain SUR fit and the
# Gaussian MLE of the covariates, the ECM is monotone, recovery of classes
# visible mainly through the covariates, and predictions given x.

cw_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

# Two classes that differ in their covariate profiles more than in their
# regressions
cw_data <- function(n = 400, seed = 2) {
  withr::with_seed(seed, {
    cl <- sample(1:2, n, TRUE)
    x1 <- stats::rnorm(n, ifelse(cl == 1, -1, 1.5))
    x2 <- stats::rnorm(n, ifelse(cl == 1, 0, 1),
                       sd = ifelse(cl == 1, 1, 0.5))
    d <- data.frame(x1 = x1, x2 = x2, x3 = stats::runif(n), cl = cl)
    E <- matrix(stats::rnorm(2 * n), n)
    d$y1 <- ifelse(cl == 1, 1 + 0.5 * x1, 1.5 - 0.2 * x1) + E[, 1]
    d$y2 <- ifelse(cl == 1, x2, 0.5 + x2) + E[, 2]
    d$id <- rep(seq_len(n / 2), each = 2)
    d$z <- rep(stats::rnorm(n / 2), each = 2)
    d
  })
}

# Brute force: the class density of a unit multiplies its rows' normal
# densities of the covariates and of the observed responses (heavy tails
# and random parameters through the existing brute forces)
cw_brute <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  X <- prob$cw$X
  unit <- prob$unit %||% seq_len(prob$n)
  xl <- vapply(seq_len(prob$K), function(k)
    mvtnorm::dmvnorm(X, p$cw[[k]]$mu, p$cw[[k]]$Psi, log = TRUE),
    numeric(prob$n))
  dim(xl) <- c(prob$n, prob$K)
  # The y part: a problem without the covariates, with the log prior
  # shifted by the covariates' unit log-densities
  pr <- prob
  pr$cw <- NULL
  lp <- .fsur_log_prior(theta, prob) + rowsum(xl, unit, reorder = TRUE)
  e <- .fsur_eval(theta, pr)
  A <- e$A - e$log_prior + lp
  ll <- apply(A, 1L, function(a) max(a) + log(sum(exp(a - max(a)))))
  sum((prob$wu %||% prob$w) * ll)
}

# An independent y-part brute force for complete data without random
# parameters
cw_brute_full <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  unit <- prob$unit %||% seq_len(prob$n)
  rd <- vapply(seq_len(prob$K), function(k) {
    mu <- .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n)
    vapply(seq_len(prob$n), function(i)
      mvtnorm::dmvnorm(prob$Y[i, ], mu[i, ], p$Sigma[[k]], log = TRUE) +
        mvtnorm::dmvnorm(prob$cw$X[i, ], p$cw[[k]]$mu, p$cw[[k]]$Psi,
                         log = TRUE), numeric(1))
  }, numeric(prob$n))
  dim(rd) <- c(prob$n, prob$K)
  A <- .fsur_log_prior(theta, prob) + rowsum(rd, unit, reorder = TRUE)
  ll <- apply(A, 1L, function(a) max(a) + log(sum(exp(a - max(a)))))
  sum((prob$wu %||% prob$w) * ll)
}

test_that("cw_formula is validated and adds named parameters", {
  d <- cw_data(60)
  d$f <- factor(rep(c("a", "b"), 30))
  expect_error(make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + f),
               "not numeric: f")
  expect_error(make_prob(cw_forms(), d, K = 2, cw_formula = y1 ~ x1),
               "one-sided formula")
  expect_error(make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1:x2),
               "interactions")
  d$x4 <- 2 * d$x1
  expect_error(make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + x4),
               "collinear")
  p <- make_prob(cw_forms(), d, K = 2, cw_formula = c("x1", "x2"))
  nm <- p$map$table$name[p$map$cw_all]
  expect_identical(nm[1:4], c("Component1:CW:mean:x1",
                              "Component1:CW:mean:x2",
                              "Component2:CW:mean:x1",
                              "Component2:CW:mean:x2"))
  expect_true("Component2:CW:L:x2:x1" %in% nm)
  expect_true("Component1:CW:Psi:x1:x2" %in% p$map$natural)
  pe <- make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + log(x3),
                  cw_covariance = "diagonal_equal")
  expect_identical(pe$map$table$name[pe$map$cw_all][5:6],
                   c("Common:CW:logSD:x1", "Common:CW:logSD:log(x3)"))
  # Rows with a missing covariate are dropped
  d$x2[3] <- NA
  expect_equal(make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + x2)$n,
               59L)
})

test_that("transforms round-trip and the Jacobian matches numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- cw_data(60)
  for (cv in c("unrestricted", "equal", "diagonal", "diagonal_equal")) {
    prob <- make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + x2 + x3,
                      cw_covariance = cv)
    th <- random_theta(prob, 4)
    p <- .fsur_unpack(th, prob$map)
    th2 <- .fsur_pack(p$beta, p$Sigma, prob$map, p$gamma, cw = p$cw)
    expect_equal(th2, th, tolerance = 1e-12, label = cv)
    J <- .fsur_natural_jacobian(th, prob$map)
    Jn <- numDeriv::jacobian(function(x) .fsur_natural(x, prob$map), th)
    expect_equal(unname(J), Jn, tolerance = 1e-7, label = cv)
  }
})

test_that("the likelihood matches brute force", {
  skip_if_not_installed("mvtnorm")
  d <- cw_data(100)
  for (cv in c("unrestricted", "equal", "diagonal", "diagonal_equal")) {
    prob <- make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + x2,
                      cw_covariance = cv)
    th <- random_theta(prob, 2)
    expect_equal(.fsur_loglik(th, prob), cw_brute_full(th, prob),
                 tolerance = 1e-10, label = cv)
  }
  prob <- make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + x2,
                    group_var = "id", membership = ~ z)
  th <- random_theta(prob, 3)
  expect_equal(.fsur_loglik(th, prob), cw_brute_full(th, prob),
               tolerance = 1e-10)
})

test_that("the likelihood combines with missing responses, heavy tails and random parameters", {
  skip_if_not_installed("mvtnorm")
  d <- cw_data(100)
  d$y1[c(4, 9)] <- NA
  d$y2[c(20, 33)] <- NA
  cfgs <- list(
    list(missing = "mar"),
    list(family = "t", group_var = "id"),
    list(group_var = "id", rpar_formula = list(y1 = ~ 1)))
  for (cf in cfgs) {
    dd <- if (is.null(cf$missing)) d[stats::complete.cases(d), ] else d
    dd <- dd[dd$id %in% dd$id[duplicated(dd$id)] | is.null(cf$group_var), ]
    prob <- do.call(make_prob, c(list(cw_forms(), dd, K = 2,
                                      cw_formula = ~ x1 + x2), cf))
    th <- random_theta(prob, 5)
    expect_equal(.fsur_loglik(th, prob), cw_brute(th, prob),
                 tolerance = 1e-10, label = toString(names(cf)))
  }
  # cw_brute agrees with the full brute force where both apply
  prob <- make_prob(cw_forms(), d[stats::complete.cases(d), ], K = 2,
                    cw_formula = ~ x1 + x2)
  th <- random_theta(prob, 6)
  expect_equal(cw_brute(th, prob), cw_brute_full(th, prob),
               tolerance = 1e-10)
})

test_that("the gradient matches numDeriv", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- cw_data(80)
  d$y2[c(5, 17)] <- NA
  d$wt <- withr::with_seed(3, stats::runif(80, 0.5, 2))
  dc <- d[stats::complete.cases(d), ]
  dc <- dc[dc$id %in% dc$id[duplicated(dc$id)], ]
  cfgs <- list(
    list(data = dc),
    list(data = dc, cw_covariance = "equal", membership = ~ x3),
    list(data = dc, cw_covariance = "diagonal", weights = "wt",
         family = "cn"),
    list(data = d, missing = "mar", cw_covariance = "diagonal_equal"),
    list(data = dc, group_var = "id", rpar_formula = list(y1 = ~ 1)))
  for (cf in cfgs) {
    dd <- cf$data
    cf$data <- NULL
    prob <- do.call(make_prob, c(list(cw_forms(), dd, K = 2,
                                      cw_formula = ~ x1 + x2), cf))
    th <- random_theta(prob, 7)
    g <- .fsur_gradient(th, prob)
    gn <- numDeriv::grad(function(x) .fsur_loglik(x, prob), th)
    expect_equal(unname(g), gn, tolerance = 1e-6,
                 label = toString(names(cf)))
  }
})

test_that("one class separates into SUR and the covariates' Gaussian MLE", {
  d <- cw_data(200)
  f0 <- lcsur(cw_forms(), d, classes = 1)
  f1 <- lcsur(cw_forms(), d, classes = 1, cw_formula = ~ x1 + x2)
  reg <- names(coef(f0, block = "regression"))
  expect_equal(coef(f1)[reg], coef(f0)[reg], tolerance = 1e-6)
  X <- as.matrix(d[, c("x1", "x2")])
  mu <- colMeans(X)
  Psi <- crossprod(sweep(X, 2L, mu)) / nrow(X)
  expect_equal(unname(f1$model$cw[[1]]$mu), unname(mu), tolerance = 1e-6)
  expect_equal(unname(f1$model$cw[[1]]$Psi), unname(Psi),
               tolerance = 1e-6)
  expect_equal(as.numeric(logLik(f1)),
               as.numeric(logLik(f0)) +
                 sum(mvtnorm::dmvnorm(X, mu, Psi, log = TRUE)),
               tolerance = 1e-8)
  # The predictive density of the responses given x is the SUR one
  expect_equal(predict(f1, type = "density"), predict(f0, type = "density"),
               tolerance = 1e-6)
})

test_that("the ECM is monotone", {
  d <- cw_data(300)
  for (cv in c("unrestricted", "diagonal_equal")) {
    prob <- make_prob(cw_forms(), d, K = 2, cw_formula = ~ x1 + x2,
                      cw_covariance = cv, membership = ~ x3)
    tau <- cbind(d$cl == 1, d$cl == 2) * 0.6 + 0.2
    th <- .fsur_theta_from_tau(prob, tau,
                               .fsur_baseline(prob, lcsur_control()))
    run <- .fsur_ecm(th, prob, lcsur_control(), 500L)
    expect_true(all(diff(run$trace) > -1e-8 * abs(run$trace[-1])),
                label = cv)
    expect_identical(run$status, "converged")
  }
})

test_that("classes visible through the covariates are recovered", {
  skip_on_cran()
  d <- cw_data(400)
  fn <- lcsur(cw_forms(), d, classes = 2, n_starts = 3, seed = 1)
  fc <- lcsur(cw_forms(), d, classes = 2, cw_formula = ~ x1 + x2,
              n_starts = 3, seed = 1)
  expect_true(fc$converged)
  agree <- function(f) {
    m <- max.col(f$model$posterior)
    max(mean(m == d$cl), mean(m != d$cl))
  }
  expect_gt(agree(fc), 0.9)
  expect_gt(agree(fc), agree(fn) + 0.2)
  # Predictions without responses use x: membership is pi phi(x) / sum
  nd <- d[1:5, c("x1", "x2", "x3")]
  W <- predict(fc, nd, type = "membership")
  cw <- fc$model$cw
  pri <- class_probs(fc, nd)
  pk <- fc$model$prior[1, ]
  num <- sapply(1:2, function(k) pk[k] *
    mvtnorm::dmvnorm(as.matrix(nd[, 1:2]), cw[[k]]$mu, cw[[k]]$Psi))
  expect_equal(unname(W), unname(num / rowSums(num)), tolerance = 1e-10)
  expect_equal(unname(pri), unname(W), tolerance = 1e-10)
  # class_probs() of the training data also uses the covariates
  expect_equal(unname(class_probs(fc)[1:5, ]), unname(W), tolerance = 1e-10)
  expect_equal(unname(rowSums(predict(fc, nd, type = "class")[, 1, ] * W)),
               unname(predict(fc, nd)[, 1]), tolerance = 1e-10)
  # Methods
  cf <- coef(fc, block = "cw")
  expect_length(cf, 10L)
  td <- tidy(fc)
  expect_true(all(is.na(td$statistic[grepl(":CW:Psi:", td$term)])))
  expect_false(anyNA(td$statistic[grepl(":CW:mean:", td$term)]))
  out <- capture.output(print(summary(fc)))
  expect_true(any(grepl("Covariate means", out)))
  s1 <- simulate(fc, nsim = 1, seed = 3)
  expect_identical(s1, simulate(fc, nsim = 1, seed = 3))
  # A covariate missing in new data gives NA
  nd$x2[2] <- NA
  expect_true(all(is.na(predict(fc, nd)[2, ])))
})

test_that("robust and bootstrap standard errors work with covariates", {
  skip_on_cran()
  d <- cw_data(200)
  fr <- lcsur(cw_forms(), d, classes = 2, cw_formula = ~ x1 + x2,
              stderr = "robust", n_starts = 2, seed = 1)
  expect_true(all(is.finite(sqrt(diag(vcov(fr))))))
  fb <- lcsur(cw_forms(), d, classes = 1, cw_formula = ~ x1,
              stderr = "boot", bootstraps = 20, seed = 1)
  expect_true(all(is.finite(sqrt(diag(vcov(fb))))))
})
