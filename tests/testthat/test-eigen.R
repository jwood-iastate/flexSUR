# Eigen-decomposition covariance families (Phase 10, P4). Checks: the
# codes and their validation, the four long-standing structures equal
# their codes exactly, the likelihood against brute force, the gradient
# and the natural-scale Jacobian against numDeriv, the pack/unpack round
# trip, the covariance CM-steps maximize the expected complete-data
# log-likelihood, the ECM is monotone, mclust as an oracle for the
# intercept-only case, and the methods.

eg_codes <- c("EII", "VII", "VEI", "EVI", "VEE", "EVE", "VVE", "EEV", "VEV",
              "EVV")

eg_forms <- function() {
  list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3, y3 = y3 ~ x1)
}

eg_data <- function(n = 200, seed = 1) {
  d <- sim_mix(n, seed = seed)
  d$y3 <- 0.5 * d$y1 + withr::with_seed(seed + 5, stats::rnorm(n))
  d
}

# Brute force for complete data without random parameters
eg_brute <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  unit <- prob$unit %||% seq_len(prob$n)
  rd <- vapply(seq_len(prob$K), function(k) {
    mu <- .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n)
    mvtnorm::dmvnorm(prob$Y - mu, sigma = p$Sigma[[k]], log = TRUE)
  }, numeric(prob$n))
  dim(rd) <- c(prob$n, prob$K)
  A <- .fsur_log_prior(theta, prob) + rowsum(rd, unit, reorder = TRUE)
  ll <- apply(A, 1L, function(a) max(a) + log(sum(exp(a - max(a)))))
  sum((prob$wu %||% prob$w) * ll)
}

test_that("covariance codes are validated and aliased", {
  expect_identical(.fsur_check_covariance("VVV"), "unrestricted")
  expect_identical(.fsur_check_covariance("eee"), "equal")
  expect_identical(.fsur_check_covariance("VVI"), "diagonal")
  expect_identical(.fsur_check_covariance("EEI"), "diagonal_equal")
  expect_identical(.fsur_check_covariance("vev"), "VEV")
  expect_identical(.fsur_check_covariance("unr"), "unrestricted")
  expect_identical(.fsur_check_covariance(NULL), "unrestricted")
  expect_identical(.fsur_check_covariance("eve"), "EVE")
  expect_identical(.fsur_check_covariance("VVE"), "VVE")
  expect_error(.fsur_check_covariance("XYZ"), "must be one of")
  expect_error(.fsur_check_covariance(c("VEV", "EEV")), "must be one of")
})

test_that("the long-standing structures equal their codes exactly", {
  skip_on_cran()
  d <- eg_data(150)
  pairs <- c(VVV = "unrestricted", EEE = "equal", VVI = "diagonal",
             EEI = "diagonal_equal")
  for (code in names(pairs)) {
    f1 <- lcsur(eg_forms(), d, classes = 2, covariance = code,
                n_starts = 2, seed = 1, stderr = "none")
    f2 <- lcsur(eg_forms(), d, classes = 2, covariance = pairs[[code]],
                n_starts = 2, seed = 1, stderr = "none")
    expect_identical(coef(f1), coef(f2), label = code)
  }
})

test_that("parameter names follow the family", {
  d <- eg_data(60)
  p <- make_prob(eg_forms(), d, K = 2, covariance = "VEV")
  nm <- p$map$table$name[p$map$table$block == "covariance"]
  expect_identical(nm, c(
    "Component1:logVolume", "Common:logShape:y1", "Common:logShape:y2",
    "Component1:Rot:y1:y2", "Component1:Rot:y1:y3", "Component1:Rot:y2:y3",
    "Component2:logVolume", "Component2:Rot:y1:y2", "Component2:Rot:y1:y3",
    "Component2:Rot:y2:y3"))
  nat <- p$map$natural[p$map$natural_table$block == "covariance"]
  expect_length(nat, 12L)
  expect_true("Component2:Sigma:y1:y3" %in% nat)
  pe <- make_prob(eg_forms(), d, K = 2, covariance = "EII")
  expect_identical(pe$map$table$name[pe$map$table$block == "covariance"],
                   "Common:logVolume")
  expect_identical(
    pe$map$natural[pe$map$natural_table$block == "covariance"][1:2],
    c("Common:Sigma:y1:y1", "Common:Sigma:y1:y2"))
})

test_that("the likelihood, gradient and Jacobian are right for every family", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  skip_if_not_installed("numDeriv")
  d <- eg_data(120)
  for (code in eg_codes) {
    prob <- make_prob(eg_forms(), d, K = 2, covariance = code,
                      membership = ~ x3)
    th <- random_theta(prob, 3)
    expect_equal(.fsur_loglik(th, prob), eg_brute(th, prob),
                 tolerance = 1e-10, label = code)
    g <- .fsur_gradient(th, prob)
    gn <- numDeriv::grad(function(x) .fsur_loglik(x, prob), th)
    expect_equal(unname(g), gn, tolerance = 1e-6, label = code)
    J <- .fsur_natural_jacobian(th, prob$map)
    Jn <- numDeriv::jacobian(function(x) .fsur_natural(x, prob$map), th)
    expect_equal(unname(J), Jn, tolerance = 1e-7, label = code)
    p <- .fsur_unpack(th, prob$map)
    th2 <- .fsur_pack(p$beta, p$Sigma, prob$map, p$gamma)
    expect_equal(.fsur_unpack(th2, prob$map)$Sigma, p$Sigma,
                 tolerance = 1e-10, label = code)
  }
})

test_that("the gradient is right with missing responses, heavy tails, panels and random parameters", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- eg_data(100)
  d$id <- rep(seq_len(50), each = 2)
  dm <- d
  dm$y2[c(3, 18)] <- NA
  dm$y3[c(40, 41, 77)] <- NA
  cfgs <- list(
    list(data = dm, covariance = "VEV", missing = "mar"),
    list(data = d, covariance = "EEV", family = "t"),
    list(data = d, covariance = "VEE", group_var = "id",
         rpar_formula = list(y1 = ~ 1)),
    list(data = dm, covariance = "EVI", missing = "mar",
         group_var = "id", rpar_formula = list(y2 = ~ 1)),
    list(data = d, covariance = "VII", family = "cn",
         cw_formula = ~ x3))
  for (cf in cfgs) {
    dd <- cf$data
    cf$data <- NULL
    prob <- do.call(make_prob, c(list(eg_forms(), dd, K = 2), cf))
    th <- random_theta(prob, 4)
    g <- .fsur_gradient(th, prob)
    gn <- numDeriv::grad(function(x) .fsur_loglik(x, prob), th)
    expect_equal(unname(g), gn, tolerance = 1e-6,
                 label = toString(unlist(cf[c("covariance", "missing",
                                              "family")])))
  }
})

test_that("the covariance CM-steps maximize the expected log-likelihood", {
  d <- eg_data(60)
  W <- withr::with_seed(7, lapply(1:2, function(k) {
    X <- matrix(stats::rnorm(40 * 3), 40) %*%
      matrix(stats::runif(9, -1, 1), 3)
    crossprod(X)
  }))
  nk <- c(40, 25)
  Qf <- function(S) sum(vapply(1:2, function(k) {
    -0.5 * nk[k] * .fsur_logdet(S[[k]]) -
      0.5 * sum(diag(solve(S[[k]], W[[k]])))
  }, numeric(1)))
  for (code in eg_codes) {
    prob <- make_prob(eg_forms(), d, K = 2, covariance = code)
    S <- .fsur_eig_cm(W, nk, code)
    th <- .fsur_pack(.fsur_unpack(random_theta(prob), prob$map)$beta, S,
                     prob$map)
    # The step's covariances are in the family
    expect_equal(.fsur_unpack(th, prob$map)$Sigma, S, tolerance = 1e-8,
                 ignore_attr = TRUE, label = code)
    ci <- which(prob$map$table$block == "covariance")
    obj <- function(x) {
      th[ci] <- x
      -Qf(.fsur_unpack(th, prob$map)$Sigma)
    }
    opt <- stats::optim(th[ci], obj, method = "BFGS",
                        control = list(reltol = 1e-14, maxit = 1000))
    expect_gt(Qf(S), -opt$value - 1e-6 * abs(opt$value))
  }
})

test_that("the EVE and VVE steps share one orientation and improve on a
          warm start", {
  W <- withr::with_seed(3, lapply(1:3, function(k) {
    X <- matrix(stats::rnorm(50 * 3), 50) %*%
      matrix(stats::runif(9, -1, 1), 3)
    crossprod(X)
  }))
  nk <- c(50, 30, 20)
  Qf <- function(S) sum(vapply(1:3, function(k) {
    -0.5 * nk[k] * .fsur_logdet(S[[k]]) -
      0.5 * sum(diag(solve(S[[k]], W[[k]])))
  }, numeric(1)))
  for (code in c("EVE", "VVE")) {
    S <- .fsur_eig_cm(W, nk, code)
    # One set of eigenvectors diagonalizes every class's covariance
    D <- eigen(S[[1]], symmetric = TRUE)$vectors
    for (k in 2:3) {
      B <- crossprod(D, S[[k]] %*% D)
      expect_lt(max(abs(B[upper.tri(B)])), 1e-6 * max(abs(diag(B))))
    }
    dets <- vapply(S, det, numeric(1))
    if (code == "EVE") {
      expect_equal(dets, rep(dets[1], 3), tolerance = 1e-8)
    }
    # A warm start from a member of the family is never made worse
    S0 <- .fsur_eig_cm(W, nk, code, maxit = 2L)
    S1 <- .fsur_eig_cm(W, nk, code, Sigma0 = S0)
    expect_gte(Qf(S1), Qf(S0) - 1e-8 * abs(Qf(S0)))
  }
})

test_that("common axes survive a repeated eigenvalue of the mean (fix)", {
  # [5, 4; 4, 5] and [5, -4; -4, 5] share axes but average to 5 I
  S <- list(matrix(c(5, 4, 4, 5), 2), matrix(c(5, -4, -4, 5), 2))
  D <- .fsur_eig_axes(S)
  for (k in 1:2) {
    B <- crossprod(D, S[[k]] %*% D)
    expect_lt(abs(B[1, 2]), 1e-10)
  }
  # The CM step on exact scatter matrices returns the matrices
  expect_equal(.fsur_eig_cm(Map(`*`, S, c(10, 20)), c(10, 20), "VVE"), S,
               tolerance = 1e-8)
  # Pack keeps the shared orientation (M = 3; the normalized mean has a
  # repeated eigenvalue)
  d <- eg_data()
  R <- qr.Q(qr(matrix(c(1, 2, 0, -1, 1, 3, 2, 0, 1), 3)))
  a <- list(c(2, 1, 0.5), c(0.5, 1, 2))
  for (code in c("EVE", "VVE")) {
    lam <- if (code == "EVE") c(2, 2) else c(2, 3)
    S3 <- lapply(1:2, function(k) lam[k] * R %*% (a[[k]] * t(R)))
    prob <- make_prob(eg_forms(), d, K = 2, covariance = code)
    th <- .fsur_pack(.fsur_unpack(random_theta(prob), prob$map)$beta, S3,
                     prob$map)
    expect_equal(.fsur_unpack(th, prob$map)$Sigma, S3, tolerance = 1e-8,
                 ignore_attr = TRUE, label = code)
  }
})

test_that("packing keeps the correlations of near-isotropic EVE and VVE
          covariances (fix)", {
  # Shared rotated axes improve the common-axes criterion by only ~2e-10
  e <- 1e-5
  S <- list(matrix(c(1, e, e, 1), 2), matrix(c(1, -e, -e, 1), 2))
  D <- .fsur_eig_axes(S)
  for (k in 1:2) {
    B <- crossprod(D, S[[k]] %*% D)
    expect_lt(abs(B[1, 2]), 1e-14)
  }
  d <- eg_data()
  R <- qr.Q(qr(matrix(c(1, 2, 0, -1, 1, 3, 2, 0, 1), 3)))
  a <- list(c(1 + e, 1, 1 - e), c(1 - e, 1, 1 + e))
  S3 <- lapply(1:2, function(k) R %*% (a[[k]] * t(R)))
  for (code in c("EVE", "VVE")) {
    prob <- make_prob(eg_forms(), d, K = 2, covariance = code)
    th <- .fsur_pack(.fsur_unpack(random_theta(prob), prob$map)$beta, S3,
                     prob$map)
    S_back <- .fsur_unpack(th, prob$map)$Sigma
    for (k in 1:2) {
      expect_lt(max(abs(unname(S_back[[k]]) - S3[[k]])), 1e-12,
                label = paste(code, k))
    }
  }
})

test_that("the EVE and VVE steps never lose to the warm start or to a
          cold start, also at the iteration limit (fix)", {
  W <- withr::with_seed(11, lapply(1:2, function(k) {
    X <- matrix(stats::rnorm(60 * 3), 60) %*%
      matrix(stats::runif(9, -1, 1), 3)
    crossprod(X)
  }))
  nk <- c(60, 40)
  Qf <- function(S) sum(vapply(1:2, function(k) {
    -0.5 * nk[k] * .fsur_logdet(S[[k]]) -
      0.5 * sum(diag(solve(S[[k]], W[[k]])))
  }, numeric(1)))
  R <- qr.Q(qr(matrix(c(1, 2, 0, -1, 1, 3, 2, 0, 1), 3)))
  a <- list(c(2, 1, 0.5), c(0.5, 1, 2))
  for (code in c("EVE", "VVE")) {
    lam <- if (code == "EVE") c(2, 2) else c(2, 3)
    # A warm start whose normalized mean has a repeated eigenvalue
    S0 <- lapply(1:2, function(k) lam[k] * R %*% (a[[k]] * t(R)))
    for (m in 1:3) {
      S1 <- .fsur_eig_cm(W, nk, code, maxit = m, Sigma0 = S0)
      expect_gte(Qf(S1), Qf(S0) - 1e-10 * abs(Qf(S0)))
      cold <- .fsur_eig_cm(W, nk, code, maxit = m)
      expect_gte(Qf(S1), Qf(cold) - 1e-10 * abs(Qf(cold)))
    }
    # A warm start at the optimum is kept
    opt <- .fsur_eig_cm(W, nk, code)
    expect_equal(Qf(.fsur_eig_cm(W, nk, code, maxit = 1L, Sigma0 = opt)),
                 Qf(opt), tolerance = 1e-10)
  }
})

test_that("the ECM is monotone for every family", {
  skip_on_cran()
  d <- eg_data(250)
  for (code in eg_codes) {
    prob <- make_prob(eg_forms(), d, K = 2, covariance = code)
    tau <- cbind(d$cl == 1, d$cl == 2) * 0.7 + 0.15
    base <- .fsur_baseline(prob, lcsur_control())
    prob$eig_lo <- base$eig_lo
    prob$eig_hi <- base$eig_hi
    th <- .fsur_theta_from_tau(prob, tau, base)
    run <- .fsur_ecm(th, prob, lcsur_control(), 300L)
    expect_true(all(diff(run$trace) > -1e-8 * abs(run$trace[-1])),
                label = code)
    expect_true(run$status %in% c("converged", "maxit"), label = code)
  }
})

test_that("intercept-only fits agree with mclust", {
  skip_on_cran()
  skip_if_not_installed("mclust")
  withr::local_package("mclust")
  withr::with_seed(4, {
    n <- 300
    cl <- sample(1:2, n, TRUE, prob = c(0.6, 0.4))
    Y <- matrix(stats::rnorm(3 * n), n)
    Y[cl == 1, ] <- Y[cl == 1, ] %*%
      chol(matrix(c(2, .5, .3, .5, 1, .2, .3, .2, .5), 3))
    Y[cl == 2, ] <- Y[cl == 2, ] %*%
      chol(matrix(c(1, -.4, 0, -.4, 1.5, .3, 0, .3, 1), 3)) + 2.5
  })
  d <- data.frame(y1 = Y[, 1], y2 = Y[, 2], y3 = Y[, 3])
  f <- list(y1 = y1 ~ 1, y2 = y2 ~ 1, y3 = y3 ~ 1)
  for (code in eg_codes) {
    fit <- lcsur(f, d, classes = 2, covariance = code, n_starts = 6,
                 seed = 1, stderr = "none")
    mc <- mclust::Mclust(Y, G = 2, modelNames = code, verbose = FALSE)
    # mclust stops at its own tolerance: equal or slightly lower
    expect_gt(fit$loglik, mc$loglik - 1e-4)
    expect_lt(fit$loglik - mc$loglik, 0.1)
  }
})

test_that("methods and warnings for the eigen families", {
  skip_on_cran()
  d <- eg_data(200)
  fit <- lcsur(eg_forms(), d, classes = 2, covariance = "VEV",
               n_starts = 3, seed = 1)
  expect_true(fit$converged)
  cv <- coef(fit, block = "covariance")
  expect_length(cv, 12L)
  V <- vcov(fit)[names(cv), names(cv)]
  expect_true(all(is.finite(diag(V))))
  # 4 covariance parameters fewer than variances and covariances: V is
  # singular
  expect_lt(qr(V)$rank, length(cv))
  expect_equal(unname(sigma(fit)[[1]]), unname(fit$model$Sigma[[1]]))
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("covariance \"VEV\"", out)))
  expect_error(sur_test(fit), "needs covariance")
  d$y3 <- d$y3 * 100
  expect_warning(lcsur(eg_forms(), d, classes = 1, covariance = "EII"),
                 "depends on the units")
  expect_no_warning(lcsur(eg_forms(), d, classes = 1, covariance = "VEE"))
  # A user's starting covariance is projected on the family
  st <- c(coef(fit, block = "regression"), cv)
  f2 <- lcsur(eg_forms(), eg_data(200), classes = 2, covariance = "EEV",
              start = st, seed = 1, stderr = "none")
  expect_true(is.finite(f2$loglik))
})
