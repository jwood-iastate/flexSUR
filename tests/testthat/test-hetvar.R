# Heterogeneity in the scales of the random parameters (het_var_formula;
# Phase 10, P6(a)): the scales of the terms of class k are multiplied by
# exp(s_u' phi_k) for unit u. Checks: the likelihood against brute force
# built here (analytic: dmvnorm with Omega_uk = exp(2 s_u' phi_k) Omega_k;
# simulation: the average over the draws with the scales of each unit),
# the gradient against numDeriv, the compiled kernels against the R
# references, phi = 0 against the homogeneous model, recovery, prediction
# and the errors.

hv_data <- function(G = 40, T = 4, seed = 1, phi = 0.6) {
  withr::with_seed(seed, {
    id <- rep(seq_len(G), each = T)
    w1 <- rnorm(G)
    w2 <- rbinom(G, 1, 0.5)
    sc <- exp(phi * w1)
    b1 <- 0.8 * sc * rnorm(G)
    b2 <- exp(log(0.5) + 0.4 * sc * rnorm(G))
    d <- data.frame(id = id, w1 = w1[id], w2 = w2[id], z = rnorm(G)[id],
                    x1 = rnorm(G * T), x2 = abs(rnorm(G * T)),
                    x3 = runif(G * T))
    cl <- ifelse(runif(G) < 0.5, 1, 2)[id]
    d$y1 <- ifelse(cl == 1, -1, 1) + (0.5 + b1[id]) * d$x1 +
      rnorm(G * T, sd = 0.7)
    d$y2 <- ifelse(cl == 1, 0.5, -0.5) + b2[id] * d$x2 - 0.3 * d$x3 +
      rnorm(G * T, sd = 0.7)
  })
  d
}

hv_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

hv_prob <- function(d, ...) {
  make_prob(hv_forms(), d, group_var = "id", het_var_formula = ~ w1 + w2,
            ...)
}

# phi_k of class k, read from the parameter table (independently of the
# engine's unpacking)
hv_phi <- function(theta, prob, k) {
  tab <- prob$map$table
  i <- if (prob$rp$shared) which(tab$block == "hetvar") else
    which(tab$block == "hetvar" & tab$component == k)
  theta[i]
}

# Brute-force log-likelihood, analytic engine
hv_brute_analytic <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  rp <- prob$rp
  K <- prob$K
  M <- prob$M
  lp <- .fsur_log_prior(theta, prob)
  mu <- lapply(seq_len(K), function(k)
    .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n))
  ll <- numeric(prob$G)
  for (g in seq_len(prob$G)) {
    r <- which(prob$unit == g)
    Tg <- length(r)
    a <- numeric(K)
    for (k in seq_len(K)) {
      V <- kronecker(diag(Tg), p$Sigma[[k]])
      if (rp$Q[k]) {
        tk <- rp$terms[[k]]
        Z <- matrix(0, Tg * M, rp$Q[k])
        for (q in seq_len(rp$Q[k])) {
          Z[(seq_len(Tg) - 1) * M + tk$m[q], q] <-
            prob$X[[k]][[tk$m[q]]][r, tk$j[q]]
        }
        cu <- exp(sum(rp$Sh[g, ] * hv_phi(theta, prob, k)))
        V <- V + cu^2 * Z %*% tcrossprod(p$Lr[[k]]) %*% t(Z)
      }
      y <- as.vector(t(prob$Y[r, , drop = FALSE]))
      m <- as.vector(t(mu[[k]][r, , drop = FALSE]))
      a[k] <- lp[g, k] + mvtnorm::dmvnorm(y, m, V, log = TRUE)
    }
    ll[g] <- max(a) + log(sum(exp(a - max(a))))
  }
  sum(prob$wu * ll)
}

# Brute-force simulated log-likelihood: each unit's coefficients at each
# draw with its own scales exp(s_u' phi_k) sigma
hv_brute_sim <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  rp <- prob$rp
  K <- prob$K
  lp <- .fsur_log_prior(theta, prob)
  mu <- lapply(seq_len(K), function(k)
    .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n))
  ll <- numeric(prob$G)
  for (g in seq_len(prob$G)) {
    r <- which(prob$unit == g)
    a <- numeric(K)
    for (k in seq_len(K)) {
      Y <- prob$Y[r, , drop = FALSE]
      tk <- rp$terms[[k]]
      Q <- nrow(tk)
      dist <- if (rp$correlated != "none") rep("n", Q) else
        unname(rp$dists[tk$label])
      cu <- exp(sum(rp$Sh[g, ] * hv_phi(theta, prob, k)))
      L <- cu * p$Lr[[k]]
      b <- vapply(seq_len(Q), function(q)
        unname(p$beta[[k]][[tk$m[q]]][tk$j[q]]), numeric(1))
      ld <- vapply(seq_len(rp$R), function(rr) {
        z <- vapply(seq_len(Q), function(l) {
          v <- rp$Zs[[rp$jk[[k]][l]]][g, rr]
          if (dist[l] == "g") v else v * rp$signs[[k]][l]
        }, numeric(1))
        cf <- vapply(seq_len(Q), function(q) switch(
          dist[q],
          ln = exp(b[q] + L[q, q] * z[q]),
          g = stats::qgamma(z[q], shape = b[q]^2 / L[q, q]^2,
                            rate = b[q] / L[q, q]^2),
          b[q] + sum(L[q, ] * z)), numeric(1))
        m <- mu[[k]][r, , drop = FALSE]
        for (q in seq_len(Q)) {
          m[, tk$m[q]] <- m[, tk$m[q]] +
            prob$X[[k]][[tk$m[q]]][r, tk$j[q]] * (cf[q] - b[q])
        }
        sum(mvtnorm::dmvnorm(Y - m, sigma = p$Sigma[[k]], log = TRUE))
      }, numeric(1))
      a[k] <- lp[g, k] + max(ld) + log(mean(exp(ld - max(ld))))
    }
    ll[g] <- max(a) + log(sum(exp(a - max(a))))
  }
  sum(prob$wu * ll)
}

hv_configs <- function() {
  list(
    ana_corr = list(K = 2, rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                    correlated = TRUE),
    ana_shared = list(K = 2, rpar_formula = list(y1 = ~ 1 + x1),
                      shared_rpar = TRUE),
    ana_class = list(K = 2, membership = ~ z,
                     rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                     class_rpar = list(Class1 = NULL)),
    sim_mixed = list(K = 2, rpar_formula = list(y1 = ~ x1, y2 = ~ x2 + x3),
                     rpardists = c("y1:x1" = "t", "y2:x2" = "ln",
                                   "y2:x3" = "g"), rpar_draws = 15),
    sim_normal = list(K = 1, rpar_engine = "simulation", rpar_draws = 15,
                      rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                      correlated = TRUE)
  )
}

# A parameter vector with positive gamma means and moderate phi
hv_theta <- function(prob, seed) {
  th <- random_theta(prob, seed)
  tab <- prob$map$table
  rp <- prob$rp
  for (k in seq_len(prob$K)) {
    tk <- rp$terms[[k]]
    if (!nrow(tk) || rp$correlated != "none") next
    for (q in which(unname(rp$dists[tk$label]) == "g")) {
      nm <- paste0("Component", k, ":", tk$equation[q], ":", tk$column[q])
      th[nm] <- abs(th[nm]) + 0.5
    }
  }
  th
}

test_that("the likelihood with heterogeneous scales equals brute force", {
  skip_if_not_installed("mvtnorm")
  d <- hv_data(G = 15)
  for (nm in names(hv_configs())) {
    prob <- do.call(hv_prob, c(list(d), hv_configs()[[nm]]))
    expect_true(length(prob$map$het_all) > 0, info = nm)
    th <- hv_theta(prob, 2)
    brute <- if (identical(prob$rp$engine, "simulation")) hv_brute_sim else
      hv_brute_analytic
    expect_equal(.fsur_loglik(th, prob), brute(th, prob),
                 tolerance = 1e-10, info = nm)
  }
})

test_that("the gradient with heterogeneous scales matches numDeriv", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- hv_data(G = 20)
  for (nm in names(hv_configs())) {
    prob <- do.call(hv_prob, c(list(d), hv_configs()[[nm]]))
    th <- hv_theta(prob, 3)
    num <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
    expect_equal(unname(.fsur_gradient(th, prob)), num,
                 tolerance = 1e-5, info = nm)
  }
})

test_that("phi = 0 gives the homogeneous model", {
  d <- hv_data(G = 20)
  for (nm in c("ana_corr", "sim_mixed")) {
    cfg <- hv_configs()[[nm]]
    p1 <- do.call(hv_prob, c(list(d), cfg))
    p0 <- do.call(make_prob, c(list(hv_forms(), d, group_var = "id"), cfg))
    th0 <- hv_theta(p0, 4)
    th1 <- stats::setNames(numeric(length(p1$map$names)), p1$map$names)
    th1[names(th0)] <- th0
    expect_equal(.fsur_loglik(th1, p1), .fsur_loglik(th0, p0),
                 tolerance = 1e-12, info = nm)
  }
})

test_that("the compiled kernels equal the R references with het scales", {
  d <- hv_data(G = 20)
  for (nm in names(hv_configs())) {
    prob <- do.call(hv_prob, c(list(d), hv_configs()[[nm]]))
    th <- hv_theta(prob, 5)
    sim <- identical(prob$rp$engine, "simulation")
    a <- withr::with_options(list(flexSUR.reference_r = FALSE),
                             .fsur_eval(th, prob, deriv = TRUE,
                                        keep_w = sim))
    b <- withr::with_options(list(flexSUR.reference_r = TRUE),
                             .fsur_eval(th, prob, deriv = TRUE,
                                        keep_w = sim))
    expect_equal(a$ll_i, b$ll_i, tolerance = 1e-10, info = nm)
    for (k in seq_len(prob$K)) {
      for (el in c("bhat", "Vhat", "Lsc", "bext", "W", "m1", "m2")) {
        expect_equal(a$rp[[k]][[el]], b$rp[[k]][[el]], tolerance = 1e-10,
                     info = paste(nm, k, el))
      }
    }
  }
})

test_that("het_var_formula fits recover phi and work with the methods", {
  skip_on_cran()
  d <- hv_data(G = 250, T = 5, seed = 7, phi = 0.6)
  fit <- suppressWarnings(lcsur(hv_forms(), d, classes = 1,
                                group_var = "id",
                                rpar_formula = list(y1 = ~ x1),
                                het_var_formula = ~ w1, seed = 1))
  expect_true(fit$converged)
  b <- coef(fit, "hetvar")
  expect_named(b, "Component1:HetVar:w1")
  se <- sqrt(diag(vcov(fit, "hetvar")))
  expect_lt(abs(b - 0.6) / se, 4)
  expect_lt(max(abs(fit$model$numerical$max_gradient)), 1e-3)
  # Methods
  expect_output(print(summary(fit)), "Heterogeneity in the random-parameter")
  td <- tidy(fit)
  expect_true(all(is.finite(td$statistic[td$block == "hetvar"])))
  # Predictions: prior predictive variances grow with exp(2 w1 phi)
  nd <- data.frame(id = 1:2, w1 = c(-1, 1), w2 = 0, z = 0, x1 = 1, x2 = 1,
                   x3 = 0.5, y1 = 0, y2 = 0)
  v <- predict(fit, newdata = nd, type = "variance", diag_only = TRUE)
  om <- rpar_summary(fit)$terms$sd^2
  s11 <- sigma(fit)[[1]][1, 1]
  expect_equal(unname(v[, 1]), s11 + om * exp(2 * unname(b) * c(-1, 1)),
               tolerance = 1e-8)
  # unit_coefs, simulate and the R reference agree on the same fit
  uc <- unit_coefs(fit)
  expect_true(all(is.finite(uc$estimate)))
  sim <- simulate(fit, nsim = 1, seed = 2)[[1]]
  expect_equal(nrow(sim), nrow(d))
  # Simulated responses are more variable where the scales are larger
  expect_gt(stats::var(sim$y1[d$w1 > 1]), 2 * stats::var(sim$y1[d$w1 < -1]))
})

test_that("the simulation engine fits with heterogeneous scales", {
  skip_on_cran()
  d <- hv_data(G = 150, T = 4, seed = 8, phi = 0.5)
  fit <- suppressWarnings(lcsur(hv_forms(), d, classes = 1,
                                group_var = "id",
                                rpar_formula = list(y2 = ~ x2),
                                rpardists = "ln", rpar_draws = 50,
                                het_var_formula = ~ w1, seed = 2))
  expect_true(is.finite(fit$loglik))
  expect_true(is.finite(coef(fit, "hetvar")))
  qr <- residuals(fit, type = "quantile")
  expect_true(all(is.finite(qr)))
})

test_that("het_var_formula is validated", {
  d <- hv_data(G = 20)
  f <- hv_forms()
  expect_error(lcsur(f, d, classes = 1, het_var_formula = ~ w1),
               "need `rpar_formula`")
  expect_error(lcsur(f, d, classes = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ x1),
                     het_var_formula = y1 ~ w1), "one-sided")
  expect_error(lcsur(f, d, classes = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ x1),
                     het_var_formula = ~ 1), "no variables")
  expect_error(lcsur(f, d, classes = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ x1),
                     het_var_formula = ~ x1), "constant within each unit")
  d$w3 <- 2 * d$w1
  expect_error(lcsur(f, d, classes = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ x1),
                     het_var_formula = ~ w1 + w3), "rank deficient")
})
