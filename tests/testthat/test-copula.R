# Correlated non-normal random parameters through a Gaussian copula
# (Phase 10, P6(b); simulation engine): with standard normal draws z, the
# latent normals e = L z have scales s_q = ||L[q, ]||, and each coefficient
# is the quantile function of its distribution at Phi(e_q / s_q) (the
# lognormal one exp(beta_q + e_q)). Checks: a diagonal L reproduces the
# uncorrelated model, the likelihood against brute force built here, the
# gradient against numDeriv, the quadrature moments of the coefficients
# against closed forms and simulation, sim_lcsur()'s copula draws, and a
# fit with its summaries, predictions and simulations.

cp_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

cp_data <- function(G = 30, seed = 41) {
  d <- sim_rpar(G = G, seed = seed)
  d$x2 <- abs(d$x2)
  d
}

cp_prob <- function(d, ...) {
  make_prob(cp_forms(), d, group_var = "id", rpar_draws = 20, ...)
}

# A parameter vector with positive means for gamma terms
cp_theta <- function(prob, seed) {
  th <- random_theta(prob, seed)
  rp <- prob$rp
  for (k in seq_len(prob$K)) {
    tk <- rp$terms[[k]]
    for (q in which(tk$dist == "g")) {
      nm <- paste0("Component", k, ":", tk$equation[q], ":", tk$column[q])
      th[nm] <- abs(th[nm]) + 0.5
    }
  }
  th
}

# Deviation c - b of a coefficient at a standardized latent normal w,
# written from the definitions of the distributions
cp_dev <- function(dist, b, s, w) {
  switch(dist,
         n = s * w,
         ln = exp(b + s * w) - b,
         t = {
           u <- stats::pnorm(w)
           s * ifelse(u < 0.5, sqrt(2 * u) - 1, 1 - sqrt(2 * (1 - u)))
         },
         u = s * (2 * stats::pnorm(w) - 1),
         g = stats::qgamma(stats::pnorm(w), shape = b^2 / s^2,
                           rate = b / s^2) - b)
}

# Brute-force simulated log-likelihood with the copula: for each unit,
# class and draw, the latent normals L z (scaled by exp(s_u' phi_k) with
# het_var_formula), the coefficients and the densities of the unit's rows
cp_brute <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  rp <- prob$rp
  tab <- prob$map$table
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
      L <- p$Lr[[k]]
      hi <- which(tab$block == "hetvar" & tab$component == k)
      cu <- if (length(hi)) exp(sum(rp$Sh[g, ] * theta[hi])) else 1
      s0 <- sqrt(rowSums(L^2))
      b <- vapply(seq_len(Q), function(q)
        unname(p$beta[[k]][[tk$m[q]]][tk$j[q]]), numeric(1))
      ld <- vapply(seq_len(rp$R), function(rr) {
        z <- vapply(seq_len(Q), function(l)
          rp$Zs[[rp$jk[[k]][l]]][g, rr] * rp$signs[[k]][l], numeric(1))
        w <- drop(L %*% z) / s0
        dev <- vapply(seq_len(Q), function(q)
          cp_dev(tk$dist[q], b[q], cu * s0[q], w[q]), numeric(1))
        m <- mu[[k]][r, , drop = FALSE]
        for (q in seq_len(Q)) {
          m[, tk$m[q]] <- m[, tk$m[q]] +
            prob$X[[k]][[tk$m[q]]][r, tk$j[q]] * dev[q]
        }
        sum(mvtnorm::dmvnorm(Y - m, sigma = p$Sigma[[k]], log = TRUE))
      }, numeric(1))
      a[k] <- lp[g, k] + max(ld) + log(mean(exp(ld - max(ld))))
    }
    ll[g] <- max(a) + log(sum(exp(a - max(a))))
  }
  sum(prob$wu * ll)
}

cp_configs <- function() {
  list(
    full = list(K = 2, membership = ~ z, correlated = TRUE,
                rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2 + x3),
                rpardists = c("y1:x1" = "t", "y2:x2" = "ln",
                              "y2:x3" = "g")),
    within_het = list(K = 1, correlated = "within_equation",
                      rpar_formula = list(y1 = ~ x1, y2 = ~ x2 + x3),
                      rpardists = c("y1:x1" = "ln", "y2:x2" = "u",
                                    "y2:x3" = "g"),
                      het_var_formula = ~ z)
  )
}

test_that("correlated non-normal terms use the copula; normal ones do not", {
  d <- cp_data()
  pc <- do.call(cp_prob, c(list(d), cp_configs()$full))
  expect_true(pc$rp$copula)
  expect_true(pc$rp$gem)
  expect_equal(.fsur_sim_codes(pc$rp, 1), c(0L, 3L, 1L, 5L))
  pn <- cp_prob(d, K = 1, correlated = TRUE, rpar_engine = "simulation",
                rpar_formula = list(y1 = ~ x1, y2 = ~ x2))
  expect_false(pn$rp$copula)
  expect_false(pn$rp$gem)
  expect_equal(.fsur_sim_codes(pn$rp, 1), c(0L, 0L))
  # Without correlation, triangular and uniform terms stay linear in L
  pu <- cp_prob(d, K = 1, rpar_formula = list(y1 = ~ x1, y2 = ~ x2 + x3),
                rpardists = c("y1:x1" = "t", "y2:x2" = "u", "y2:x3" = "g"))
  expect_false(pu$rp$copula)
  expect_equal(.fsur_sim_codes(pu$rp, 1), c(0L, 0L, 2L))
})

test_that("a diagonal L reproduces the uncorrelated model", {
  d <- cp_data()
  dd <- c("y1:x1" = "t", "y2:x2" = "ln", "y2:x3" = "g", "y2:(Intercept)" =
            "u")
  rf <- list(y1 = ~ x1, y2 = ~ 1 + x2 + x3)
  for (K in 1:2) {
    pi <- cp_prob(d, K = K, membership = ~ z, rpar_formula = rf,
                  rpardists = dd)
    pc <- cp_prob(d, K = K, membership = ~ z, rpar_formula = rf,
                  rpardists = dd, correlated = TRUE)
    th_i <- cp_theta(pi, K)
    # Positive scales (as after the sign normalization of a fit): a
    # negative diagonal of L flips the latent normal of a gamma term,
    # whose uncorrelated draws ignore the sign of its SD
    sdn <- grep(":SD:", names(th_i), value = TRUE)
    th_i[sdn] <- abs(th_i[sdn])
    th_c <- stats::setNames(numeric(length(pc$map$names)), pc$map$names)
    com <- intersect(names(th_i), names(th_c))
    th_c[com] <- th_i[com]
    lab <- sub("^.*:SD:", "", sdn)
    chn <- paste0(sub(":SD:.*$", "", sdn), ":Chol:", lab, "|", lab)
    th_c[chn] <- th_i[sdn]
    for (ref in c(FALSE, TRUE)) {
      withr::local_options(flexSUR.reference_r = ref)
      a <- .fsur_eval(th_i, pi, deriv = TRUE)
      b <- .fsur_eval(th_c, pc, deriv = TRUE)
      expect_equal(b$ll_i, a$ll_i, tolerance = 1e-9)
      ga <- colSums(.fsur_scores(th_i, pi, a))
      gb <- colSums(.fsur_scores(th_c, pc, b))
      expect_equal(gb[com], ga[com], tolerance = 1e-7)
      expect_equal(unname(gb[chn]), unname(ga[sdn]), tolerance = 1e-7)
    }
  }
})

test_that("the copula likelihood matches brute force and numDeriv", {
  skip_on_cran()
  d <- cp_data()
  for (nm in names(cp_configs())) {
    prob <- do.call(cp_prob, c(list(d), cp_configs()[[nm]]))
    for (s in 1:2) {
      th <- cp_theta(prob, s)
      expect_equal(.fsur_loglik(th, prob), cp_brute(th, prob),
                   tolerance = 1e-9, info = paste(nm, s))
      ng <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
      expect_equal(unname(.fsur_gradient(th, prob)), ng, tolerance = 1e-6,
                   info = paste(nm, s, "gradient"))
    }
  }
})

test_that("the quadrature moments of the coefficients are right", {
  # Lognormal pair and normal-lognormal pair: closed forms
  Rho <- matrix(c(1, 0.6, 0.6, 1), 2)
  m <- .fsur_copula_moments(c("ln", "ln"), c(0.2, -0.5), c(0.4, 0.7), Rho)
  cv <- exp(0.2 - 0.5 + (0.4^2 + 0.7^2) / 2) * (exp(0.6 * 0.4 * 0.7) - 1)
  expect_equal(m$cov[1, 2], cv, tolerance = 1e-8)
  expect_equal(m$mean, exp(c(0.2, -0.5) + c(0.4, 0.7)^2 / 2) - c(0.2, -0.5))
  m <- .fsur_copula_moments(c("n", "ln"), c(1, -0.5), c(0.8, 0.7), Rho)
  expect_equal(m$cov[1, 2], 0.8 * 0.6 * 0.7 * exp(-0.5 + 0.7^2 / 2),
               tolerance = 1e-8)
  # Triangular, uniform and gamma: simulation
  dist <- c("t", "u", "g")
  mu <- c(0.5, -1, 1.5)
  s <- c(1.2, 0.6, 0.9)
  Rho <- matrix(c(1, 0.5, -0.4, 0.5, 1, 0.3, -0.4, 0.3, 1), 3)
  m <- .fsur_copula_moments(dist, mu, s, Rho)
  E <- withr::with_seed(7, matrix(rnorm(3e5), ncol = 3)) %*% chol(Rho)
  D <- vapply(1:3, function(q) cp_dev(dist[q], mu[q], s[q], E[, q]),
              numeric(nrow(E)))
  expect_equal(m$mean, colMeans(D), tolerance = 0.01)
  expect_equal(m$cov, stats::cov(D), tolerance = 0.02)
})

test_that("sim_lcsur() draws copula-correlated non-normal coefficients", {
  d <- sim_lcsur(n = 3000, n_per_unit = 1, classes = 1, seed = 3,
                 beta = list(list(y1 = c("(Intercept)" = 1, x1 = 0.5),
                                  y2 = c("(Intercept)" = -1,
                                         x2 = log(0.5)))),
                 rpar = list(list(y1 = c(x1 = 0.8), y2 = c(x2 = 0.4))),
                 rpardists = c("y1:x1" = "t", "y2:x2" = "ln"),
                 rpar_cor = list(matrix(c(1, 0.6, 0.6, 1), 2)))
  uc <- attr(d, "unit_coefs")
  c1 <- uc$coefficient[uc$term == "y1:x1"]
  c2 <- uc$coefficient[uc$term == "y2:x2"]
  # Spearman correlation of a Gaussian copula: (6 / pi) asin(rho / 2)
  expect_equal(stats::cor(c1, c2, method = "spearman"),
               6 / pi * asin(0.3), tolerance = 0.05)
  expect_true(all(abs(c1 - 0.5) <= 0.8))
  expect_equal(stats::sd(log(c2)), 0.4, tolerance = 0.05)
  tr <- attr(d, "truth")
  expect_equal(unname(tr["Component1:Chol:y2:x2|y1:x1"]), 0.4 * 0.6)
})

test_that("a copula model fits, summarizes, predicts and simulates", {
  skip_on_cran()
  d <- sim_lcsur(n = 150, n_per_unit = 5, classes = 1, seed = 11,
                 beta = list(list(y1 = c("(Intercept)" = 1, x1 = 0.5),
                                  y2 = c("(Intercept)" = -1,
                                         x2 = log(0.5)))),
                 rpar = list(list(y1 = c(x1 = 1), y2 = c(x2 = 0.5))),
                 rpardists = c("y1:x1" = "t", "y2:x2" = "ln"),
                 rpar_cor = list(matrix(c(1, 0.7, 0.7, 1), 2)),
                 Sigma = diag(c(0.3, 0.3)))
  fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), d, classes = 1,
               group_var = "id", rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
               rpardists = c("y1:x1" = "t", "y2:x2" = "ln"),
               correlated = TRUE, rpar_draws = 100, seed = 1)
  expect_true(fit$model$rpar$copula)
  expect_true(is.finite(fit$loglik))
  rs <- rpar_summary(fit)
  om <- rs$Omega$Component1
  expect_true(all(c("cor", "cor_se", "cor_coef", "cor_coef_se") %in%
                    names(om)))
  # The latent correlation is recovered, and the coefficient correlation
  # is a little smaller in absolute value
  expect_lt(abs(om$cor[2, 1] - 0.7), 4 * om$cor_se[2, 1] + 0.05)
  expect_lt(abs(om$cor_coef[2, 1]), abs(om$cor[2, 1]) + 1e-8)
  expect_equal(rs$terms$distribution, c("triangular", "lognormal"))
  out <- utils::capture.output(print(summary(fit)))
  expect_true(any(grepl("Gaussian copula", out)))
  expect_true(any(grepl("Correlation of the coefficients", out)))
  # Marginal predictive covariance of a row with x1 = x2 = 1: Sigma plus
  # the covariance of the coefficients (quadrature)
  nd <- data.frame(id = 1, x1 = 1, x2 = 1, y1 = 0, y2 = 0)
  v <- predict(fit, newdata = nd, type = "variance")[[1]]
  p <- .fsur_unpack(fit$model$theta, fit$model$pmap)
  mg <- .fsur_rpar_marginal(fit$model$rp_design, p, 1)
  expect_equal(unname(v), unname(sigma(fit)[[1]] + mg$cov),
               tolerance = 1e-8)
  sims <- simulate(fit, nsim = 2, seed = 2)
  expect_equal(length(sims), 2L)
  uc <- unit_coefs(fit)
  expect_true(all(is.finite(uc$estimate)))
  # The draws of simulate() have the moments of .fsur_copula_moments()
  D <- withr::with_seed(5, .fsur_draw_rpar(fit$model$rp_design, p, 1, 2e5))
  expect_equal(colMeans(D), mg$mean, tolerance = 0.02)
  expect_equal(stats::cov(D), mg$cov, tolerance = 0.03)
})

test_that("copula models need the simulation engine", {
  d <- cp_data()
  expect_error(cp_prob(d, K = 1, correlated = TRUE, rpar_engine = "analytic",
                       rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                       rpardists = c("y2:x2" = "ln")),
               "needs normal random parameters")
})
