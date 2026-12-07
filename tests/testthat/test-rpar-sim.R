# Random parameters, simulation engine (SPEC 5.10): the simulated
# likelihood against a hand-computed average over the draws, the gradient,
# the sign normalization, the EM steps, and the oracles of SPEC 8.2: (7)
# agreement with the analytic engine and (8) quadrature for every
# distribution.

rps_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

# Simulation-engine problems covering the distributions and structures.
rps_configs <- function() {
  list(
    normal_full = list(K = 2, rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                       correlated = TRUE),
    mixed = list(K = 2, membership = ~ z,
                 rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2 + x3),
                 rpardists = c("y1:x1" = "t", "y2:x2" = "ln",
                               "y2:x3" = "g")),
    uniform_shared = list(K = 2, rpar_formula = list(y1 = ~ x1),
                          rpardists = "u", shared_rpar = TRUE),
    within_class = list(K = 2, rpar_formula = list(y1 = ~ 1 + x1,
                                                   y2 = ~ x2),
                        correlated = "within_equation",
                        class_rpar = list(Class1 = NULL)),
    one_class = list(K = 1, rpar_formula = list(y2 = ~ x2),
                     rpardists = "ln")
  )
}

rps_prob <- function(cfg, d, R = 15, ...) {
  do.call(make_prob, c(list(rps_forms(), d, group_var = "id",
                            rpar_engine = "simulation", rpar_draws = R),
                       cfg, list(...)))
}

# A parameter vector with positive means for gamma terms.
rps_theta <- function(prob, seed) {
  th <- random_theta(prob, seed)
  rp <- prob$rp
  for (k in seq_len(prob$K)) {
    tk <- rp$terms[[k]]
    g <- which(unname(rp$dists[tk$label]) == "g" & rp$correlated == "none")
    for (q in g) {
      nm <- grep(paste0(":", tk$equation[q], ":", tk$column[q], "$"),
                 prob$map$names, value = TRUE)
      nm <- nm[prob$map$table$block[match(nm, prob$map$names)] ==
                 "regression"]
      th[nm] <- abs(th[nm]) + 0.5
    }
  }
  th
}

# Brute-force simulated log-likelihood: for each unit, class and draw, the
# coefficients of the random terms from the standardized draws (with the
# class's draw signs) by the distributions' formulas, the rows' densities
# with mvtnorm::dmvnorm(), their product averaged over the draws, then
# mixed over the classes.
brute_sim_loglik <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  rp <- prob$rp
  K <- prob$K
  lp <- .fsur_log_prior(theta, prob)
  unit <- if (is.null(prob$unit)) seq_len(prob$n) else prob$unit
  G <- max(unit)
  mu <- lapply(seq_len(K), function(k)
    .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n))
  ll <- numeric(G)
  for (g in seq_len(G)) {
    r <- which(unit == g)
    a <- numeric(K)
    for (k in seq_len(K)) {
      Y <- prob$Y[r, , drop = FALSE]
      if (!rp$Q[k]) {
        a[k] <- lp[g, k] + sum(mvtnorm::dmvnorm(
          Y - mu[[k]][r, , drop = FALSE], sigma = p$Sigma[[k]], log = TRUE))
        next
      }
      tk <- rp$terms[[k]]
      Q <- nrow(tk)
      dist <- if (rp$correlated != "none") rep("n", Q) else
        unname(rp$dists[tk$label])
      L <- p$Lr[[k]]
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
  w <- if (is.null(prob$wu)) prob$w else prob$wu
  sum(w * ll)
}

test_that("the simulated log-likelihood equals the average over the draws", {
  skip_if_not_installed("mvtnorm")
  d <- sim_rpar(G = 15, seed = 31)
  d$x2 <- abs(d$x2)
  for (nm in names(rps_configs())) {
    prob <- rps_prob(rps_configs()[[nm]], d)
    th <- rps_theta(prob, 1)
    expect_equal(.fsur_loglik(th, prob), brute_sim_loglik(th, prob),
                 tolerance = 1e-10, info = nm)
  }
  # Draw signs, weights, units processed in blocks, other draw types
  d$wu <- (d$id %% 3) + 0.5
  prob <- rps_prob(rps_configs()$mixed, d, weights = "wu",
                   control = lcsur_control(rpar_chunk = 40,
                                           draw_type = "halton_scrambled"))
  prob$rp$signs <- list(c(-1, 1, -1, 1), c(1, -1, 1, 1))
  th <- rps_theta(prob, 2)
  expect_equal(.fsur_loglik(th, prob), brute_sim_loglik(th, prob),
               tolerance = 1e-10)
  # Cross-sectional slopes, pseudo-random draws
  prob <- suppressWarnings(make_prob(
    rps_forms(), d, K = 2, rpar_formula = list(y2 = ~ x2),
    rpardists = "t", rpar_draws = 12,
    control = lcsur_control(draw_type = "pseudo")))
  th <- rps_theta(prob, 3)
  expect_equal(.fsur_loglik(th, prob), brute_sim_loglik(th, prob),
               tolerance = 1e-10)
  # A gamma mean <= 0 is not valid
  prob <- rps_prob(rps_configs()$mixed, d)
  th <- rps_theta(prob, 4)
  th["Component1:y2:x3"] <- -0.1
  expect_identical(.fsur_loglik(th, prob), -Inf)
})

test_that("the simulation gradient matches numDeriv", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- sim_rpar(G = 25, seed = 32)
  d$x2 <- abs(d$x2)
  d$w <- (d$id %% 3) + 1
  cfgs <- rps_configs()
  cfgs$weighted <- c(cfgs$normal_full, list(weights = "w"))
  for (nm in names(cfgs)) {
    prob <- rps_prob(cfgs[[nm]], d)
    th <- rps_theta(prob, 5)
    g1 <- .fsur_gradient(th, prob)
    g2 <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
    expect_equal(unname(g1), g2, tolerance = 1e-6, info = nm)
  }
  # With draw signs and units in blocks
  prob <- rps_prob(cfgs$mixed, d, control = lcsur_control(rpar_chunk = 50))
  prob$rp$signs <- list(c(-1, -1, 1, 1), c(1, 1, -1, 1))
  th <- rps_theta(prob, 6)
  expect_equal(unname(.fsur_gradient(th, prob)),
               numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
               tolerance = 1e-6)
  # Scales at zero (additive terms)
  prob <- rps_prob(cfgs$normal_full, d)
  th <- rps_theta(prob, 7)
  th[prob$map$rp_all] <- 0
  expect_equal(unname(.fsur_gradient(th, prob)),
               numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
               tolerance = 1e-6)
})

test_that("zero scales give the likelihood without random parameters", {
  d <- sim_rpar(G = 20, seed = 33)
  prob <- rps_prob(rps_configs()$normal_full, d)
  prob0 <- make_prob(rps_forms(), d, K = 2, group_var = "id")
  th <- rps_theta(prob, 8)
  th[prob$map$rp_all] <- 0
  expect_equal(.fsur_loglik(th, prob), .fsur_loglik(th[prob0$map$names],
                                                    prob0),
               tolerance = 1e-12)
})

test_that("sign normalization re-signs the draws and keeps the likelihood", {
  d <- sim_rpar(G = 20, seed = 34)
  d$x2 <- abs(d$x2)
  for (nm in c("normal_full", "mixed", "uniform_shared", "within_class")) {
    prob <- rps_prob(rps_configs()[[nm]], d)
    th <- rps_theta(prob, 9)
    i <- prob$map$rp_all
    th[i] <- -abs(th[i])
    ll <- .fsur_loglik(th, prob)
    p2 <- prob
    p2$rp$signs <- .fsur_sim_signs(th, prob)
    thn <- .fsur_rpar_normalize(th, prob$map)
    expect_equal(.fsur_loglik(thn, p2), ll, tolerance = 1e-12, info = nm)
    expect_true(all(thn[i][prob$map$table$row[i] ==
                             prob$map$table$col[i]] >= 0), info = nm)
    # The gradient refers to the normalized values
    expect_equal(sum(abs(.fsur_gradient(thn, p2))) > 0, TRUE)
  }
  # Gamma terms keep sign 1 (their SD enters squared)
  prob <- rps_prob(rps_configs()$mixed, d)
  th <- rps_theta(prob, 10)
  th[prob$map$rp_all] <- -0.3
  s <- .fsur_sim_signs(th, prob)
  expect_identical(s[[1]], c(-1, -1, -1, 1))
})

test_that("the closed-form scale step maximizes its EM objective", {
  skip_if_not_installed("numDeriv")
  d <- sim_rpar(G = 30, seed = 35)
  for (nm in c("normal_full", "uniform_shared", "within_class")) {
    prob <- rps_prob(rps_configs()[[nm]], d, R = 20)
    th <- rps_theta(prob, 11)
    e <- .fsur_eval(th, prob, keep_w = TRUE)
    Vu <- prob$wu * e$tau
    p <- e$pars
    Lnew <- .fsur_sim_scale_update(prob, p$beta, p$Sigma, e$rp, Vu, p$Lr)
    rp <- prob$rp
    ks <- which(rp$Q > 0)
    k1 <- ks[1]
    mask <- rp$mask[[k1]]
    obj <- function(par) {
      L <- matrix(0, rp$Q[k1], rp$Q[k1])
      L[mask] <- par
      tot <- 0
      for (k in if (rp$shared) ks else k1) {
        m <- .fsur_sim_moments(prob, k, e$comps[[k]], p$L[[k]], L,
                               p$beta[[k]], wfix = e$rp[[k]]$W)
        tot <- tot + sum(Vu[, k] * m$corr)
      }
      tot
    }
    best <- obj(Lnew[[k1]][mask])
    opt <- stats::optim(Lnew[[k1]][mask] * 1.2 + 0.05, obj,
                        function(par) numDeriv::grad(obj, par),
                        method = "BFGS",
                        control = list(fnscale = -1, reltol = 1e-15,
                                       maxit = 2000))
    expect_gte(best, opt$value - 1e-8)
    expect_equal(Lnew[[k1]][mask], opt$par, tolerance = 1e-4, info = nm)
    expect_true(all(Lnew[[k1]][!mask] == 0))
    if (rp$shared) expect_identical(Lnew[[1]], Lnew[[2]])
  }
})

test_that("EM on the simulated likelihood is monotone", {
  skip_on_cran()
  d <- sim_rpar(G = 40, seed = 36)
  d$x2 <- abs(d$x2) + 0.1
  ct <- lcsur_control(rpar_em_maxit = 15, em_tol = 1e-14)
  for (nm in c("normal_full", "mixed", "within_class")) {
    prob <- rps_prob(rps_configs()[[nm]], d, R = 20)
    prob$eig_lo <- 1e-8
    prob$eig_hi <- 1e8
    # (a start whose classes both hold enough rows)
    th <- rps_theta(prob, 3)
    run <- .fsur_ecm(th, prob, ct, maxit = 500)
    expect_identical(run$iterations, 15L, info = nm)
    expect_true(all(diff(run$trace) >= -1e-8 * abs(run$trace[-1])),
                info = nm)
    expect_gt(run$trace[length(run$trace)], run$trace[1])
  }
  # The generalized EM step does not decrease its objective
  prob <- rps_prob(rps_configs()$mixed, d, R = 20)
  prob$eig_lo <- 1e-8
  prob$eig_hi <- 1e8
  th <- rps_theta(prob, 13)
  e <- .fsur_eval(th, prob, keep_w = TRUE)
  th2 <- .fsur_sim_gem(th, prob, e)
  wf <- list(w = lapply(e$rp, `[[`, "W"), tau = e$tau)
  q1 <- .fsur_eval(th, prob, wfix = wf)$Q
  q2 <- .fsur_eval(th2, prob, wfix = wf)$Q
  expect_gt(q2, q1)
  expect_gte(.fsur_loglik(th2, prob), .fsur_loglik(th, prob))
})

test_that("the simulation engine agrees with the analytic engine", {
  # Oracle 8.2(7): normal terms only, R = 5000
  skip_on_cran()
  d <- sim_rpar(G = 60, seed = 37, T = 4, K = 1)
  rf <- list(y1 = ~ 1 + x1, y2 = ~ x2)
  fa <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = rf, correlated = TRUE)
  fs <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = rf, correlated = TRUE,
              rpar_engine = "simulation", rpar_draws = 5000,
              start = coef(fa), seed = 2)
  expect_identical(fs$model$rpar$engine, "simulation")
  expect_equal(fs$loglik, fa$loglik, tolerance = 1e-3)
  # Simulation error far below the sampling error
  se <- sqrt(diag(fa$vcov))
  expect_lt(max(abs(coef(fs) - coef(fa)) / se), 0.1)
  # The simulated likelihood at the analytic estimates
  prob <- make_prob(rps_forms(), d, group_var = "id", rpar_formula = rf,
                    correlated = TRUE, rpar_engine = "simulation",
                    rpar_draws = 5000)
  expect_equal(.fsur_loglik(fa$model$theta, prob), fa$loglik,
               tolerance = 1e-3)
})

test_that("unit likelihoods equal quadrature for every distribution", {
  skip_on_cran()
  # Oracle 8.2(8): one random term; the engine's average over a midpoint
  # grid of uniforms (the same for every unit) against integrate() of the
  # conditional likelihood over the coefficient's distribution
  skip_if_not_installed("mvtnorm")
  d <- sim_rpar(G = 8, seed = 38, K = 1)
  d$x2 <- abs(d$x2) + 0.2
  Rq <- 2e5
  ug <- (seq_len(Rq) - 0.5) / Rq
  for (dist in c("n", "ln", "t", "u", "g")) {
    prob <- make_prob(rps_forms(), d, group_var = "id",
                      rpar_formula = list(y2 = ~ x2), rpardists = dist,
                      rpar_engine = "simulation", rpar_draws = 2)
    prob$rp$R <- Rq
    prob$rp$Zs[[1]] <- matrix(.fsur_std_draws(ug, dist), prob$G, Rq,
                              byrow = TRUE)
    th <- rps_theta(prob, 14)
    th["Component1:y2:x2"] <- 0.6
    th["Component1:SD:y2:x2"] <- 0.4
    e <- .fsur_eval(th, prob)
    p <- .fsur_unpack(th, prob$map)
    mu <- .fsur_means(p$beta[[1]], prob$X[[1]], prob$offset[[1]], prob$n)
    b <- 0.6
    s <- 0.4
    for (g in seq_len(prob$G)) {
      r <- which(prob$unit == g)
      x <- prob$X[[1]][[2]][r, "x2"]
      cond <- function(cf) vapply(cf, function(cc) {
        res <- prob$Y[r, , drop = FALSE] - mu[r, , drop = FALSE]
        res[, 2] <- res[, 2] - x * (cc - b)
        exp(sum(mvtnorm::dmvnorm(res, sigma = p$Sigma[[1]], log = TRUE)))
      }, numeric(1))
      integ <- switch(
        dist,
        n = stats::integrate(function(cf) cond(cf) * stats::dnorm(cf, b, s),
                             b - 10 * s, b + 10 * s, rel.tol = 1e-12,
                             abs.tol = 0),
        ln = stats::integrate(function(z) cond(exp(b + s * z)) *
                                stats::dnorm(z), -10, 10, rel.tol = 1e-12,
                              abs.tol = 0),
        t = stats::integrate(function(cf) cond(cf) *
                               pmax(0, (s - abs(cf - b)) / s^2),
                             b - s, b + s, rel.tol = 1e-12, abs.tol = 0),
        u = stats::integrate(function(cf) cond(cf) / (2 * s), b - s, b + s,
                             rel.tol = 1e-12, abs.tol = 0),
        g = stats::integrate(function(cf) cond(cf) *
                               stats::dgamma(cf, b^2 / s^2, b / s^2),
                             0, b + 20 * s, rel.tol = 1e-12, abs.tol = 0))
      expect_equal(e$ll_i[g], log(integ$value), tolerance = 1e-6,
                   info = paste(dist, g))
    }
  }
})

# One-class panel with a lognormal slope of x2 in y2 (location -0.3,
# scale 0.5).
sim_lognormal <- function(G, seed, T = 3) {
  withr::with_seed(seed, {
    id <- rep(seq_len(G), each = T)
    n <- G * T
    d <- data.frame(id = id, x1 = rnorm(n), x2 = rnorm(n), x3 = runif(n))
    b <- exp(-0.3 + 0.5 * rnorm(G))
    E <- matrix(rnorm(2 * n), n, 2) %*% chol(matrix(c(1, 0.4, 0.4, 0.8), 2))
    d$y1 <- 1 + 0.5 * d$x1 + E[, 1]
    d$y2 <- b[id] * d$x2 - 0.5 * d$x3 + E[, 2]
    d
  })
}

test_that("simulation fits record their draws and are reproducible", {
  skip_on_cran()
  d <- sim_lognormal(G = 80, seed = 39)
  rf <- list(y2 = ~ x2)
  old <- withr::with_seed(5, {
    s0 <- .Random.seed
    f1 <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
                rpar_formula = rf, rpardists = "ln", rpar_draws = 40,
                seed = 3)
    expect_identical(.Random.seed, s0)
  })
  f2 <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = rf, rpardists = "ln", rpar_draws = 40, seed = 3)
  expect_identical(f1$model$theta, f2$model$theta)
  r <- f1$model$rpar
  expect_identical(r$engine, "simulation")
  expect_identical(r$R, 40L)
  expect_identical(r$draw_type, "halton_shifted")
  expect_identical(r$draw_seed, .fsur_child_seeds(3L, 3L)[3L])
  expect_identical(names(r$signs), "Component1")
  expect_identical(r$dists, c("y2:x2" = "ln"))
  expect_lte(f1$model$numerical$ecm_iterations, 25L)
  # The likelihood of the fit is that of its (re-signed) draws
  prob <- make_prob(rps_forms(), d, group_var = "id", rpar_formula = rf,
                    rpardists = "ln", rpar_draws = 40)
  prob$rp <- .fsur_sim_draws(prob$rp, prob$G, 40L, "halton_shifted",
                             r$draw_seed)
  prob$rp$signs <- unname(lapply(r$signs, unname))
  expect_equal(.fsur_loglik(f1$model$theta, prob), f1$loglik,
               tolerance = 1e-10)
  # A different seed gives different draws
  f3 <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = rf, rpardists = "ln", rpar_draws = 40, seed = 4)
  expect_false(identical(f3$loglik, f1$loglik))
  # Other draw types
  for (dt in c("halton_scrambled", "pseudo")) {
    fx <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
                rpar_formula = rf, rpardists = "ln", rpar_draws = 40,
                seed = 3, control = lcsur_control(draw_type = dt))
    expect_identical(fx$model$rpar$draw_type, dt)
    expect_true(fx$converged, info = dt)
    expect_false(identical(fx$loglik, f1$loglik))
  }
})

test_that("rpar_summary() gives the moments of each distribution", {
  skip_on_cran()
  set.seed(40)
  G <- 120
  id <- rep(seq_len(G), each = 4)
  d <- data.frame(id = id, x = rnorm(4 * G), x2 = runif(4 * G))
  bb <- rep(exp(rnorm(G, -0.4, 0.5)), each = 4)
  d$y1 <- 1 + bb * d$x + rnorm(4 * G, sd = 0.5)
  d$y2 <- -1 + 0.3 * d$x + rnorm(4 * G, sd = 0.5)
  f <- list(y1 = y1 ~ x, y2 = y2 ~ x)
  for (dist in c("ln", "g", "t", "u")) {
    fit <- lcsur(f, d, classes = 1, group_var = "id",
                 rpar_formula = list(y1 = ~ x), rpardists = dist,
                 rpar_draws = 100, seed = 1)
    tm <- rpar_summary(fit)$terms
    mu <- coef(fit)[["Component1:y1:x"]]
    s <- coef(fit)[["Component1:SD:y1:x"]]
    expect_equal(tm$location, mu)
    expect_equal(tm$scale, s)
    expect_identical(tm$distribution, unname(.fsur_dist_names[dist]))
    # Monte Carlo moments of the coefficient distribution
    u <- (seq_len(2e5) - 0.5) / 2e5
    cf <- switch(dist, ln = exp(mu + s * stats::qnorm(u)),
                 g = stats::qgamma(u, mu^2 / s^2, mu / s^2),
                 t = mu + s * .fsur_std_draws(u, "t"),
                 u = mu + s * (2 * u - 1))
    expect_equal(tm$mean, mean(cf), tolerance = 1e-4, info = dist)
    expect_equal(tm$sd, stats::sd(cf), tolerance = 1e-3, info = dist)
    expect_equal(tm$median, unname(stats::quantile(cf, 0.5)),
                 tolerance = 1e-4, info = dist)
    expect_equal(c(tm$p05, tm$p95), unname(stats::quantile(cf, c(0.05,
                                                                0.95))),
                 tolerance = 1e-4, info = dist)
    expect_equal(tm$share_positive, mean(cf > 0), tolerance = 1e-4,
                 info = dist)
    expect_true(all(is.finite(c(tm$mean_se, tm$sd_se))), info = dist)
    expect_true(fit$converged, info = dist)
    # The truth (lognormal, location -0.4 and scale 0.5) is recovered
    if (dist == "ln") {
      expect_lt(abs(mu + 0.4), 0.25)
      expect_lt(abs(s - 0.5), 0.25)
    }
  }
  out <- paste(capture.output(print(summary(fit))), collapse = "\n")
  expect_match(out, "Random parameters: uniform, uncorrelated; simulation",
               fixed = TRUE)
  expect_match(out, "100 shifted Halton draws per unit", fixed = TRUE)
})

test_that("check_draws() refits with more draws", {
  skip_on_cran()
  d <- sim_lognormal(G = 60, seed = 41)
  fit <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
               rpar_formula = list(y2 = ~ x2), rpardists = "ln",
               rpar_draws = 30, seed = 1)
  cd <- check_draws(fit, multiplier = 2)
  expect_s3_class(cd, "fsur_check_draws")
  expect_identical(cd$draws, c(original = 30L, new = 60L))
  expect_equal(cd$loglik[["original"]], fit$loglik)
  expect_equal(cd$loglik[["change"]],
               cd$refit$loglik - fit$loglik)
  expect_identical(cd$table$term, names(coef(fit)))
  expect_equal(cd$max_rel_coef, max(cd$table$rel_change))
  expect_identical(cd$refit$model$rpar$R, 60L)
  expect_false(identical(cd$refit$model$rpar$draw_seed,
                         fit$model$rpar$draw_seed))
  expect_output(print(cd), "30 -> 60 draws")
  # Reproducible with a seed
  expect_equal(check_draws(fit, seed = 9)$loglik,
               check_draws(fit, seed = 9)$loglik)
  expect_error(check_draws(fit, multiplier = -1), "`multiplier`")
  fa <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = list(y2 = ~ x2))
  expect_error(check_draws(fa), "simulation engine")
  fk <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = list(y2 = ~ x2), rpardists = "ln",
              rpar_draws = 20, keep_data = FALSE)
  expect_error(check_draws(fk), "keep_data = TRUE")
})

test_that("mixtures and bootstraps work with the simulation engine", {
  skip_on_cran()
  d <- sim_rpar(G = 80, seed = 42, T = 4)
  d$x2 <- abs(d$x2)
  fit <- lcsur(rps_forms(), d, classes = 2, membership = ~ z,
               group_var = "id", rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
               rpardists = c("y2:x2" = "u"), rpar_draws = 50, n_starts = 3,
               seed = 5)
  expect_true(fit$converged)
  expect_true(all(coef(fit, "rpar") >= 0))
  prob <- make_prob(rps_forms(), d, K = 2, membership = ~ z,
                    group_var = "id",
                    rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                    rpardists = c("y2:x2" = "u"), rpar_draws = 50)
  prob$rp <- .fsur_sim_draws(prob$rp, prob$G, 50L, "halton_shifted",
                             fit$model$rpar$draw_seed)
  prob$rp$signs <- unname(lapply(fit$model$rpar$signs, unname))
  expect_equal(.fsur_loglik(fit$model$theta, prob), fit$loglik,
               tolerance = 1e-10)
  b1 <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = list(y2 = ~ x2), rpardists = "t",
              rpar_draws = 30, stderr = "boot", bootstraps = 5, seed = 2)
  b2 <- lcsur(rps_forms(), d, classes = 1, group_var = "id",
              rpar_formula = list(y2 = ~ x2), rpardists = "t",
              rpar_draws = 30, stderr = "boot", bootstraps = 5, seed = 2)
  expect_identical(b1$vcov, b2$vcov)
  expect_true(all(is.finite(diag(b1$vcov))))
})
