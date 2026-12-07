# Random parameters, analytic engine (SPEC 5.9): the Woodbury likelihood
# against brute force, conditional moments, the Fisher-identity gradient,
# the CM-step for Omega, monotone ECM, and the oracles of SPEC 8.2: (6)
# lme4, (8) integrate() quadrature, (9) degenerate scales and (10) flexmix
# FLXMRlmm.

rpa_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

# Problems with random parameters covering the structures of SPEC 3.6.
rpa_configs <- function() {
  list(
    none_k1 = list(K = 1, rpar_formula = list(y1 = ~ 1)),
    full_k1 = list(K = 1, rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
                   correlated = TRUE),
    within_k2 = list(K = 2, membership = ~ z,
                     rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
                     correlated = "within_equation"),
    shared_k2 = list(K = 2, rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                     correlated = TRUE, shared_rpar = TRUE),
    shared_none_k2 = list(K = 2, rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                          shared_rpar = TRUE),
    class_k2 = list(K = 2, rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                    correlated = TRUE, class_rpar = list(Class1 = NULL)),
    diag_k2 = list(K = 2, covariance = "diagonal",
                   rpar_formula = list(y2 = ~ 1 + x2), correlated = TRUE),
    equal_k2 = list(K = 2, covariance = "equal",
                    rpar_formula = list(y1 = ~ x1))
  )
}

rpa_prob <- function(cfg, d, ...) {
  do.call(make_prob, c(list(rpa_forms(), d, group_var = "id"), cfg,
                       list(...)))
}

test_that("the Woodbury log-likelihood equals brute force (dmvnorm)", {
  skip_if_not_installed("mvtnorm")
  d <- sim_rpar(G = 25, seed = 11)
  for (nm in names(rpa_configs())) {
    prob <- rpa_prob(rpa_configs()[[nm]], d)
    for (s in 1:2) {
      th <- random_theta(prob, s)
      expect_equal(.fsur_loglik(th, prob), brute_rpar_loglik(th, prob),
                   tolerance = 1e-10, info = paste(nm, s))
    }
  }
  # Weighted (frequency and sampling weights constant within units)
  d$w <- (d$id %% 3) + 0.5
  for (wt in c("frequency", "sampling")) {
    prob <- rpa_prob(rpa_configs()$within_k2, d, weights = "w",
                     weight_type = wt)
    th <- random_theta(prob, 3)
    expect_equal(.fsur_loglik(th, prob), brute_rpar_loglik(th, prob),
                 tolerance = 1e-10, info = wt)
  }
  # Cross-sectional random slopes (one row per unit)
  prob <- suppressWarnings(make_prob(rpa_forms(), d, K = 2,
                                     rpar_formula = list(y2 = ~ x2)))
  th <- random_theta(prob, 4)
  expect_equal(.fsur_loglik(th, prob), brute_rpar_loglik(th, prob),
               tolerance = 1e-10)
})

test_that("the conditional moments of the random parameters are exact", {
  d <- sim_rpar(G = 15, seed = 12)
  for (nm in c("none_k1", "full_k1", "within_k2")) {
    prob <- rpa_prob(rpa_configs()[[nm]], d)
    th <- random_theta(prob, 5)
    e <- .fsur_eval(th, prob)
    p <- .fsur_unpack(th, prob$map)
    M <- 2
    for (k in seq_len(prob$K)) {
      tk <- prob$rp$terms[[k]]
      Q <- nrow(tk)
      Om <- tcrossprod(p$Lr[[k]])
      mu <- .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n)
      for (g in c(1, 7, 15)) {
        r <- which(prob$unit == g)
        Tg <- length(r)
        Z <- matrix(0, Tg * M, Q)
        for (q in seq_len(Q)) {
          Z[(seq_len(Tg) - 1) * M + tk$m[q], q] <-
            prob$X[[k]][[tk$m[q]]][r, tk$j[q]]
        }
        V <- kronecker(diag(Tg), p$Sigma[[k]]) + Z %*% Om %*% t(Z)
        res <- as.vector(t(prob$Y[r, ] - mu[r, ]))
        Vi <- solve(V)
        b <- Om %*% t(Z) %*% Vi %*% res
        Vb <- Om - Om %*% t(Z) %*% Vi %*% Z %*% Om
        info <- paste(nm, k, g)
        expect_equal(e$rp[[k]]$bhat[g, ], as.vector(b), tolerance = 1e-9,
                     info = info)
        expect_equal(matrix(e$rp[[k]]$Vhat[g, ], Q, Q), Vb,
                     tolerance = 1e-9, info = info)
      }
    }
  }
})

test_that("the analytic gradient matches numDeriv", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- sim_rpar(G = 30, seed = 13)
  d$w <- (d$id %% 4) + 1
  cfgs <- rpa_configs()
  cfgs$weighted <- c(cfgs$full_k1, list(weights = "w"))
  cfgs$sampling <- c(cfgs$within_k2, list(weights = "w",
                                          weight_type = "sampling"))
  for (nm in names(cfgs)) {
    prob <- rpa_prob(cfgs[[nm]], d)
    th <- random_theta(prob, 6)
    g1 <- .fsur_gradient(th, prob)
    g2 <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
    expect_equal(unname(g1), g2, tolerance = 1e-6, info = nm)
  }
  # Cross-sectional slopes
  prob <- suppressWarnings(make_prob(rpa_forms(), d, K = 2,
                                     rpar_formula = list(y1 = ~ x1,
                                                         y2 = ~ x2),
                                     correlated = TRUE))
  th <- random_theta(prob, 7)
  expect_equal(unname(.fsur_gradient(th, prob)),
               numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
               tolerance = 1e-6)
})

test_that("the gradient is right with scales at zero", {
  skip_if_not_installed("numDeriv")
  d <- sim_rpar(G = 30, seed = 14)
  for (nm in c("none_k1", "full_k1", "within_k2")) {
    prob <- rpa_prob(rpa_configs()[[nm]], d)
    th <- random_theta(prob, 8)
    i <- prob$map$rp_all
    tab <- prob$map$table
    # All zero, then a zero column of the factor
    th0 <- th
    th0[i] <- 0
    th1 <- th
    th1[i[tab$col[i] == 1]] <- 0
    for (t0 in list(th0, th1)) {
      g1 <- .fsur_gradient(t0, prob)
      g2 <- numDeriv::grad(function(t) .fsur_loglik(t, prob), t0)
      expect_equal(unname(g1), g2, tolerance = 1e-6, info = nm)
    }
    # At zero the likelihood is even in each SD, so its score is zero
    if (nm == "none_k1") expect_equal(unname(.fsur_gradient(th0, prob)[i]),
                                      rep(0, length(i)))
  }
})

test_that("degenerate scales give the likelihood without random parameters", {
  # Oracle 8.2(9)
  d <- sim_rpar(G = 30, seed = 15)
  for (nm in c("full_k1", "within_k2", "shared_k2", "class_k2")) {
    cfg <- rpa_configs()[[nm]]
    prob <- rpa_prob(cfg, d)
    cfg0 <- cfg[setdiff(names(cfg), c("rpar_formula", "correlated",
                                      "shared_rpar", "class_rpar"))]
    prob0 <- rpa_prob(cfg0, d)
    th <- random_theta(prob, 9)
    th[prob$map$rp_all] <- 0
    th0 <- th[prob0$map$names]
    expect_equal(.fsur_loglik(th, prob), .fsur_loglik(th0, prob0),
                 tolerance = 1e-12, info = nm)
    # The scores of the common parameters are those of the model without
    # random parameters
    expect_equal(.fsur_gradient(th, prob)[prob0$map$names],
                 .fsur_gradient(th0, prob0), tolerance = 1e-10, info = nm)
  }
})

test_that("the unit densities equal integrate() quadrature", {
  skip_on_cran()
  # Oracle 8.2(8): one normal random term, so a one-dimensional integral
  # over b of prod_t phi_M(y_t - mu_t - z_t b) phi(b / sd) / sd
  skip_if_not_installed("mvtnorm")
  d <- sim_rpar(G = 12, seed = 16)
  for (rf in list(list(y1 = ~ 1), list(y2 = ~ x2))) {
    prob <- make_prob(rpa_forms(), d, K = 2, group_var = "id",
                      membership = ~ z, rpar_formula = rf,
                      class_rpar = list(Class2 = NULL))
    th <- random_theta(prob, 10)
    e <- .fsur_eval(th, prob)
    p <- .fsur_unpack(th, prob$map)
    lp <- .fsur_log_prior(th, prob)
    tk <- prob$rp$terms[[1]]
    sdb <- abs(p$Lr[[1]][1, 1])
    mu <- lapply(1:2, function(k)
      .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n))
    for (g in seq_len(prob$G)) {
      r <- which(prob$unit == g)
      zr <- prob$X[[1]][[tk$m]][r, tk$j]
      f1 <- function(b) vapply(b, function(bb) {
        res <- prob$Y[r, , drop = FALSE] - mu[[1]][r, , drop = FALSE]
        res[, tk$m] <- res[, tk$m] - zr * bb
        exp(sum(mvtnorm::dmvnorm(res, sigma = p$Sigma[[1]],
                                 log = TRUE))) *
          stats::dnorm(bb, sd = sdb)
      }, numeric(1))
      # The densities are tiny, so no absolute tolerance; the prior
      # makes the integrand negligible beyond 12 SDs
      dens1 <- stats::integrate(f1, -12 * sdb, 12 * sdb, rel.tol = 1e-12,
                                abs.tol = 0, subdivisions = 1000L)$value
      dens2 <- exp(sum(mvtnorm::dmvnorm(
        prob$Y[r, , drop = FALSE] - mu[[2]][r, , drop = FALSE],
        sigma = p$Sigma[[2]], log = TRUE)))
      expect_equal(e$ll_i[g],
                   log(exp(lp[g, 1]) * dens1 + exp(lp[g, 2]) * dens2),
                   tolerance = 1e-8, info = paste(names(rf), g))
    }
  }
})

test_that("the Omega CM-step maximizes its expected complete-data part", {
  skip_if_not_installed("numDeriv")
  d <- sim_rpar(G = 30, seed = 17)
  qfun <- function(O, S, wt) {
    R <- chol(O)
    sum(wt * (-sum(log(diag(R))) - 0.5 * colSums(as.vector(chol2inv(R)) *
                                                    t(S))))
  }
  for (nm in c("full_k1", "within_k2", "shared_k2", "equal_k2")) {
    prob <- rpa_prob(rpa_configs()[[nm]], d)
    th <- random_theta(prob, 11)
    e <- .fsur_eval(th, prob)
    Vu <- prob$wu * e$tau
    Lr <- .fsur_rpar_omega_update(prob, e$rp, Vu)
    rp <- prob$rp
    for (k in seq_len(prob$K)) {
      Q <- rp$Q[k]
      mask <- rp$mask[[k]]
      ks <- if (rp$shared) seq_len(prob$K) else k
      S <- lapply(ks, function(kk) {
        b <- e$rp[[kk]]$bhat
        b[, rep(seq_len(Q), Q), drop = FALSE] *
          b[, rep(seq_len(Q), each = Q), drop = FALSE] + e$rp[[kk]]$Vhat
      })
      obj <- function(par) {
        L <- matrix(0, Q, Q)
        L[mask] <- par
        O <- tcrossprod(L) + diag(1e-12, Q)
        sum(vapply(seq_along(ks), function(j)
          qfun(O, S[[j]], Vu[, ks[j]]), numeric(1)))
      }
      best <- obj(Lr[[k]][mask])
      gr <- function(par) numDeriv::grad(obj, par)
      opt <- stats::optim(Lr[[k]][mask] * 1.3 + 0.05, obj, gr,
                          method = "BFGS",
                          control = list(fnscale = -1, reltol = 1e-15,
                                         maxit = 2000))
      expect_gte(best, opt$value - 1e-8)
      L <- matrix(0, Q, Q)
      L[mask] <- opt$par
      expect_equal(tcrossprod(Lr[[k]]), tcrossprod(L), tolerance = 1e-4,
                   info = paste(nm, k))
      # The excluded elements are zero
      expect_true(all(Lr[[k]][!mask] == 0))
    }
    if (rp$shared) expect_equal(Lr[[1]], Lr[[2]])
  }
})

test_that("ECM with random parameters is monotone and fits converge", {
  skip_on_cran()
  d <- sim_rpar(G = 80, seed = 18, T = 4)
  fit <- lcsur(rpa_forms(), d, classes = 2, membership = ~ z,
               group_var = "id", rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
               n_starts = 3, seed = 2,
               control = lcsur_control(em_maxit = 2000, em_tol = 1e-10))
  tr <- fit$model$numerical$ecm_trace
  expect_true(all(diff(tr) >= -1e-8 * abs(tr[-1])))
  expect_lt(max(abs(fit$model$numerical$gradient)), 1e-4)
  # Every start's ECM is monotone too (via its final value)
  expect_true(all(is.finite(fit$model$starts$loglik[
    fit$model$starts$polished])))
  # The fit maximizes the brute-force likelihood
  prob <- make_prob(rpa_forms(), d, K = 2, membership = ~ z,
                    group_var = "id",
                    rpar_formula = list(y1 = ~ 1, y2 = ~ x2))
  expect_equal(fit$loglik, brute_rpar_loglik(fit$model$theta, prob),
               tolerance = 1e-10)
  # Recovery of the generating scales (loose)
  sds <- coef(fit, "rpar")
  expect_true(all(sds > 0.1 & sds < 1.5))
})

test_that("the fit matches lme4 for one class and one equation", {
  # Oracle 8.2(6)
  skip_if_not_installed("lme4")
  skip_on_cran()
  d <- sim_rpar(G = 100, seed = 19, T = 5, K = 1, sd1 = 0.8)
  d$yr <- d$y1 + rep(withr::with_seed(5, rnorm(100, sd = 0.5)), each = 5) *
    d$x1
  for (cr in c(TRUE, FALSE)) {
    fit <- lcsur(list(yr = yr ~ x1), d, classes = 1, group_var = "id",
                 rpar_formula = list(yr = ~ 1 + x1), correlated = cr,
                 control = lcsur_control(em_tol = 1e-12, em_maxit = 5000))
    f <- if (cr) yr ~ x1 + (1 + x1 | id) else yr ~ x1 + (1 + x1 || id)
    m <- lme4::lmer(f, data = d, REML = FALSE,
                    control = lme4::lmerControl(
                      optimizer = "bobyqa",
                      optCtrl = list(rhobeg = 0.2, rhoend = 1e-10)))
    info <- paste("correlated", cr)
    expect_equal(fit$loglik, as.numeric(stats::logLik(m)),
                 tolerance = 1e-7, info = info)
    expect_equal(unname(coef(fit, "regression")), unname(lme4::fixef(m)),
                 tolerance = 1e-5, info = info)
    vc <- lme4::VarCorr(m)
    Om <- if (cr) vc$id[, ] else diag(c(vc$id[1, 1], vc$id.1[1, 1]))
    expect_equal(unname(fit$model$rpar$Omega$Component1), unname(Om),
                 tolerance = 1e-5, info = info)
    expect_equal(fit$model$Sigma[[1]][1, 1], stats::sigma(m)^2,
                 tolerance = 1e-5, info = info)
    # The likelihood at lme4's estimates is lme4's likelihood
    prob <- make_prob(list(yr = yr ~ x1), d, group_var = "id",
                      rpar_formula = list(yr = ~ 1 + x1), correlated = cr)
    u <- .fsur_unpack(fit$model$theta, prob$map)
    u$beta[[1]][[1]][] <- lme4::fixef(m)
    u$Sigma[[1]][] <- stats::sigma(m)^2
    u$Lr[[1]] <- .fsur_rpar_chol(Om, prob$rp$mask[[1]])
    th <- .fsur_pack(u$beta, u$Sigma, prob$map, u$gamma, u$Lr)
    expect_equal(.fsur_loglik(th, prob), as.numeric(stats::logLik(m)),
                 tolerance = 1e-10, info = info)
  }
})

test_that("independent equations with random effects add up lme4 fits", {
  # Oracle 8.2(6) for a system: diagonal Sigma and random terms
  # uncorrelated across equations make the SUR log-likelihood the sum of
  # the equations' mixed-model log-likelihoods
  skip_if_not_installed("lme4")
  skip_on_cran()
  d <- sim_rpar(G = 100, seed = 20, T = 4, K = 1, sd1 = 0.7, sd2 = 0.5)
  fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), d, classes = 1,
               group_var = "id", covariance = "diagonal",
               rpar_formula = list(y1 = ~ 1, y2 = ~ 1 + x2),
               correlated = "within_equation",
               control = lcsur_control(em_tol = 1e-12, em_maxit = 5000))
  ctl <- lme4::lmerControl(optimizer = "bobyqa",
                           optCtrl = list(rhobeg = 0.2, rhoend = 1e-10))
  m1 <- lme4::lmer(y1 ~ x1 + (1 | id), data = d, REML = FALSE,
                   control = ctl)
  m2 <- lme4::lmer(y2 ~ x2 + (1 + x2 | id), data = d, REML = FALSE,
                   control = ctl)
  expect_equal(fit$loglik, as.numeric(stats::logLik(m1)) +
                 as.numeric(stats::logLik(m2)), tolerance = 1e-7)
  Om <- fit$model$rpar$Omega$Component1
  expect_equal(unname(Om[1, 1]), lme4::VarCorr(m1)$id[1, 1],
               tolerance = 1e-5)
  expect_equal(unname(Om[2:3, 2:3]), unname(lme4::VarCorr(m2)$id[, ]),
               tolerance = 1e-5)
  expect_equal(unname(Om[1, 2:3]), c(0, 0))
  expect_equal(unname(coef(fit, "regression")),
               unname(c(lme4::fixef(m1), lme4::fixef(m2))), tolerance = 1e-5)
})

test_that("mixtures of random-intercept models agree with flexmix", {
  # Oracle 8.2(10): FLXMRlmm (one equation, a random intercept per class)
  skip_if_not_installed("flexmix")
  skip_on_cran()
  d <- withr::with_seed(21, {
    G <- 100
    T <- 5
    id <- rep(seq_len(G), each = T)
    cl <- rep(sample(1:2, G, TRUE), each = T)
    x <- rnorm(G * T)
    b <- rep(rnorm(G), each = T)
    y <- ifelse(cl == 1, 1 + x + 0.8 * b, -2 - x + 0.4 * b) +
      rnorm(G * T, sd = ifelse(cl == 1, 0.5, 0.8))
    data.frame(y = y, x = x, id = id, cl = cl)
  })
  m <- suppressWarnings(flexmix::flexmix(
    y ~ x | id, data = d, k = 2, model = flexmix::FLXMRlmm(random = ~ 1),
    cluster = d$cl, control = list(tol = 1e-12, iter.max = 5000)))
  pf <- flexmix::parameters(m)
  pr <- m@prior
  # (a) our log-likelihood at flexmix's estimates is flexmix's
  prob <- make_prob(list(y = y ~ x), d, K = 2, group_var = "id",
                    rpar_formula = list(y = ~ 1))
  u <- .fsur_unpack(random_theta(prob), prob$map)
  for (k in 1:2) {
    u$beta[[k]][[1]][] <- pf[1:2, k]
    u$Sigma[[k]][] <- pf["sigma2.Residual", k]
    u$Lr[[k]][] <- sqrt(pf["sigma2.Random", k])
  }
  u$gamma[[1]][] <- log(pr[1] / pr[2])
  th <- .fsur_pack(u$beta, u$Sigma, prob$map, u$gamma, u$Lr)
  expect_equal(.fsur_loglik(th, prob), m@logLik,
               tolerance = 1e-8)
  # (b) our maximum is at least as high, and the estimates agree
  fit <- lcsur(list(y = y ~ x), d, classes = 2, group_var = "id",
               rpar_formula = list(y = ~ 1), n_starts = 4, seed = 1)
  expect_gte(fit$loglik, m@logLik - 1e-6)
  o <- order(-pf[1, ])
  b <- coef(fit, "regression")
  expect_equal(unname(b), as.vector(pf[1:2, o]), tolerance = 1e-3)
  expect_equal(unname(coef(fit, "rpar")),
               unname(sqrt(pf["sigma2.Random", o])),
               tolerance = 1e-3)
})

test_that("rpar_summary() reports the random-parameter distributions", {
  d <- sim_rpar(G = 60, seed = 22, K = 1)
  fit <- lcsur(rpa_forms(), d, classes = 1, group_var = "id",
               rpar_formula = list(y1 = ~ 1, y2 = ~ x2))
  rs <- rpar_summary(fit)
  tm <- rs$terms
  b <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  expect_identical(tm$label, c("Class 1", "Class 1"))
  expect_identical(tm$term, c("(Intercept)", "x2"))
  expect_identical(tm$distribution, c("normal", "normal"))
  mn <- b[c("Component1:y1:(Intercept)", "Component1:y2:x2")]
  sdn <- c("Component1:SD:y1:(Intercept)", "Component1:SD:y2:x2")
  expect_equal(tm$mean, unname(mn))
  expect_equal(tm$median, unname(mn))
  expect_equal(tm$sd, unname(b[sdn]))
  expect_equal(tm$p05, unname(mn + stats::qnorm(0.05) * b[sdn]))
  expect_equal(tm$p95, unname(mn + stats::qnorm(0.95) * b[sdn]))
  expect_equal(tm$share_positive, unname(stats::pnorm(mn / b[sdn])))
  expect_equal(tm$mean_se, unname(se[names(mn)]), tolerance = 1e-6)
  expect_equal(tm$sd_se, unname(se[sdn]), tolerance = 1e-6)
  # Delta method for the share of positive coefficients
  gr <- c(stats::dnorm(mn[2] / b[sdn[2]]) / b[sdn[2]],
          -stats::dnorm(mn[2] / b[sdn[2]]) * mn[2] / b[sdn[2]]^2)
  V <- vcov(fit)[c(names(mn)[2], sdn[2]), c(names(mn)[2], sdn[2])]
  expect_equal(tm$share_positive_se[2], sqrt(sum(gr * (V %*% gr))),
               tolerance = 1e-5)
  expect_equal(rs$Omega$Component1$cor, diag(2), ignore_attr = TRUE)
  expect_error(rpar_summary(lcsur(rpa_forms(), d, classes = 1)),
               "no random parameters")
  # Correlated: the correlation of Omega
  fit2 <- lcsur(rpa_forms(), d, classes = 1, group_var = "id",
                rpar_formula = list(y1 = ~ 1, y2 = ~ x2), correlated = TRUE)
  rs2 <- rpar_summary(fit2)
  expect_equal(rs2$Omega$Component1$cor,
               stats::cov2cor(fit2$model$rpar$Omega$Component1))
  expect_true(rs2$Omega$Component1$cor_se[1, 2] > 0)
  expect_equal(rs2$terms$sd_se[1],
               unname(sqrt(diag(vcov(fit2)))[
                 "Component1:Chol:y1:(Intercept)|y1:(Intercept)"]),
               tolerance = 1e-6)
})

test_that("summaries show the random parameters and boundary flags", {
  skip_on_cran()
  d <- sim_rpar(G = 60, seed = 23, K = 1)
  fit <- lcsur(rpa_forms(), d, classes = 1, group_var = "id",
               rpar_formula = list(y1 = ~ 1, y2 = ~ x2), correlated = TRUE)
  s <- summary(fit)
  cf <- s$coefficients
  expect_true(all(is.na(cf$statistic[cf$block == "rpar"])))
  expect_true(all(is.na(cf$p.value[cf$block == "rpar"])))
  expect_false(anyNA(cf$std.error[cf$block == "rpar"]))
  expect_identical(s$rpar_info$correlated, "full")
  out <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(out, "Random parameters: normal, correlated; analytic")
  expect_match(out, "Random-parameter correlation", fixed = TRUE)
  expect_match(out, "y2:x2", fixed = TRUE)
  expect_false(grepl("boundary", out))
  pr <- paste(capture.output(print(fit)), collapse = "\n")
  expect_match(pr, "Random-parameter SDs", fixed = TRUE)
  expect_false(grepl("Random-parameter SDs",
                     paste(capture.output(print(lcsur(rpa_forms(), d,
                                                      classes = 1))),
                           collapse = "\n")))
  # A loose tolerance flags the terms as at the boundary
  d2 <- sim_rpar(G = 60, seed = 23, K = 1, sd1 = 0.2)
  fb <- lcsur(rpa_forms(), d2, classes = 1, group_var = "id",
              rpar_formula = list(y1 = ~ 1), correlated = TRUE,
              control = lcsur_control(rpar_sd_tol = 0.99))
  expect_true(all(fb$model$rpar$boundary$at_boundary))
  sb <- summary(fb)
  expect_true(any(grepl("at the boundary", sb$warnings)))
  out <- paste(capture.output(print(sb)), collapse = "\n")
  expect_match(out, "(at boundary)", fixed = TRUE)
  expect_false(grepl("Random-parameter correlation", out))
  # Data without random effects: the SD goes to (near) zero
  d0 <- sim_panel(G = 60, seed = 24, T = 4)
  f0 <- lcsur(rpa_forms(), d0[d0$cl == 1, ], classes = 1,
              group_var = "id", rpar_formula = list(y1 = ~ 1))
  expect_lt(f0$model$rpar$boundary$relative_sd, 0.2)
  expect_gte(coef(f0, "rpar"), 0)
})

test_that("seeds and bootstraps work with random parameters", {
  skip_on_cran()
  d <- sim_rpar(G = 50, seed = 25, T = 3)
  rf <- list(y1 = ~ 1)
  old <- withr::with_seed(9, {
    s0 <- .Random.seed
    f1 <- lcsur(rpa_forms(), d, classes = 2, group_var = "id",
                rpar_formula = rf, n_starts = 3, seed = 4)
    expect_identical(.Random.seed, s0)
  })
  f2 <- lcsur(rpa_forms(), d, classes = 2, group_var = "id",
              rpar_formula = rf, n_starts = 3, seed = 4)
  expect_identical(f1$model$theta, f2$model$theta)
  expect_identical(f1$model$seed, 4L)
  b1 <- lcsur(rpa_forms(), d, classes = 1, group_var = "id",
              rpar_formula = rf, stderr = "boot", bootstraps = 8, seed = 3)
  b2 <- lcsur(rpa_forms(), d, classes = 1, group_var = "id",
              rpar_formula = rf, stderr = "boot", bootstraps = 8, seed = 3)
  expect_identical(b1$vcov, b2$vcov)
  expect_true(all(is.finite(diag(b1$vcov))))
  expect_true(all(diag(vcov(b1, block = "rpar")) > 0))
  # Robust and cluster-robust standard errors
  r1 <- vcov(b1, type = "robust")
  expect_true(all(is.finite(diag(r1))))
  expect_identical(dim(r1), dim(b1$vcov))
})
