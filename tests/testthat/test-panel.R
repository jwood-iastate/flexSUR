# Panels (group_var): the likelihood, scores, starts, inference and checks
# with one class per unit (SPEC 3.2).

# Brute-force panel log-likelihood with mvtnorm::dmvnorm():
# sum_g w_g log sum_k pi_gk prod_t phi(y_gt).
brute_panel_loglik <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  K <- prob$K
  lp <- .fsur_log_prior(theta, prob)
  ll <- numeric(prob$G)
  for (g in seq_len(prob$G)) {
    r <- which(prob$unit == g)
    a <- numeric(K)
    for (k in seq_len(K)) {
      mu <- .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]],
                        prob$n)
      a[k] <- lp[g, k] + sum(vapply(r, function(i)
        mvtnorm::dmvnorm(prob$Y[i, ], mu[i, ], p$Sigma[[k]], log = TRUE),
        numeric(1)))
    }
    ll[g] <- max(a) + log(sum(exp(a - max(a))))
  }
  sum(prob$wu * ll)
}

test_that("the panel log-likelihood equals a brute-force dmvnorm sum", {
  skip_if_not_installed("mvtnorm")
  d <- sim_panel(G = 40, seed = 2)
  # The log prior is checked independently: a logit on the unit's z
  for (cv in c("unrestricted", "diagonal")) {
    prob <- make_prob(mix_forms(), d, cv, K = 2, membership = ~ z,
                      group_var = "id")
    expect_equal(prob$G, 40L)
    th <- random_theta(prob, seed = 3)
    expect_equal(.fsur_loglik(th, prob), brute_panel_loglik(th, prob),
                 tolerance = 1e-10)
    gam <- .fsur_unpack(th, prob$map)$gamma
    zu <- d$z[!duplicated(d$id)]
    eta <- gam[[1]][["(Intercept)"]] + gam[[1]][["z"]] * zu
    expect_equal(exp(.fsur_log_prior(th, prob))[, 1], stats::plogis(eta),
                 tolerance = 1e-12)
  }
  # With unit weights
  w <- withr::with_seed(4, sample(1:3, 40, replace = TRUE))[d$id]
  prob <- make_prob(mix_forms(), d, K = 2, membership = ~ z,
                    group_var = "id", weights = w)
  th <- random_theta(prob, seed = 5)
  expect_equal(.fsur_loglik(th, prob), brute_panel_loglik(th, prob),
               tolerance = 1e-10)
})

test_that("panel scores sum the rows of a unit and match numDeriv", {
  skip_if_not_installed("numDeriv")
  d <- sim_panel(G = 30, seed = 6)
  w <- withr::with_seed(7, stats::runif(30, 0.5, 2))[d$id]
  for (cv in cov_types) {
    prob <- make_prob(mix_forms(), d, cv, K = 2, membership = ~ z,
                      group_var = "id", weights = w)
    th <- random_theta(prob, seed = 8)
    expect_equal(.fsur_gradient(th, prob),
                 numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
                 tolerance = 1e-6, ignore_attr = TRUE)
    S <- .fsur_scores(th, prob)
    expect_equal(dim(S), c(30L, length(th)))
  }
  # Shared coefficients in a panel
  prob <- make_prob(mix_forms(), d, K = 2, group_var = "id",
                    shared = list(y1 = "x1"))
  th <- random_theta(prob, seed = 9)
  expect_equal(.fsur_gradient(th, prob),
               numDeriv::grad(function(t) .fsur_loglik(t, prob), th),
               tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("a panel of single rows equals the cross-sectional model", {
  d <- sim_moe(n = 200, seed = 10)
  d$id <- sample(seq_len(200))
  f0 <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 4,
              seed = 1)
  f1 <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 4,
              seed = 1, group_var = "id")
  expect_equal(f1$loglik, f0$loglik, tolerance = 1e-8)
  expect_equal(coef(f1), coef(f0), tolerance = 1e-5)
  expect_equal(f1$nobs, 200L)
})

test_that("one class: panel estimates equal the pooled fit, SEs cluster by unit", {
  d <- sim_panel(G = 80, seed = 11)
  f0 <- lcsur(mix_forms(), d, classes = 1, membership = ~ z)
  f1 <- lcsur(mix_forms(), d, classes = 1, group_var = "id",
              membership = ~ z)
  expect_equal(f1$loglik, f0$loglik, tolerance = 1e-10)
  expect_equal(coef(f1), coef(f0), tolerance = 1e-8)
  expect_equal(vcov(f1), vcov(f0), tolerance = 1e-6)
  expect_equal(nobs(f1), 80L)
  expect_equal(nobs(f0), nrow(d))
  expect_equal(f1$BIC, -2 * f1$loglik + f1$df * log(80))
  # Robust with unit scores = cluster-robust by unit of the pooled rows
  # (without the G / (G - 1) factor)
  G <- 80
  expect_equal(vcov(f1, type = "robust") * G / (G - 1),
               vcov(f0, type = "cluster", cluster = ~ id),
               tolerance = 1e-6, ignore_attr = TRUE)
  # Clusters that contain whole units: the same as the pooled fit
  site <- (d$id - 1) %/% 8
  expect_equal(vcov(f1, type = "cluster", cluster = site),
               vcov(f0, type = "cluster", cluster = site),
               tolerance = 1e-6, ignore_attr = TRUE)
  expect_error(vcov(f1, type = "cluster", cluster = ~ x1),
               "clusters must contain whole units")
  expect_error(lcsur(mix_forms(), d, classes = 1, group_var = "id",
                     cluster = ~ x1), "clusters must contain whole units")
  expect_output(print(f1), "80 units \\(")
})

test_that("membership variables and weights must be constant within units", {
  d <- sim_panel(G = 30, seed = 12)
  expect_error(lcsur(mix_forms(), d, classes = 2, membership = ~ x1,
                     group_var = "id"),
               "must be constant within each unit.*x1")
  expect_error(lcsur(mix_forms(), d, classes = 2, group_var = "id",
                     membership = list(Class1 = ~ x2)),
               "constant within each unit")
  expect_error(lcsur(mix_forms(), d, classes = 1, group_var = "id",
                     weights = seq_len(nrow(d))),
               "`weights` must be constant within each unit")
  expect_error(lcsur(mix_forms(), d, classes = 1, group_var = 3),
               "`group_var` must be the name")
  expect_error(lcsur(mix_forms(), d, classes = 1,
                     group_var = c("id", "id")), "`group_var` must be")
})

test_that("panel identifiers: several columns, missing values, order", {
  d <- sim_panel(G = 40, seed = 13)
  d$a <- (d$id - 1) %/% 10
  d$b <- (d$id - 1) %% 10
  f1 <- lcsur(mix_forms(), d, classes = 1, group_var = c("a", "b"))
  f2 <- lcsur(mix_forms(), d, classes = 1, group_var = "id")
  expect_equal(f1$loglik, f2$loglik)
  expect_equal(nobs(f1), 40L)
  expect_equal(f1$model$unit_ids[1:2], c("0:0", "0:1"))
  d2 <- d
  d2$id[d2$id == 1] <- NA
  f3 <- lcsur(mix_forms(), d2, classes = 1, group_var = "id")
  expect_equal(nobs(f3), 39L)
  expect_equal(length(f3$model$na.action), sum(d$id == 1))
  # Units are numbered in the order of their sorted identifiers, whatever
  # the order of the rows
  d3 <- d[sample(nrow(d)), ]
  d3$id <- paste0("u", d3$id)
  f4 <- lcsur(mix_forms(), d3, classes = 2, group_var = "id", n_starts = 3,
              seed = 2, membership = ~ z)
  expect_identical(f4$model$unit_ids, sort(unique(d3$id)))
  expect_identical(rownames(f4$model$posterior), f4$model$unit_ids)
  expect_equal(nrow(f4$model$prior), 40L)
  expect_equal(f4$model$unit, match(d3$id, f4$model$unit_ids))
})

test_that("panel mixtures recover the classes of the units", {
  d <- sim_panel(G = 150, seed = 14)
  f <- lcsur(mix_forms(), d, classes = 2, membership = ~ z,
             group_var = "id", n_starts = 6, seed = 3)
  expect_true(f$converged)
  truth <- d$cl[!duplicated(d$id)]
  modal <- max.col(f$model$posterior)
  agree <- max(mean(modal == truth), mean(modal != truth))
  expect_gt(agree, 0.97)
  # Class 1 is the larger class (shares about 0.55-0.6)
  b <- coef(f)
  k1 <- if (abs(b[["Component1:y1:x1"]] - 0.5) < 0.2) 1 else 2
  expect_equal(b[[paste0("Component", k1, ":y1:x1")]], 0.5, tolerance = 0.2)
  expect_equal(f$class_sizes$posterior_sum, as.numeric(table(modal)),
               tolerance = 0.05)
  expect_equal(sum(f$class_sizes$posterior_sum), 150)
  # ECM is monotone on the panel likelihood
  tr <- f$model$numerical$ecm_trace
  expect_true(all(diff(tr) >= -1e-8 * abs(tr[-1])))
})

test_that("panel starts are drawn per unit and accept unit or row inputs", {
  skip_on_cran()
  d <- sim_panel(G = 60, seed = 15)
  truth <- d$cl[!duplicated(d$id)]
  fu <- lcsur(mix_forms(), d, classes = 2, group_var = "id", n_starts = 1,
              start = truth, seed = 1)
  fr <- lcsur(mix_forms(), d, classes = 2, group_var = "id", n_starts = 1,
              start = d$cl, seed = 1)
  expect_equal(fu$loglik, fr$loglik)
  expect_equal(coef(fu), coef(fr))
  tau <- cbind(truth == 1, truth == 2) * 1
  fm <- lcsur(mix_forms(), d, classes = 2, group_var = "id", n_starts = 1,
              start = tau, seed = 1)
  expect_equal(fm$loglik, fu$loglik)
  bad <- d$cl
  bad[1] <- 3 - bad[1]
  expect_error(lcsur(mix_forms(), d, classes = 2, group_var = "id",
                     n_starts = 1, start = bad), "constant within each unit")
  expect_error(lcsur(mix_forms(), d, classes = 2, group_var = "id",
                     n_starts = 1, start = truth[-1]), "one entry \\(row\\) per unit")
  # Generated starts: reproducible, caller RNG unchanged
  set.seed(99)
  before <- .Random.seed
  f1 <- lcsur(mix_forms(), d, classes = 2, group_var = "id", n_starts = 6,
              seed = 5)
  expect_identical(.Random.seed, before)
  f2 <- lcsur(mix_forms(), d, classes = 2, group_var = "id", n_starts = 6,
              seed = 5)
  expect_identical(coef(f1), coef(f2))
  expect_identical(f1$model$starts, f2$model$starts)
})

test_that("the panel subset problem keeps whole units", {
  d <- sim_panel(G = 25, seed = 16)
  prob <- make_prob(mix_forms(), d, K = 2, membership = ~ z,
                    group_var = "id")
  th <- random_theta(prob, seed = 17)
  e <- .fsur_eval(th, prob)
  all_units <- .fsur_subset_problem(prob, seq_len(25))
  expect_equal(.fsur_loglik(th, all_units), e$loglik)
  i <- c(3, 3, 7, 25)
  pb <- .fsur_subset_problem(prob, i)
  expect_equal(pb$G, 4L)
  expect_equal(pb$n, sum(d$id %in% c(3, 7, 25)) + sum(d$id == 3))
  expect_equal(.fsur_loglik(th, pb), sum(e$ll_i[i]))
  # Frequencies replace the weights
  pf <- .fsur_subset_problem(prob, c(3, 7), c(2, 1))
  expect_equal(.fsur_loglik(th, pf), 2 * e$ll_i[3] + e$ll_i[7])
})

test_that("the bootstrap resamples units of a panel", {
  skip_on_cran()
  d <- sim_panel(G = 60, seed = 18, T = 3)
  f <- lcsur(mix_forms(), d, classes = 1, group_var = "id",
             stderr = "boot", bootstraps = 30, seed = 4)
  expect_equal(f$model$boot$B, 30)
  expect_equal(f$model$boot$failures, 0L)
  se_b <- sqrt(diag(vcov(f)))
  se_r <- sqrt(diag(vcov(f, type = "robust")))
  expect_true(all(abs(log(se_b / se_r)) < log(1.6)))
  f2 <- lcsur(mix_forms(), d, classes = 1, group_var = "id",
              stderr = "boot", bootstraps = 30, seed = 4)
  expect_identical(vcov(f), vcov(f2))
})
