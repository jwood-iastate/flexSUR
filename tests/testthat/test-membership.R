# Membership logit (SPEC 5.5): Newton steps with soft targets, one formula
# for every logit or one formula per non-reference class.

# The objective of the membership step at a coefficient vector g of the
# non-reference logits (in map order).
q_obj <- function(g, prob, V) {
  gam <- .fsur_unpack(replace(numeric(length(prob$map$names)),
                              unlist(prob$map$mem_idx), g), prob$map)$gamma
  sum(V * .fsur_log_prior(NULL, prob, gam))
}

newton_vec <- function(gam, prob) {
  ks <- setdiff(seq_len(prob$K), prob$map$ref)
  unlist(lapply(ks, function(k) gam[[k]]), use.names = FALSE)
}

test_that("the Newton step equals nnet::multinom with hard weighted targets", {
  skip_if_not_installed("nnet")
  d <- sim_moe(300)
  # Classes that depend on z without separating it
  d$cl3 <- withr::with_seed(2, {
    eta <- cbind(0, 0.8 * d$z, -0.5 + 0.4 * (d$u == "b"))
    pr <- exp(eta) / rowSums(exp(eta))
    apply(pr, 1L, function(p) sample.int(3L, 1L, prob = p))
  })
  d$wt <- withr::with_seed(3, sample(1:4, 300, replace = TRUE))
  prob <- make_prob(mix_forms(), d, K = 3, membership = ~ z + u,
                    reference = 1)
  V <- d$wt * .fsur_onehot(d$cl3, 3)
  gam <- .fsur_gamma_update(prob, V)
  expect_false(attr(gam, "ridge"))
  mn <- nnet::multinom(factor(cl3) ~ z + u, data = d, weights = wt,
                       trace = FALSE, reltol = 1e-14, abstol = 1e-14,
                       maxit = 2000)
  cm <- stats::coef(mn)
  expect_equal(unname(gam[[2]]), unname(cm["2", ]), tolerance = 1e-5)
  expect_equal(unname(gam[[3]]), unname(cm["3", ]), tolerance = 1e-5)
  expect_identical(names(gam[[2]]), colnames(cm))
  expect_equal(sum(V * .fsur_log_prior(NULL, prob, gam)),
               as.numeric(stats::logLik(mn)), tolerance = 1e-8)
})

test_that("the Newton step maximizes the soft-target objective", {
  skip_if_not_installed("numDeriv")
  d <- sim_moe(250)
  tau <- withr::with_seed(4, {
    G <- matrix(stats::rgamma(250 * 3, 1), 250, 3)
    G / rowSums(G)
  })
  specs <- list(
    sym = list(membership = ~ z + u, reference = NULL),
    asym = list(membership = list(Class1 = ~ z, Class3 = ~ u + x1),
                reference = 2))
  for (s in specs) {
    prob <- make_prob(mix_forms(), d, K = 3, membership = s$membership,
                      reference = s$reference)
    gam <- .fsur_gamma_update(prob, tau)
    g <- newton_vec(gam, prob)
    gr <- numDeriv::grad(q_obj, g, prob = prob, V = tau)
    expect_lt(max(abs(gr)), 1e-6)
    # Starting from the solution does not move it
    gam2 <- .fsur_gamma_update(prob, tau, gam)
    expect_equal(newton_vec(gam2, prob), g, tolerance = 1e-8)
  }
})

test_that("a singular membership Hessian gets a ridge and is recorded", {
  d <- sim_moe(100)
  prob <- make_prob(mix_forms(), d, K = 2, membership = ~ z)
  prob$W <- lapply(prob$W, function(W) cbind(W, z2 = W[, "z"]))
  prob$map$mem_cols <- lapply(prob$map$mem_cols, c, "z2")
  tau <- .fsur_onehot(d$cl, 2) * 0.8 + 0.1
  gam <- .fsur_membership_newton(prob, tau)
  expect_true(attr(gam, "ridge"))
  expect_true(all(is.finite(gam[[1]])))
})

test_that("membership covariates: likelihood and gradient are exact", {
  skip_if_not_installed("mvtnorm")
  skip_if_not_installed("numDeriv")
  d <- sim_moe(120)
  X1 <- cbind(1, d$x1)
  X2 <- cbind(1, d$x2, d$x3)
  Y <- cbind(d$y1, d$y2)
  Wz <- cbind(1, d$z)
  Wu <- stats::model.matrix(~ u + x1, d)
  specs <- list(
    list(K = 2, membership = ~ z, reference = NULL, W = list(Wz, Wz)),
    list(K = 3, membership = list(Class1 = ~ z, Class3 = ~ u + x1),
         reference = 2, W = list(Wz, NULL, Wu)))
  for (s in specs) {
    for (cv in c("unrestricted", "diagonal_equal")) {
      prob <- make_prob(mix_forms(), d, cv, K = s$K,
                        membership = s$membership, reference = s$reference)
      th <- random_theta(prob, 8)
      p <- .fsur_unpack(th, prob$map)
      eta <- sapply(seq_len(s$K), function(k)
        if (is.null(s$W[[k]]) || (!is.null(s$reference) &&
                                  k == s$reference)) {
          numeric(nrow(Y))
        } else {
          drop(s$W[[k]] %*% p$gamma[[k]])
        })
      pk <- exp(eta) / rowSums(exp(eta))
      dens <- sapply(seq_len(s$K), function(k) {
        mu <- cbind(X1 %*% p$beta[[k]][[1]], X2 %*% p$beta[[k]][[2]])
        pk[, k] * vapply(seq_len(nrow(Y)), function(i)
          mvtnorm::dmvnorm(Y[i, ], mu[i, ], p$Sigma[[k]]), numeric(1))
      })
      expect_equal(.fsur_loglik(th, prob), sum(log(rowSums(dens))),
                   tolerance = 1e-10)
      gn <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
      expect_equal(unname(.fsur_gradient(th, prob)), gn, tolerance = 1e-5)
    }
  }
})

test_that("ECM with membership covariates never decreases the likelihood", {
  d <- sim_moe(300)
  ctl <- lcsur_control(em_tol = 1e-12)
  specs <- list(list(K = 2, membership = ~ z, reference = NULL),
                list(K = 3, membership = list(Class1 = ~ z, Class2 = ~ u),
                     reference = 3))
  for (s in specs) {
    prob <- make_prob(mix_forms(), d, K = s$K, membership = s$membership,
                      reference = s$reference)
    prob$min_n <- rep(1, s$K)
    tau <- withr::with_seed(1, {
      G <- matrix(stats::rgamma(prob$n * s$K, 1), prob$n, s$K)
      G / rowSums(G)
    })
    th0 <- .fsur_theta_from_tau(prob, tau, list(Sigma0 = diag(2)))
    r <- .fsur_ecm(th0, prob, ctl, 300L)
    tr <- r$trace
    expect_true(all(diff(tr) >= -1e-10 * abs(tr[-1])))
    expect_gt(length(tr), 5L)
  }
})

test_that("a fit with membership covariates recovers the truth", {
  skip_on_cran()
  d <- sim_moe(500)
  fit <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 4,
               seed = 1)
  expect_true(fit$converged)
  g <- coef(fit, "membership")
  expect_named(g, c("Membership:Component1:(Intercept)",
                    "Membership:Component1:z"))
  se <- sqrt(diag(vcov(fit, "membership")))
  expect_true(all(abs(g - c(0.3, 1.2)) < 3 * se))
  expect_false(fit$model$numerical$membership_ridge)
  expect_identical(fit$df, 18L)
  # The posterior class probabilities follow z
  expect_gt(stats::cor(fit$model$prior[, 1], d$z), 0.9)
  # mixsur gives the same fit
  m <- mixsur(mix_forms(), d, components = 2, mixing_formula = ~ z,
              n_starts = 4, seed = 1)
  expect_identical(coef(m), coef(fit))
})

test_that("the reference class changes only the parametrization", {
  d <- sim_moe(300)
  a <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 4,
             seed = 1)
  b <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 4,
             seed = 1, reference = 1)
  expect_equal(b$loglik, a$loglik, tolerance = 1e-8)
  expect_named(coef(b, "membership"), c("Membership:Component2:(Intercept)",
                                        "Membership:Component2:z"))
  expect_equal(unname(coef(b, "membership")),
               -unname(coef(a, "membership")), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(vcov(b, "membership")))),
               unname(sqrt(diag(vcov(a, "membership")))), tolerance = 1e-4)
})

test_that("class-specific membership formulas fix the labels", {
  skip_on_cran()
  d <- sim_moe(300)
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1,
               membership = list(Class1 = ~ z))
  expect_false(fit$model$spec$symmetric)
  expect_identical(fit$model$numerical$label_permutation, 1:2)
  expect_equal(fit$loglik,
               lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 1,
                     membership = ~ z)$loglik, tolerance = 1e-6)
  f3 <- lcsur(mix_forms(), d, classes = 3, n_starts = 4, seed = 1,
              membership = list(Component1 = ~ z, Component3 = ~ x1),
              reference = 2)
  expect_named(coef(f3, "membership"),
               c("Membership:Component1:(Intercept)",
                 "Membership:Component1:z",
                 "Membership:Component3:(Intercept)",
                 "Membership:Component3:x1"))
  expect_lt(f3$model$numerical$max_gradient, 1e-3)
  # Bootstrap replicates are not relabelled for asymmetric specifications
  fb <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
              membership = list(Class1 = ~ z), stderr = "boot",
              bootstraps = 5)
  expect_identical(fb$model$boot$n_ambiguous, 0L)
  expect_true(all(is.finite(vcov(fb))))
})

test_that("missing membership covariates drop rows; named starts work", {
  d <- sim_moe(300)
  d$z[c(3, 10)] <- NA
  fit <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 3,
               seed = 1)
  expect_identical(fit$nobs, 298L)
  expect_identical(unname(c(fit$model$na.action)), c(3L, 10L))
  st <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 1,
              start = coef(fit) * 1.01)
  expect_identical(st$model$starts$strategy, "user")
  expect_equal(st$loglik, fit$loglik, tolerance = 1e-8)
  # One class: the membership variables still define the rows
  f1 <- lcsur(mix_forms(), d, classes = 1, membership = ~ z)
  expect_identical(f1$nobs, 298L)
})
