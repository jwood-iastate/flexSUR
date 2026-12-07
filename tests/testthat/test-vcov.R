test_that("normal SEs invert the numDeriv Hessian (delta method)", {
  skip_if_not_installed("numDeriv")
  d <- sim_sur(150)
  fit <- lcsur(sur_forms(), d, classes = 1)
  prob <- make_prob(sur_forms(), d)
  th <- fit$model$theta
  H <- numDeriv::hessian(function(t) .fsur_loglik(t, prob), th)
  Vt <- solve(-H)
  J <- numDeriv::jacobian(function(t) .fsur_natural(t, prob$map), th)
  V <- J %*% Vt %*% t(J)
  expect_equal(unname(fit$model$vcov_theta), Vt, tolerance = 1e-5)
  expect_equal(unname(vcov(fit)), V, tolerance = 1e-5)
  expect_identical(fit$vcov_type, "hessian")
  expect_identical(dimnames(vcov(fit)),
                   list(names(coef(fit)), names(coef(fit))))
})

test_that("maxLik and numDeriv Hessians of the analytic gradient agree", {
  skip_if_not_installed("numDeriv")
  d <- sim_sur(120)
  a <- lcsur(sur_forms(), d, classes = 1)
  b <- lcsur(sur_forms(), d, classes = 1,
             control = lcsur_control(hessian_method = "numDeriv"))
  expect_identical(b$model$numerical$hessian_method, "numDeriv")
  expect_equal(a$model$hessian, b$model$hessian, tolerance = 1e-6)
  expect_equal(vcov(a), vcov(b), tolerance = 1e-6)
  prob <- make_prob(sur_forms(), d)
  expect_equal(.fsur_hessian(a$model$theta, prob, "maxLik"),
               .fsur_hessian(a$model$theta, prob, "numDeriv"),
               tolerance = 1e-6)
})

test_that("robust SEs equal sandwich::sandwich() and an independent sandwich", {
  skip_if_not_installed("sandwich")
  skip_if_not_installed("numDeriv")
  d <- sim_sur(150)
  fit <- lcsur(sur_forms(), d, classes = 1, stderr = "robust")
  expect_identical(fit$vcov_type, "robust")
  expect_equal(vcov(fit), sandwich::sandwich(fit), tolerance = 1e-8)
  expect_equal(vcov(fit), vcov(lcsur(sur_forms(), d, classes = 1),
                               type = "robust"))
  # Independent: per-unit scores by numerical differentiation of the unit
  # log-densities
  prob <- make_prob(sur_forms(), d)
  th <- fit$model$theta
  Ui <- numDeriv::jacobian(function(t) .fsur_eval(t, prob)$ll_i, th)
  B <- fit$model$bread_theta
  Vt <- B %*% crossprod(Ui) %*% B
  J <- fit$model$jacobian
  expect_equal(unname(vcov(fit)), unname(J %*% Vt %*% t(J)),
               tolerance = 1e-5)
  expect_equal(dim(sandwich::estfun(fit)), c(150L, length(coef(fit))))
  expect_equal(colnames(sandwich::estfun(fit)), names(coef(fit)))
  expect_equal(unname(colSums(sandwich::estfun(fit))),
               rep(0, length(coef(fit))), tolerance = 1e-5)
})

test_that("cluster-robust SEs equal sandwich::vcovCL()", {
  skip_if_not_installed("sandwich")
  d <- sim_sur(200)
  fit <- lcsur(sur_forms(), d, classes = 1, cluster = ~ g)
  expect_identical(fit$vcov_type, "cluster")
  expect_identical(fit$model$n_clusters, c(g = 15L))
  expect_equal(vcov(fit), sandwich::vcovCL(fit, cluster = d$g,
                                           type = "HC0"),
               tolerance = 1e-8, ignore_attr = TRUE)
  # The same clusters given as a column name or a vector
  f2 <- lcsur(sur_forms(), d, classes = 1, cluster = "g")
  f3 <- lcsur(sur_forms(), d, classes = 1, cluster = d$g)
  expect_equal(vcov(f2), vcov(fit))
  expect_equal(vcov(f3), vcov(fit))
  # Recomputed after the fit, from another clustering
  fn <- lcsur(sur_forms(), d, classes = 1)
  v <- vcov(fn, type = "cluster", cluster = ~ g)
  expect_equal(v, vcov(fit), ignore_attr = TRUE)
  expect_identical(attr(v, "n_clusters"), c(g = 15L))
  expect_equal(vcov(fit, type = "cluster"), vcov(fit), ignore_attr = TRUE)
  expect_equal(vcov(fit, type = "clustered"), vcov(fit), ignore_attr = TRUE)
  expect_error(vcov(fn, type = "cluster"), "needs `cluster`")
  # Every unit its own cluster: robust times n / (n - 1)
  d$id <- seq_len(nrow(d))
  fi <- lcsur(sur_forms(), d, classes = 1, cluster = ~ id)
  expect_equal(vcov(fi), vcov(fn, type = "robust") * 200 / 199,
               ignore_attr = TRUE)
})

test_that("two-way clustering follows Cameron, Gelbach and Miller", {
  skip_if_not_installed("sandwich")
  d <- sim_sur(240)
  fit <- lcsur(sur_forms(), d, classes = 1, cluster = ~ g + h)
  vg <- sandwich::vcovCL(fit, cluster = d$g, type = "HC0")
  vh <- sandwich::vcovCL(fit, cluster = d$h, type = "HC0")
  vgh <- sandwich::vcovCL(fit, cluster = paste(d$g, d$h), type = "HC0")
  expect_equal(vcov(fit), vg + vh - vgh, ignore_attr = TRUE,
               tolerance = 1e-8)
  expect_identical(fit$model$n_clusters, c(g = 15L, h = 6L))
})

test_that("cluster arguments are validated", {
  d <- sim_sur(60)
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
  expect_error(lcsur(f, d, classes = 1, cluster = ~ nothere),
               "not found in the data")
  expect_error(lcsur(f, d, classes = 1, cluster = ~ 1), "at least one")
  expect_error(lcsur(f, d, classes = 1, cluster = 1:7),
               "one value per row")
  d$cl <- d$g
  d$cl[4] <- NA
  expect_error(lcsur(f, d, classes = 1, cluster = ~ cl), "missing values")
  # A vector per analysis row, after listwise deletion
  d$x1[1] <- NA
  a <- lcsur(f, d, classes = 1, cluster = d$g[-1])
  b <- lcsur(f, d, classes = 1, cluster = d$g)
  expect_equal(vcov(a), vcov(b))
})

test_that("bootstrap SEs are reproducible and close to the normal SEs", {
  d <- sim_sur(300)
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)
  a <- lcsur(f, d, classes = 1, stderr = "boot", bootstraps = 100,
             seed = 11)
  b <- lcsur(f, d, classes = 1, stderr = "boot", bootstraps = 100,
             seed = 11)
  expect_identical(a$vcov_type, "bootstrap")
  expect_identical(vcov(a), vcov(b))
  expect_identical(a$model$boot$B, 100L)
  expect_identical(a$model$boot$failures, 0L)
  expect_identical(dim(a$model$boot$natural), c(100L, length(coef(a))))
  ratio <- sqrt(diag(vcov(a))) / sqrt(diag(vcov(a, type = "normal")))
  expect_true(all(ratio > 0.7 & ratio < 1.4))
  c2 <- lcsur(f, d, classes = 1, stderr = "boot", bootstraps = 100,
              seed = 12)
  expect_false(identical(vcov(a), vcov(c2)))
})

test_that("stderr = 'none' gives NA covariances", {
  d <- sim_sur(60)
  f <- lcsur(y1 ~ x1, d, classes = 1, stderr = "none")
  expect_identical(f$vcov_type, "none")
  expect_true(all(is.na(vcov(f))))
  expect_false(anyNA(vcov(f, type = "normal")))
})

test_that("a non-PD information gives NA and names the parameters", {
  H <- -diag(c(2, 1, 0))
  dimnames(H) <- list(c("a", "b", "c"), c("a", "b", "c"))
  expect_warning(r <- .fsur_info_inverse(H), "not positive definite.*: c")
  expect_false(r$pd)
  expect_true(all(is.na(r$V)))
  expect_identical(r$offending, "c")
  expect_silent(r2 <- .fsur_info_inverse(H, warn = FALSE))
  ok <- .fsur_info_inverse(-diag(c(4, 1)))
  expect_true(ok$pd)
  expect_equal(ok$condition, 4)
})

test_that("mixture SEs: Hessian, sandwich and delta method are exact", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  skip_if_not_installed("sandwich")
  d <- sim_moe(300)
  fit <- lcsur(mix_forms(), d, classes = 2, membership = ~ z + u,
               n_starts = 3, seed = 1, stderr = "robust")
  prob <- make_prob(mix_forms(), d, K = 2, membership = ~ z + u)
  th <- fit$model$theta
  H <- numDeriv::hessian(function(t) .fsur_loglik(t, prob), th)
  J <- numDeriv::jacobian(function(t) .fsur_natural(t, prob$map), th)
  # Compare the information with the numerical Hessian, not their
  # inverses: inverting magnifies the numerical Hessian's error (here
  # about 300-fold, past 1e-4 on macOS) because some parameters are
  # strongly correlated.
  Vt <- unname(fit$model$bread_theta)
  expect_equal(solve(Vt), -H, tolerance = 1e-5)
  expect_equal(unname(vcov(fit, type = "normal")), J %*% Vt %*% t(J),
               tolerance = 1e-8)
  # Robust: the stored scores equal numerical unit scores
  Ui <- numDeriv::jacobian(function(t) .fsur_eval(t, prob)$ll_i, th)
  expect_equal(unname(fit$model$scores), Ui, tolerance = 1e-6)
  expect_equal(vcov(fit), sandwich::sandwich(fit), tolerance = 1e-8)
  expect_equal(vcov(fit, type = "cluster", cluster = ~ u),
               sandwich::vcovCL(fit, cluster = d$u, type = "HC0",
                                cadjust = TRUE),
               tolerance = 1e-8, ignore_attr = TRUE)
  expect_identical(rownames(vcov(fit, "membership")),
                   c("Membership:Component1:(Intercept)",
                     "Membership:Component1:z", "Membership:Component1:ub",
                     "Membership:Component1:uc"))
})
