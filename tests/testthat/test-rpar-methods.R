# Brute-force posterior of the random coefficient of x1 in y1 for one unit
# of a one-class model: the stacked GLS formulas with the unit's full
# covariance (small T only).
p8_brute_posterior <- function(fit, u, data = lcsur_example) {
  b <- coef(fit)
  rows <- data[data$id == u, ]
  Tn <- nrow(rows)
  S <- matrix(c(b[["Component1:Sigma:y1:y1"]], b[["Component1:Sigma:y1:y2"]],
                b[["Component1:Sigma:y1:y2"]], b[["Component1:Sigma:y2:y2"]]),
              2, 2)
  s <- b[["Component1:SD:y1:x1"]]
  r <- as.vector(t(cbind(
    rows$y1 - b[["Component1:y1:(Intercept)"]] - b[["Component1:y1:x1"]] *
      rows$x1,
    rows$y2 - b[["Component1:y2:(Intercept)"]] - b[["Component1:y2:x2"]] *
      rows$x2)))
  z <- as.vector(t(cbind(rows$x1, 0)))
  V <- kronecker(diag(Tn), S) + s^2 * tcrossprod(z)
  Vi <- chol2inv(chol(V))
  list(mean = b[["Component1:y1:x1"]] + s^2 * sum(z * (Vi %*% r)),
       var = s^2 - s^4 * drop(t(z) %*% Vi %*% z), s = s)
}

test_that("rebuilt problems reproduce the log-likelihood with random terms", {
  f1 <- p8_fit_rp1()
  np <- .fsur_new_problem(f1, NULL, weights = TRUE)
  expect_equal(.fsur_loglik(f1$model$theta, np$prob), f1$loglik,
               tolerance = 1e-10)
  skip_on_cran()
  f2 <- p8_fit_rp()
  np <- .fsur_new_problem(f2, NULL, weights = TRUE)
  expect_equal(.fsur_loglik(f2$model$theta, np$prob), f2$loglik,
               tolerance = 1e-10)
  fs <- lcsur(p8_forms(), lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", rpar_formula = list(y1 = ~ x1),
              rpardists = c("y1:x1" = "t"), rpar_draws = 50, n_starts = 1,
              seed = 1)
  np <- .fsur_new_problem(fs, NULL, weights = TRUE)
  expect_equal(.fsur_loglik(fs$model$theta, np$prob), fs$loglik,
               tolerance = 1e-10)
})

test_that("marginal predictions integrate normal random terms", {
  fit <- p8_fit_rp1()
  b <- coef(fit)
  d <- lcsur_example
  s <- b[["Component1:SD:y1:x1"]]
  mu1 <- b[["Component1:y1:(Intercept)"]] + b[["Component1:y1:x1"]] * d$x1
  expect_equal(unname(predict(fit)[, 1]), mu1, tolerance = 1e-10)
  V <- predict(fit, type = "variance")
  expect_equal(V[[5]][1, 1], b[["Component1:Sigma:y1:y1"]] +
                 s^2 * d$x1[5]^2, tolerance = 1e-10)
  expect_equal(V[[5]][1, 2], b[["Component1:Sigma:y1:y2"]],
               tolerance = 1e-10)
  # Density of a row: normal with the marginal covariance
  Y <- as.matrix(d[5, c("y1", "y2")])
  m <- predict(fit)[5, , drop = FALSE]
  expect_equal(predict(fit, type = "density")[5],
               p8_ldmvn(Y, m, V[[5]]), tolerance = 1e-10)
})

test_that("conditional predictions and unit coefficients match the GLS
          posterior", {
  fit <- p8_fit_rp1()
  uc <- unit_coefs(fit)
  expect_named(uc, c("unit", "class", "equation", "term", "estimate",
                     "std.dev", "posterior"))
  for (u in c(1, 17)) {
    bp <- p8_brute_posterior(fit, u)
    r <- uc[uc$unit == as.character(u) & uc$term == "x1" &
              uc$equation == "y1" & uc$class == "Class 1", ]
    expect_equal(r$estimate, bp$mean, tolerance = 1e-8)
    expect_equal(r$std.dev, sqrt(bp$var), tolerance = 1e-8)
  }
  bp <- p8_brute_posterior(fit, 1)
  b <- coef(fit)
  d <- lcsur_example[lcsur_example$id == 1, ]
  pc <- predict(fit, newdata = d, random = "conditional")
  expect_equal(unname(pc[, 1]), b[["Component1:y1:(Intercept)"]] +
                 bp$mean * d$x1, tolerance = 1e-8)
  Vc <- predict(fit, newdata = d, random = "conditional", type = "variance")
  expect_equal(Vc[[2]][1, 1], b[["Component1:Sigma:y1:y1"]] +
                 bp$var * d$x1[2]^2, tolerance = 1e-8)
  # Fixed coefficients have posterior SD 0
  fx <- uc[uc$term == "(Intercept)" & uc$class == "Class 1", ]
  expect_true(all(fx$std.dev == 0))
  # History: the same posterior for rows without responses
  new <- d[, c("id", "x1", "x2")]
  ph <- predict(fit, newdata = new, history = d, random = "conditional")
  expect_equal(ph, pc, tolerance = 1e-10)
})

test_that("the overall unit coefficients average the classes", {
  skip_on_cran()
  fit <- p8_fit_rp()
  uc <- unit_coefs(fit)
  post <- class_probs(fit, conditioning = "posterior")
  u <- "3"
  r <- uc[uc$unit == u & uc$term == "x1" & uc$equation == "y1", ]
  byk <- r$estimate[match(c("Class 1", "Class 2"), r$class)]
  expect_equal(r$estimate[r$class == "Overall"], sum(post[u, ] * byk),
               tolerance = 1e-8)
  sdk <- r$std.dev[match(c("Class 1", "Class 2"), r$class)]
  ov <- sum(post[u, ] * (sdk^2 + byk^2)) - sum(post[u, ] * byk)^2
  expect_equal(r$std.dev[r$class == "Overall"], sqrt(ov), tolerance = 1e-8)
  # Conditional mixture means: posterior-weighted conditional class means
  pc <- predict(fit, random = "conditional", conditioning = "posterior")
  expect_equal(dim(pc), c(600L, 2L))
  expect_false(isTRUE(all.equal(pc, predict(fit, conditioning =
                                              "posterior"))))
})

test_that("the simulation engine agrees with the analytic one", {
  skip_on_cran()
  fa <- p8_fit_rp1()
  fs <- lcsur(p8_forms(), lcsur_example, classes = 1, group_var = "id",
              rpar_formula = list(y1 = ~ x1), rpar_engine = "simulation",
              rpar_draws = 2000, start = coef(fa))
  expect_equal(fs$loglik, fa$loglik, tolerance = 1e-3)
  ua <- unit_coefs(fa)
  us <- unit_coefs(fs)
  i <- ua$term == "x1" & ua$class == "Class 1"
  expect_equal(us$estimate[i], ua$estimate[i], tolerance = 0.02)
  expect_equal(us$std.dev[i], ua$std.dev[i], tolerance = 0.05)
  expect_equal(residuals(fs, type = "quantile"),
               residuals(fa, type = "quantile"), tolerance = 0.02)
  expect_equal(predict(fs, type = "variance", diag_only = TRUE),
               predict(fa, type = "variance", diag_only = TRUE),
               tolerance = 0.01)
})

test_that("marginal means of lognormal terms are exp(mu + s^2 / 2)", {
  skip_on_cran()
  d <- sim_lcsur(n = 150, n_per_unit = 3, classes = 1, seed = 3,
                 beta = list(Class1 = list(y1 = c("(Intercept)" = 1,
                                                  x1 = -0.5),
                                           y2 = c("(Intercept)" = 0,
                                                  x2 = 1))),
                 rpar = list(Class1 = list(y1 = c(x1 = 0.3))),
                 rpardists = c("y1:x1" = "ln"))
  fit <- lcsur(p8_forms(), d, classes = 1, group_var = "id",
               rpar_formula = list(y1 = ~ x1), rpardists = c("y1:x1" = "ln"),
               rpar_draws = 200, seed = 1)
  b <- coef(fit)
  m <- b[["Component1:y1:x1"]]
  s <- b[["Component1:SD:y1:x1"]]
  ec <- exp(m + s^2 / 2)
  expect_equal(unname(predict(fit)[, 1]),
               b[["Component1:y1:(Intercept)"]] + ec * d$x1,
               tolerance = 1e-8)
  vc <- (exp(s^2) - 1) * exp(2 * m + s^2)
  expect_equal(unname(predict(fit, type = "variance",
                              diag_only = TRUE)[, 1]),
               b[["Component1:Sigma:y1:y1"]] + vc * d$x1^2,
               tolerance = 1e-8)
})

test_that("simulate() and prediction intervals draw the random terms", {
  fit <- p8_fit_rp1()
  set.seed(8)
  before <- .Random.seed
  s <- simulate(fit, nsim = 300, seed = 1)
  expect_identical(.Random.seed, before)
  v <- apply(simplify2array(lapply(s, as.matrix)), c(1, 2), var)
  pv <- predict(fit, type = "variance", diag_only = TRUE)
  expect_lt(abs(mean(v[, 1] / pv[, 1]) - 1), 0.05)
  # Rows of a unit share its draw: correlated across rows
  arr <- simplify2array(lapply(s, as.matrix))
  x <- lcsur_example$x1
  big <- which(abs(x) > 1)
  u <- lcsur_example$id[big]
  pair <- big[duplicated(u) | duplicated(u, fromLast = TRUE)][1:2]
  if (lcsur_example$id[pair[1]] == lcsur_example$id[pair[2]]) {
    r <- cor(arr[pair[1], 1, ], arr[pair[2], 1, ])
    expect_gt(r * sign(x[pair[1]] * x[pair[2]]), 0)
  }
  d <- lcsur_example[lcsur_example$id == 1, ]
  a <- predict(fit, d, interval = "prediction", random = "conditional",
               nsim = 200, seed = 4)
  expect_identical(a, predict(fit, d, interval = "prediction",
                              random = "conditional", nsim = 200, seed = 4))
  expect_true(all(a$y1$lwr < a$y1$upr))
})
