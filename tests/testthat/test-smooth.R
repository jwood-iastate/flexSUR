# Smooth terms (Phase 11). Checks: detection and the errors for formulas
# that cannot have smooths, the penalty's gradient against numDeriv,
# mgcv::gam() as the oracle of a one-class fit with a fixed smoothing
# parameter (coefficients and effective degrees of freedom), the ECM is
# monotone in the penalized log-likelihood, the Fellner-Schall loop
# converges, prediction on new data, shared smooths and
# smooth_estimates().

sm_data <- function(n = 300, seed = 1) {
  withr::with_seed(seed, {
    d <- data.frame(x1 = stats::runif(n), x2 = stats::rnorm(n),
                    x3 = stats::runif(n),
                    cl = sample(1:2, n, replace = TRUE))
    e1 <- stats::rnorm(n, sd = 0.3)
    e2 <- 0.5 * e1 + stats::rnorm(n, sd = 0.3)
    d$y1 <- ifelse(d$cl == 1, sin(2 * pi * d$x1), 2 + d$x1) +
      0.5 * d$x2 + e1
    d$y2 <- 1 + 0.3 * d$x2 + (d$cl == 2) + cos(pi * d$x3) + e2
  })
  d
}

sm_forms <- function() {
  list(y1 = y1 ~ x2 + s(x1, k = 6), y2 = y2 ~ x2 + s(x3, k = 5))
}

test_that("smooth terms are detected and restricted to the equations", {
  skip_if_not_installed("mgcv")
  expect_true(.fsur_has_smooth(y ~ x + s(z)))
  expect_true(.fsur_has_smooth(y ~ te(x, z)))
  expect_false(.fsur_has_smooth(y ~ x + log(z)))
  expect_identical(all.vars(.fsur_plain_formula(y ~ x + s(z, k = 4))),
                   c("y", "x", "z"))
  d <- sm_data(120)
  expect_error(lcsur(sm_forms(), d, classes = 2, membership = ~ s(x2),
                     n_starts = 1, seed = 1),
               "equation formulas and `class_formula` only")
  expect_error(lcsur(sm_forms(), d, classes = 1, stderr = "boot"),
               "not available with smooth terms")
  expect_error(lcsur(sm_forms(), d, classes = 1, sp = c(1, 2, 3)),
               "`sp` must be")
  expect_warning(lcsur(y1 ~ x2, d, classes = 1, sp = 1), "`sp` is used")
})

test_that("the penalized gradient matches numDeriv", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("numDeriv")
  d <- sm_data(150)
  prob <- make_prob(sm_forms(), d, K = 2, sp = c(0.5, 2, 1, 3))
  expect_identical(unname(prob$pen$sp), c(0.5, 2, 1, 3))
  expect_false(prob$pen$estimate)
  th <- random_theta(prob, 3)
  g <- .fsur_obj_gradient(th, prob)
  gn <- numDeriv::grad(function(x) .fsur_objective(x, prob), th)
  expect_equal(unname(g), gn, tolerance = 1e-6)
  Hp <- .fsur_pen_hess(prob)
  Hn <- numDeriv::jacobian(function(x) .fsur_pen_grad(x, prob), th)
  expect_equal(unname(Hp), Hn, tolerance = 1e-8)
})

test_that("a one-class fit with a fixed sp equals mgcv::gam()", {
  skip_if_not_installed("mgcv")
  d <- sm_data(250)
  lam <- 0.7
  fit <- lcsur(y1 ~ x2 + s(x1, k = 6), d, classes = 1, sp = lam)
  s2 <- fit$model$Sigma[[1]][1, 1]
  # The Gaussian penalized likelihood -RSS / (2 s2) - lam b'Sb / 2 has
  # the coefficients of gam() with sp = lam * s2
  g <- mgcv::gam(y1 ~ x2 + s(x1, k = 6), data = d, sp = lam * s2)
  b <- coef(fit, block = "regression")
  expect_equal(unname(b), unname(coef(g)), tolerance = 1e-6)
  # The effective degrees of freedom of the smooth: gam()'s treat the
  # variance as known, while diag(V H) also has the information between
  # the coefficients and the variance, which is not zero at a penalized
  # maximum (X'(y - X b) / s2 = lam S b), so they differ slightly
  expect_equal(fit$smooth$table$edf, sum(g$edf[-(1:2)]), tolerance = 1e-2)
  expect_equal(fit$smooth$table$k, 5L)
  # The total: intercept, slope, the smooth and the variance
  expect_equal(fit$df, 3 + sum(g$edf[-(1:2)]), tolerance = 1e-2)
})

test_that("the smooth test uses the smooth's values at the data", {
  skip_if_not_installed("mgcv")
  # With a very large smoothing parameter the smooth is the straight line
  # (one EDF), and the test is the Wald test of a linear term
  d <- sm_data(300)
  d$y1 <- 1 + 0.2 * d$x1 + 0.5 * d$x2 + stats::rnorm(300, sd = 0.3)
  fs <- lcsur(y1 ~ x2 + s(x1, k = 6), d, classes = 1, sp = 1e9)
  fl <- lcsur(y1 ~ x2 + x1, d, classes = 1)
  sm <- fs$smooth$table
  expect_equal(sm$edf, 1, tolerance = 1e-4)
  expect_equal(sm$df, 1)
  z <- summary(fl)$coefficients
  z <- z$statistic[z$term == "Component1:y1:x1"]
  expect_equal(sm$Chi.sq, z^2, tolerance = 1e-3)
})

test_that("ECM increases the penalized log-likelihood", {
  skip_if_not_installed("mgcv")
  d <- sm_data(250)
  fit <- lcsur(sm_forms(), d, classes = 2, n_starts = 2, seed = 1,
               sp = 1, stderr = "none")
  tr <- fit$model$numerical$ecm_trace
  expect_true(all(diff(tr) > -1e-8 * abs(tr[-1])))
  expect_true(fit$converged)
  expect_lt(fit$model$numerical$max_gradient, 1e-4)
  # The reported log-likelihood is not penalized
  expect_gt(fit$loglik, fit$smooth$pen_loglik)
})

test_that("the smoothing parameters are estimated and the fit predicts", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- sm_data(300)
  fit <- lcsur(sm_forms(), d, classes = 2, n_starts = 3, seed = 1)
  expect_true(fit$smooth$fs$converged)
  tab <- fit$smooth$table
  expect_identical(nrow(tab), 4L)
  expect_true(all(tab$edf > 0.9 & tab$edf <= tab$k + 1e-8))
  expect_true(all(c("edf", "k", "lambda", "Chi.sq", "p.value") %in%
                    names(tab)))
  # The basis on new data is the training basis
  p1 <- predict(fit)
  p2 <- predict(fit, newdata = d)
  expect_equal(p1, p2, tolerance = 1e-10, ignore_attr = TRUE)
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("Smooth terms:", out)))
  expect_true(any(grepl("Fellner-Schall", out)))
  # Basis coefficients are not in the coefficient tables
  expect_false(any(grepl("^s\\(x1\\)\\.1 ", trimws(out))))
  expect_equal(AIC(fit), -2 * fit$loglik + 2 * fit$df)
})

test_that("a smooth shared by the classes has one penalty", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- sm_data(250)
  fit <- lcsur(sm_forms(), d, classes = 2, n_starts = 2, seed = 2,
               shared = list(y2 = "s(x3)"), sp = 1, stderr = "none")
  tab <- fit$smooth$table
  expect_identical(sum(tab$class == "Shared"), 1L)
  expect_identical(nrow(tab), 3L)
  b <- fit$model$beta
  expect_equal(b$Component1$y2[grepl("^s\\(x3\\)", names(b$Component1$y2))],
               b$Component2$y2[grepl("^s\\(x3\\)", names(b$Component2$y2))])
})

test_that("smooths of expressions and factor-by smooths predict and give
          estimates consistent with predict() (fix)", {
  skip_if_not_installed("mgcv")
  d <- sm_data(200)
  d$x1p <- d$x1 + 0.1
  fit <- lcsur(list(y1 = y1 ~ x2 + s(log(x1p), k = 5), y2 = y2 ~ x2), d,
               classes = 1, sp = 1, stderr = "none")
  expect_equal(unname(predict(fit, newdata = d[1:5, c("x1p", "x2")])),
               unname(predict(fit)[1:5, ]), tolerance = 1e-10)
  expect_error(predict(fit, newdata = d[1:5, "x2", drop = FALSE]),
               "lacks the variable(s) x1p", fixed = TRUE)
  se <- smooth_estimates(fit, n = 7, seed = 1)
  expect_true("log(x1p)" %in% names(se))
  expect_equal(range(se[["log(x1p)"]]), range(log(d$x1p)))
  # The smooth at the grid, against predict() at x1p = exp(grid)
  p <- predict(fit, newdata = data.frame(x1p = exp(se[["log(x1p)"]]),
                                         x2 = 0))[, "y1"]
  expect_equal(p - p[1], se$estimate - se$estimate[1], tolerance = 1e-8)

  # A transformation outside base R (stats::qlogis) and a user's function
  d$x1q <- 0.05 + 0.9 * d$x1
  sq <- function(x) sqrt(x)
  fq <- lcsur(list(y1 = y1 ~ x2 + s(qlogis(x1q), k = 5) + s(sq(x3), k = 4),
                   y2 = y2 ~ x2), d, classes = 1, sp = 1, stderr = "none")
  expect_equal(unname(predict(fq, newdata = d[1:5, c("x1q", "x2", "x3")])),
               unname(predict(fq)[1:5, ]), tolerance = 1e-10)
  sq_est <- smooth_estimates(fq, n = 5, seed = 1)
  expect_equal(range(sq_est[["qlogis(x1q)"]], na.rm = TRUE),
               range(stats::qlogis(d$x1q)))
  expect_equal(range(sq_est[["sq(x3)"]], na.rm = TRUE), range(sqrt(d$x3)))

  d$g <- factor(ifelse(d$x3 > 0.5, "a", "b"))
  fit2 <- lcsur(list(y1 = y1 ~ g + s(x1, by = g, k = 5), y2 = y2 ~ x2), d,
                classes = 1, sp = 1, stderr = "none")
  se2 <- smooth_estimates(fit2, n = 6, seed = 1)
  expect_identical(nrow(se2), 12L)
  for (lv in c("a", "b")) {
    s2 <- se2[grepl(paste0("g", lv, "$"), se2$term), ]
    nd <- data.frame(x1 = s2$x1, g = factor(lv, levels = c("a", "b")),
                     x2 = 0)
    p2 <- predict(fit2, newdata = nd)[, "y1"]
    expect_equal(p2 - p2[1], s2$estimate - s2$estimate[1],
                 tolerance = 1e-8, label = lv)
  }
})

test_that("estimated smoothing parameters are refused with restrictions on
          smooth coefficients (fix)", {
  skip_if_not_installed("mgcv")
  d <- sm_data(150)
  r <- "Class1:y2:s(x3).1 = Class2:y2:s(x3).1"
  expect_error(make_prob(sm_forms(), d, K = 2, restrictions = r),
               "Give fixed smoothing parameters with `sp`")
  prob <- make_prob(sm_forms(), d, K = 2, restrictions = r, sp = 1)
  expect_false(prob$pen$estimate)
  # Restrictions on other coefficients leave sp = NULL available
  prob <- make_prob(sm_forms(), d, K = 2,
                    restrictions = "Class1:y2:x2 = Class2:y2:x2")
  expect_true(prob$pen$estimate)
})

test_that("a shared smooth must have the same basis in every class (fix)", {
  skip_if_not_installed("mgcv")
  d <- sm_data(150)
  for (cf in list(~ x2 + s(x3, k = 7), ~ x2 + s(x3, k = 5, bs = "cr"))) {
    expect_error(make_prob(sm_forms(), d, K = 2, shared = list(y2 = "s(x3)"),
                           class_formula = list(Class2 = list(y2 = cf)),
                           sp = 1),
                 "different basis in Class 2 than in Class 1")
  }
  # The same specification written again in class_formula is accepted
  prob <- make_prob(sm_forms(), d, K = 2, shared = list(y2 = "s(x3)"),
                    class_formula = list(Class2 = list(y2 = ~ x2 +
                                                         s(x3, k = 5))),
                    sp = 1)
  expect_identical(sum(vapply(prob$pen$blocks, function(b)
    identical(b$class, "Shared"), logical(1))), 1L)
})

test_that("smooth_estimates() evaluates the smooths with bands", {
  skip_if_not_installed("mgcv")
  d <- sm_data(200)
  fit <- lcsur(y1 ~ x2 + s(x1, k = 6), d, classes = 1, sp = 0.5)
  set.seed(5)
  before <- .Random.seed
  se <- smooth_estimates(fit, n = 50, nsim = 500, seed = 3)
  expect_identical(.Random.seed, before)
  expect_identical(nrow(se), 50L)
  expect_identical(attr(se, "seed"), 3L)
  expect_true(all(se$conf.low <= se$estimate & se$estimate <= se$conf.high))
  # Simultaneous bands are wider than pointwise ones
  expect_true(all(se$conf.high.sim - se$conf.low.sim >=
                    se$conf.high - se$conf.low))
  expect_identical(smooth_estimates(fit, n = 50, nsim = 500, seed = 3), se)
  # The estimate is the basis times the coefficients
  b <- coef(fit, block = "regression")
  si <- fit$smooth$blocks[[1]]$info
  X <- mgcv::PredictMat(si$smooth, data.frame(x1 = se$x1))
  expect_equal(se$estimate, drop(X %*% b[grepl("s\\(x1\\)", names(b))]),
               ignore_attr = TRUE)
  expect_error(smooth_estimates(fit, term = "s(x9)"), "matches no smooth")
  f0 <- lcsur(y1 ~ x1, d, classes = 1)
  expect_error(smooth_estimates(f0), "no smooth terms")
})
