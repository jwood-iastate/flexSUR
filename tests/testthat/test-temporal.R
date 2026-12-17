# Time-varying effects: tv(), temporal_effects(), temporal_tests().

tv_data <- function(n = 400, seed = 1) {
  withr::with_seed(seed, {
    d <- data.frame(year = sample(2019:2021, n, TRUE), x1 = rnorm(n),
                    x2 = rnorm(n), z = rnorm(n))
    b <- c(`2019` = 0.5, `2020` = 1, `2021` = 1.5)[as.character(d$year)]
    e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
    d$y1 <- 1 + b * d$x1 + e[, 1]
    d$y2 <- -1 + 0.5 * d$x2 + e[, 2]
    d
  })
}

# Two classes whose membership logit on z changes with the year.
tv_data2 <- function(n = 600, seed = 2) {
  withr::with_seed(seed, {
    d <- data.frame(year = sample(2019:2021, n, TRUE), x1 = rnorm(n),
                    x2 = rnorm(n), z = rnorm(n))
    g <- c(`2019` = -1.5, `2020` = 0, `2021` = 1.5)[as.character(d$year)]
    p1 <- stats::plogis(0.2 + g * d$z)
    cl <- ifelse(stats::runif(n) < p1, 1L, 2L)
    e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.3, 0.3, 1), 2))
    d$y1 <- ifelse(cl == 1L, 3 + d$x1, -3 - d$x1) + 0.5 * e[, 1]
    d$y2 <- ifelse(cl == 1L, 2 + d$x2, -2) + 0.5 * e[, 2]
    d
  })
}

test_that("tv() builds the step, level and hinge bases", {
  yr <- c(2019, 2020, 2021, 2020)
  x <- c(1, 2, 3, 4)
  s <- tv(x, time = yr)
  expect_s3_class(s, "flex_tv")
  expect_equal(colnames(s), c("yr2019", "yr_step2020", "yr_step2021"))
  expect_equal(unclass(s)[, 1:3, drop = FALSE],
               cbind(x, x * (yr >= 2020), x * (yr >= 2021)),
               ignore_attr = TRUE)
  l <- tv(x, time = yr, basis = "level")
  expect_equal(colnames(l), c("yr2019", "yr2020", "yr2021"))
  expect_equal(unclass(l)[, 1:3],
               cbind(x * (yr == 2019), x * (yr == 2020), x * (yr == 2021)),
               ignore_attr = TRUE)
  h <- tv(x, time = yr, basis = "hinge")
  pos <- match(yr, c(2019, 2020, 2021))
  expect_equal(unclass(h)[, 1:3],
               cbind(x * pos, x * pmax(pos - 1, 0), x * pmax(pos - 2, 0)),
               ignore_attr = TRUE)
  # The intercept and a factor time
  f <- factor(c("b", "a", "b"), levels = c("b", "a"))
  i <- tv(1, time = f, basis = "level")
  expect_equal(colnames(i), c("fb", "fa"))
  expect_equal(unclass(i)[, 1:2], cbind(c(1, 0, 1), c(0, 1, 0)),
               ignore_attr = TRUE)
  expect_equal(attr(i, "levels"), c("b", "a"))
})

test_that("tv() checks its arguments and handles new periods", {
  expect_error(tv(1:3, time = c(1, 1, 1)), "fewer than two")
  expect_error(tv(factor(1:3), time = 1:3), "must be numeric")
  expect_error(tv(1:3, time = 1:2), "different lengths")
  expect_error(tv(1:3, time = 1:3, basis = "smooth"), "s\\(time, by = x\\)")
  expect_error(tv(1, time = 4, levels = 1:3), "not in the estimation data")
  nr <- tv(c(1, 1), time = c(0, 9), levels = 1:3, new_time = "nearest",
           basis = "level")
  expect_equal(unclass(nr)[, 1:3], rbind(c(1, 0, 0), c(0, 0, 1)),
               ignore_attr = TRUE)
  expect_true(all(is.na(tv(1, time = NA, levels = 1:2))))
})

test_that("a tv() fit equals the fit with hand-made basis columns", {
  d <- tv_data()
  fit <- lcsur(list(y1 ~ tv(x1, time = year) + tv(1, time = year),
                    y2 ~ x2), d, classes = 1)
  # Step columns by hand, and the intercept steps
  d$s1 <- d$x1
  d$s2 <- d$x1 * (d$year >= 2020)
  d$s3 <- d$x1 * (d$year >= 2021)
  d$i2 <- 1 * (d$year >= 2020)
  d$i3 <- 1 * (d$year >= 2021)
  ref <- lcsur(list(y1 ~ s1 + s2 + s3 + i2 + i3, y2 ~ x2), d, classes = 1)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)),
               tolerance = 1e-8)
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-6)
  expect_equal(names(coef(fit))[1:6],
               c("Component1:y1:(Intercept)", "Component1:y1:x1:year2019",
                 "Component1:y1:x1:year_step2020",
                 "Component1:y1:x1:year_step2021",
                 "Component1:y1:(Intercept):year_step2020",
                 "Component1:y1:(Intercept):year_step2021"))
})

test_that("the bases give the same fit and the same period effects", {
  d <- tv_data()
  fits <- lapply(c(step = "step", level = "level", hinge = "hinge"),
                 function(b) {
    f <- stats::as.formula(paste0("y1 ~ tv(x1, time = year, basis = \"",
                                  b, "\")"))
    lcsur(list(f, y2 ~ x2), d, classes = 1)
  })
  ll <- vapply(fits, function(f) as.numeric(logLik(f)), numeric(1))
  expect_equal(unname(ll - ll[1]), c(0, 0, 0), tolerance = 1e-8)
  te <- lapply(fits, temporal_effects)
  for (b in c("level", "hinge")) {
    expect_equal(te[[b]]$estimate, te$step$estimate, tolerance = 1e-6)
    expect_equal(te[[b]]$std.error, te$step$std.error, tolerance = 1e-5)
  }
  # The level basis: the effects are its coefficients
  cf <- coef(fits$level)
  nm <- paste0("Component1:y1:x1:year", 2019:2021)
  expect_equal(te$level$estimate, unname(cf[nm]))
  expect_equal(te$level$std.error,
               unname(sqrt(diag(vcov(fits$level))[nm])))
  expect_equal(te$step$period, c("2019", "2020", "2021"))
  expect_true(all(abs(te$step$estimate - c(0.5, 1, 1.5)) <
                    4 * te$step$std.error))
  expect_s3_class(te$step, "tbl_df")
  expect_named(te$step, c("part", "class", "equation", "term", "time",
                          "basis", "period", "estimate", "std.error",
                          "conf.low", "conf.high"))
  # The step basis: the effects are cumulative sums, with the delta-method
  # standard errors
  cs <- coef(fits$step)
  ns <- c("Component1:y1:x1:year2019", "Component1:y1:x1:year_step2020",
          "Component1:y1:x1:year_step2021")
  A <- lower.tri(diag(3), diag = TRUE) * 1
  expect_equal(te$step$estimate, drop(A %*% cs[ns]), ignore_attr = TRUE)
  expect_equal(te$step$std.error,
               sqrt(diag(A %*% vcov(fits$step)[ns, ns] %*% t(A))),
               ignore_attr = TRUE)
  z <- stats::qnorm(0.95)
  te90 <- temporal_effects(fits$step, level = 0.9)
  expect_equal(te90$conf.low, te90$estimate - z * te90$std.error)
})

test_that("temporal_tests() gives the Wald tests of the period effects", {
  d <- tv_data()
  fit <- lcsur(list(y1 ~ tv(x1, time = year, basis = "level"), y2 ~ x2),
               d, classes = 1)
  tt <- temporal_tests(fit)
  expect_equal(tt$test, c("all equal", "2020 vs 2019", "2021 vs 2020"))
  nm <- paste0("Component1:y1:x1:year", 2019:2021)
  b <- coef(fit)[nm]
  V <- vcov(fit)[nm, nm]
  C <- rbind(c(-1, 1, 0), c(0, -1, 1))
  dd <- drop(C %*% b)
  Vd <- C %*% V %*% t(C)
  w <- drop(crossprod(dd, solve(Vd, dd)))
  expect_equal(tt$statistic[1], w, tolerance = 1e-8)
  expect_equal(tt$df[1], 2)
  expect_equal(tt$p.value[1], stats::pchisq(w, 2, lower.tail = FALSE),
               tolerance = 1e-8)
  expect_equal(tt$estimate[-1], unname(dd))
  expect_equal(tt$std.error[-1], sqrt(diag(Vd)))
  # The tests are the same for the step basis, and p-values adjust
  fs <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
  ts <- temporal_tests(fs)
  expect_equal(ts$statistic, tt$statistic, tolerance = 1e-5)
  tb <- temporal_tests(fit, adjust = "bonferroni")
  expect_equal(tb$p.value[-1], pmin(1, 2 * tt$p.value[-1]))
  # Robust covariance
  tr <- temporal_tests(fit, vcov = vcov(fit, type = "robust"))
  expect_false(isTRUE(all.equal(tr$statistic, tt$statistic)))
  expect_error(temporal_tests(fit, vcov = diag(2)), "covariance matrix")
})

test_that("tv(1, ...) with an intercept drops its first column", {
  d <- tv_data()
  fit <- lcsur(list(y1 ~ x1 + tv(1, time = year, basis = "level"),
                    y2 ~ x2), d, classes = 1)
  nm <- names(coef(fit))
  expect_true("Component1:y1:(Intercept)" %in% nm)
  expect_false("Component1:y1:(Intercept):year2019" %in% nm)
  te <- temporal_effects(fit, term = "(Intercept)")
  cf <- coef(fit)
  i0 <- cf[["Component1:y1:(Intercept)"]]
  expect_equal(te$estimate,
               i0 + c(0, cf[["Component1:y1:(Intercept):year2020"]],
                      cf[["Component1:y1:(Intercept):year2021"]]))
  # Without an intercept, all the columns stay
  f0 <- lcsur(list(y1 ~ 0 + x1 + tv(1, time = year, basis = "level"),
                   y2 ~ x2), d, classes = 1)
  expect_true("Component1:y1:(Intercept):year2019" %in% names(coef(f0)))
  expect_equal(as.numeric(logLik(f0)), as.numeric(logLik(fit)),
               tolerance = 1e-8)
})

test_that("predictions on new data use the periods of the fit", {
  d <- tv_data()
  fit <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
  nd <- d[d$year == 2021, ][1:4, ]
  expect_equal(predict(fit, newdata = nd),
               fitted(fit)[as.integer(rownames(nd)), , drop = FALSE],
               ignore_attr = TRUE)
  nd$year <- 2022
  expect_error(predict(fit, newdata = nd), "new_time = \"nearest\"")
  fn <- lcsur(list(y1 ~ tv(x1, time = year, new_time = "nearest"),
                   y2 ~ x2), d, classes = 1)
  p22 <- predict(fn, newdata = nd)
  nd$year <- 2021
  expect_equal(p22, predict(fn, newdata = nd))
})

test_that("tv() works when tv is masked in the formula's environment", {
  d <- tv_data()
  ref <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
  f <- local({
    tv <- function(...) stop("not this tv")
    list(y1 ~ tv(x1, time = year), y2 ~ x2)
  })
  fit <- lcsur(f, d, classes = 1)
  expect_equal(coef(fit), coef(ref))
  expect_equal(predict(fit, newdata = d[1:3, ]),
               predict(ref, newdata = d[1:3, ]))
})

test_that("tv() in the membership formula equals hand-made columns", {
  skip_on_cran()
  d <- tv_data2()
  forms <- list(y1 ~ x1, y2 ~ x2)
  fit <- lcsur(forms, d, classes = 2, membership = ~ tv(z, time = year),
               seed = 3, n_starts = 2)
  d$z1 <- d$z
  d$z2 <- d$z * (d$year >= 2020)
  d$z3 <- d$z * (d$year >= 2021)
  ref <- lcsur(forms, d, classes = 2, membership = ~ z1 + z2 + z3,
               seed = 3, n_starts = 2)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)),
               tolerance = 1e-6)
  expect_true("Membership:Component1:z:year_step2020" %in%
                names(coef(fit)))
  te <- temporal_effects(fit)
  expect_equal(unique(te$part), "membership")
  expect_true(all(is.na(te$equation)))
  # The class of the logit's sign: compare absolute effects to the truth
  expect_equal(abs(te$estimate), c(1.5, 0, 1.5), tolerance = 0.35)
  p <- predict(fit, newdata = d[1:5, ], type = "membership",
               conditioning = "posterior")
  expect_equal(p, fit$model$posterior[1:5, ], ignore_attr = TRUE,
               tolerance = 1e-8)
})

test_that("tv() in class_formula and shared tv() terms", {
  skip_on_cran()
  d <- tv_data2()
  fit <- lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 2, seed = 1,
               class_formula = list(Class1 = list(
                 y1 = ~ tv(x1, time = year))))
  te <- temporal_effects(fit)
  expect_equal(unique(te$class), "Class 1")
  expect_equal(unique(te$equation), "y1")
  expect_equal(te$estimate, rep(1, 3) * sign(te$estimate[1]),
               tolerance = 0.2)
  fs <- lcsur(list(y1 ~ tv(x1, time = year, basis = "level"), y2 ~ x2),
              d, classes = 2, seed = 1,
              shared = list(y1 = "tv(x1, time = year, basis = \"level\")"))
  ts <- temporal_effects(fs)
  expect_equal(unique(ts$class), "Shared")
  expect_equal(nrow(ts), 3L)
})

test_that("tv(basis = \"smooth\") is a varying-coefficient smooth", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- tv_data()
  fit <- lcsur(list(y1 ~ tv(x1, time = year, basis = "smooth"), y2 ~ x2),
               d, classes = 1)
  expect_true(any(grepl("s(year):x1", names(coef(fit)), fixed = TRUE)))
  te <- temporal_effects(fit)
  expect_equal(te$basis, rep("smooth", 3))
  expect_equal(te$period, c("2019", "2020", "2021"))
  expect_true(all(abs(te$estimate - c(0.5, 1, 1.5)) <
                    4 * te$std.error))
  # The effects are the smooth evaluated at the periods
  se <- smoothest(fit, seed = 1, n = 3)
  expect_equal(te$estimate, se$estimate, tolerance = 1e-8)
  tt <- temporal_tests(fit)
  expect_true(tt$df[1] >= 1)
  # A time-varying intercept as a smooth of time
  fi <- lcsur(list(y1 ~ x1 + tv(1, time = year, basis = "smooth"),
                   y2 ~ x2), d, classes = 1)
  ti <- temporal_effects(fi)
  expect_equal(ti$term, rep("(Intercept)", 3))
  expect_error(lcsur(list(y1 ~ tv(x1, time = factor(year),
                                  basis = "smooth"), y2 ~ x2), d,
                     classes = 1), "must be numeric")
})

test_that("tv() in a panel membership needs a unit-constant time", {
  skip_on_cran()
  d <- tv_data2(n = 300)
  d$id <- rep(1:100, each = 3)
  d$cohort <- rep(sample(2019:2021, 100, TRUE), each = 3)
  expect_error(lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 2,
                     membership = ~ tv(z, time = year), group_var = "id",
                     seed = 1), "constant within each unit")
  d$zu <- rep(stats::rnorm(100), each = 3)
  fit <- lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 2,
               membership = ~ tv(zu, time = cohort), group_var = "id",
               seed = 1)
  expect_equal(nrow(temporal_effects(fit)), 3L)
})

test_that("tv() errors and selections", {
  d <- tv_data()
  expect_error(lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 2,
                     membership = ~ tv(z, time = year, basis = "smooth")),
               "not available in the membership formula")
  expect_error(lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 1,
                     rpar_formula = list(y1 = ~ tv(x1, time = year))),
               "tv\\(\\) terms are available")
  expect_error(lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 1,
                     cw_formula = ~ tv(x1, time = year)),
               "tv\\(\\) terms are available")
  expect_error(lcsur(list(y1 ~ tv(x1, time = year, basis = "spline"),
                          y2 ~ x2), d, classes = 1), "`basis` must be")
  plain <- lcsur(list(y1 ~ x1, y2 ~ x2), d, classes = 1)
  expect_error(temporal_effects(plain), "no time-varying effects")
  # Other objects: no method of the flexCore generics
  expect_error(temporal_tests(lm(y1 ~ x1, d)), "no applicable method")
  expect_error(temporal_effects(list()), "no applicable method")
  fit <- lcsur(list(y1 ~ tv(x1, time = year) + tv(x2, time = year),
                    y2 ~ x2), d, classes = 1)
  expect_equal(unique(temporal_effects(fit, term = "x2")$term), "x2")
  expect_error(temporal_effects(fit, term = "x9"), "matches no")
  # A tv() term in an interaction is not summarized
  fi <- lcsur(list(y1 ~ tv(x1, time = year) + tv(x2, time = year):z,
                   y2 ~ x2), d, classes = 1)
  expect_warning(te <- temporal_effects(fi), "interactions")
  expect_equal(unique(te$term), "x1")
  fo <- lcsur(list(y1 ~ tv(x2, time = year):z, y2 ~ x2), d, classes = 1)
  expect_error(suppressWarnings(temporal_effects(fo)), "can be summarized")
})

test_that("eff() leaves out tv() time variables (fix)", {
  d <- tv_data()
  fit <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
  me <- eff(fit)
  expect_false("year" %in% me$variable)
  # One class: the derivative of a row's mean in x1 is its period's
  # effect, so the average is the row-weighted mean of the period effects
  te <- temporal_effects(fit)
  w <- table(factor(d$year, levels = 2019:2021)) / nrow(d)
  est <- me$estimate[me$variable == "x1" & me$equation == "y1"]
  expect_equal(est, sum(w * te$estimate), tolerance = 1e-6)
  expect_error(eff(fit, variables = "year"),
               "temporal_effects")
})
