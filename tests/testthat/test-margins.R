test_that("marginal effects of a one-class model are its coefficients", {
  fit <- lcsur(p8_forms(), lcsur_example, classes = 1, group_var = "id")
  me <- marginal_effects(fit)
  expect_named(me, c("variable", "equation", "estimate", "std.error",
                     "statistic", "p.value"))
  expect_equal(me$variable, c("x1", "x1", "x2", "x2"))
  b <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  i <- me$variable == "x1" & me$equation == "y1"
  expect_equal(me$estimate[i], b[["Component1:y1:x1"]], tolerance = 1e-7)
  expect_equal(me$std.error[i], se[["Component1:y1:x1"]], tolerance = 1e-5)
  i <- me$variable == "x1" & me$equation == "y2"
  expect_equal(me$estimate[i], 0)
  expect_equal(me$std.error[i], 0)
  # Regression test: no NaN test statistic for a structural zero
  expect_true(is.na(me$statistic[i]) && !is.nan(me$statistic[i]))
  expect_true(is.na(me$p.value[i]))
})

test_that("marginal effects through the class probabilities match the
          analytic derivatives", {
  fit <- p8_fit()
  h <- p8_coef_parts(fit)
  b <- coef(fit)
  me <- marginal_effects(fit)
  pi1 <- h$prior[, 1]
  gz <- b[["Membership:Component1:z"]]
  dz <- pi1 * (1 - pi1) * gz * (h$mu[[1]] - h$mu[[2]])
  expect_equal(me$estimate[me$variable == "z"], unname(colMeans(dz)),
               tolerance = 1e-6)
  ex1 <- mean(pi1 * b[["Component1:y1:x1"]] +
                (1 - pi1) * b[["Component2:y1:x1"]])
  expect_equal(me$estimate[me$variable == "x1" & me$equation == "y1"],
               ex1, tolerance = 1e-7)
  expect_true(all(me$std.error[me$estimate != 0] > 0))
  # Posterior class probabilities held fixed
  mp <- marginal_effects(fit, conditioning = "posterior")
  expect_equal(mp$estimate[mp$variable == "z"], c(0, 0))
  post <- p8_posterior(fit)
  tau <- post[match(lcsur_example$id, rownames(post)), ]
  ex1p <- mean(tau[, 1] * b[["Component1:y1:x1"]] +
                 tau[, 2] * b[["Component2:y1:x1"]])
  expect_equal(mp$estimate[mp$variable == "x1" & mp$equation == "y1"],
               ex1p, tolerance = 1e-6)
  # Row effects
  rows <- marginal_effects(fit, variables = "z", average = FALSE)
  expect_named(rows, "z")
  expect_equal(unname(rows$z), unname(dz), tolerance = 1e-6)
  nd <- lcsur_example[1:10, ]
  expect_equal(marginal_effects(fit, "x1", newdata = nd)$estimate[1],
               mean(pi1[1:10] * b[["Component1:y1:x1"]] +
                      (1 - pi1[1:10]) * b[["Component2:y1:x1"]]),
               tolerance = 1e-7)
})

test_that("marginal effects respect transformations and check arguments", {
  fit <- lcsur(list(y1 = y1 ~ x1 + I(x1^2), y2 = y2 ~ x2), lcsur_example,
               classes = 1, group_var = "id")
  b <- coef(fit)
  me <- marginal_effects(fit, "x1")
  expect_equal(me$estimate[1], b[["Component1:y1:x1"]] +
                 2 * b[["Component1:y1:I(x1^2)"]] * mean(lcsur_example$x1),
               tolerance = 1e-7)
  expect_error(marginal_effects(fit, "id"), "variables")
  expect_error(marginal_effects(fit, "y1"), "variables")
  expect_error(marginal_effects(fit, eps = -1), "eps")
})
