test_that("tidy() lists the coefficients with blocks, classes and tests", {
  fit <- p8_fit()
  td <- tidy(fit, conf.int = TRUE, conf.level = 0.9)
  expect_s3_class(td, "tbl_df")
  expect_identical(td$term, names(coef(fit)))
  expect_equal(td$estimate, unname(coef(fit)))
  expect_equal(td$std.error, unname(sqrt(diag(vcov(fit)))))
  expect_equal(td$statistic, td$estimate / td$std.error)
  expect_equal(td$conf.high, td$estimate + qnorm(0.95) * td$std.error)
  expect_equal(table(td$block)[c("regression", "membership", "covariance")],
               c(regression = 8L, membership = 2L, covariance = 6L),
               ignore_attr = TRUE)
  expect_true(all(is.na(td$equation[td$block == "membership"])))
  expect_identical(unique(td$class), c("Class 1", "Class 2"))
  fe <- lcsur(p8_forms(), lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", covariance = "equal", n_starts = 1,
              seed = 1)
  expect_true("Common" %in% tidy(fe)$class)
})

test_that("tidy() gives no test statistic for random-term scales", {
  td <- tidy(p8_fit_rp1())
  r <- td$block == "rpar"
  expect_equal(sum(r), 1L)
  expect_true(is.na(td$statistic[r]) && is.na(td$p.value[r]))
  expect_false(anyNA(td$statistic[!r]))
})

test_that("glance() summarizes the fit in one row", {
  fit <- p8_fit()
  g <- glance(fit)
  expect_equal(nrow(g), 1L)
  expect_equal(g$logLik, fit$loglik)
  expect_equal(g$BIC, BIC(fit))
  expect_equal(g$df, fit$df)
  expect_equal(g$nobs, 600L)
  expect_equal(g$n_units, 200L)
  expect_equal(g$classes, 2L)
  expect_equal(g$n_starts, 2L)
})

test_that("augment() adds fitted values, residuals and class columns", {
  fit <- p8_fit()
  a <- augment(fit)
  expect_equal(nrow(a), 600L)
  pp <- predict(fit, conditioning = "posterior")
  expect_equal(a$.fitted_y1, unname(pp[, 1]))
  expect_equal(a$.resid_y2, lcsur_example$y2 - unname(pp[, 2]))
  post <- class_probs(fit, conditioning = "posterior")
  expect_equal(a$.prob_Class1, unname(post[lcsur_example$id, 1]))
  expect_s3_class(a$.class, "factor")
  expect_identical(levels(a$.class), c("Class 1", "Class 2"))
  expect_identical(as.integer(a$.class),
                   unname(max.col(post, "first")[lcsur_example$id]))
  nd <- lcsur_example[1:4, c("id", "z", "x1", "x2")]
  nd$x1[3] <- NA
  an <- augment(fit, newdata = nd)
  expect_false(any(grepl("^\\.resid", names(an))))
  expect_true(is.na(an$.fitted_y1[3]))
  expect_equal(an$.fitted_y2[-3], unname(predict(fit)[c(1, 2, 4), 2]))
})
