test_that("update() refits with changed arguments and formulas", {
  fit <- p8_fit()
  f1 <- update(fit, n_starts = 1)
  expect_s3_class(f1, "fsur")
  expect_equal(f1$call$n_starts, 1)
  cl <- update(fit, covariance = "equal", evaluate = FALSE)
  expect_true(is.call(cl))
  expect_identical(cl$covariance, "equal")
  one <- lcsur(y1 ~ x1, lcsur_example, classes = 1)
  two <- update(one, . ~ . + x2)
  expect_identical(names(coef(two)), c("Component1:y1:(Intercept)",
                                       "Component1:y1:x1",
                                       "Component1:y1:x2",
                                       "Component1:Sigma:y1:y1"))
  fit$call <- NULL
  expect_error(update(fit), "stored call")
})

test_that("formula(), terms(), model.frame() and confint()", {
  fit <- p8_fit()
  expect_identical(formula(fit), list(y1 = y1 ~ x1, y2 = y2 ~ x2),
                   ignore_attr = TRUE)
  tt <- terms(fit)
  expect_named(tt, c("Component1", "Component2"))
  expect_s3_class(tt$Component1$y1, "terms")
  mf <- model.frame(fit)
  expect_equal(nrow(mf), 600L)
  ci <- confint(fit, level = 0.9)
  se <- sqrt(diag(vcov(fit)))
  expect_equal(unname(ci[, 2]), unname(coef(fit) + qnorm(0.95) * se))
  expect_identical(colnames(ci), c("5 %", "95 %"))
  cm <- confint(fit, block = "membership")
  expect_identical(rownames(cm), names(coef(fit, "membership")))
  expect_equal(nrow(confint(fit, parm = c("Component1:y1:x1"))), 1L)
  nk <- lcsur(p8_forms(), lcsur_example, classes = 1, keep_data = FALSE)
  expect_error(model.frame(nk), "keep_data")
})
