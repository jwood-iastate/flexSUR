test_that("anova() gives chi-squared likelihood ratio tests", {
  f0 <- p8_fit()
  f1 <- lcsur(list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x2), lcsur_example,
              classes = 2, membership = ~ z, group_var = "id",
              n_starts = 1, seed = 1)
  a <- anova(f1, f0)
  expect_s3_class(a, "anova")
  expect_equal(a$df, c(16, 18))
  lr <- 2 * (f1$loglik - f0$loglik)
  expect_equal(a$LR[2], lr)
  expect_equal(a$p.value[2], pchisq(lr, 2, lower.tail = FALSE))
  expect_equal(a$AIC, c(AIC(f0), AIC(f1)))
  expect_error(anova(f0), "two")
  f3 <- lcsur(p8_forms(), lcsur_example, classes = 1, group_var = "id")
  expect_error(anova(f0, f3), "classes")
  f4 <- lcsur(p8_forms(), lcsur_example[1:300, ], classes = 2,
              membership = ~ z, group_var = "id", n_starts = 1, seed = 1)
  expect_error(anova(f0, f4), "data")
})

test_that("anova() uses the chi-bar-squared mixture for one random-term
          variance and flags several as conservative", {
  f0 <- lcsur(p8_forms(), lcsur_example, classes = 1, group_var = "id")
  f1 <- p8_fit_rp1()
  a <- anova(f0, f1)
  lr <- 2 * (f1$loglik - f0$loglik)
  expect_equal(a$p.value[2], 0.5 * pchisq(lr, 1, lower.tail = FALSE))
  expect_identical(a$reference[2], "50:50 chi2(0):chi2(1)")
  expect_length(attr(a, "heading"), 1L)
  skip_on_cran()
  a2 <- anova(p8_fit(), p8_fit_rp())
  lr2 <- 2 * (p8_fit_rp()$loglik - p8_fit()$loglik)
  expect_equal(a2$p.value[2], pchisq(lr2, 2, lower.tail = FALSE))
  expect_identical(a2$reference[2], "chi2, conservative")
  expect_match(attr(a2, "heading")[2], "conservative")
})

test_that("sur_test() matches a refit with diagonal covariances", {
  skip_on_cran()
  fit <- p8_fit()
  st <- sur_test(fit)
  expect_s3_class(st, "htest")
  fd <- lcsur(p8_forms(), lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", covariance = "diagonal", n_starts = 2,
              seed = 1)
  expect_equal(unname(st$estimate[2]), fd$loglik, tolerance = 1e-6)
  expect_equal(unname(st$statistic), 2 * (fit$loglik - fd$loglik),
               tolerance = 1e-5)
  expect_equal(unname(st$parameter), 2)
  expect_equal(st$p.value,
               pchisq(unname(st$statistic), 2, lower.tail = FALSE))
  fe <- lcsur(p8_forms(), lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", covariance = "equal", n_starts = 1,
              seed = 1)
  ste <- sur_test(fe)
  expect_equal(unname(ste$parameter), 1)
  expect_error(sur_test(fd), "diagonal")
})

test_that("select_classes() compares numbers of classes", {
  skip_on_cran()
  set.seed(9)
  before <- .Random.seed
  s <- select_classes(p8_forms(), lcsur_example, classes = 1:3,
                      membership = ~ z, group_var = "id", n_starts = 2,
                      seed = 4)
  expect_identical(.Random.seed, before)
  expect_s3_class(s, "fsur_select")
  expect_equal(s$table$classes, 1:3)
  expect_equal(s$table$BIC, vapply(s$fits, BIC, numeric(1)),
               ignore_attr = TRUE)
  expect_equal(s$best, s$table$classes[which.min(s$table$BIC)])
  expect_identical(s$seed, 4L)
  expect_output(print(s), "BIC")
  # The two-class fit equals a direct fit with the same seed
  f2 <- lcsur(p8_forms(), lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", n_starts = 2, seed = s$fits[[2]]$model$seed)
  expect_equal(coef(s$fits[[2]]), coef(f2))
})

test_that("bootstrap_lrtest() is reproducible and leaves the RNG alone", {
  skip_on_cran()
  f0 <- lcsur(p8_forms(), lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", n_starts = 1, seed = 1)
  f1 <- lcsur(list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x2), lcsur_example,
              classes = 2, membership = ~ z, group_var = "id",
              n_starts = 1, seed = 1)
  set.seed(1)
  before <- .Random.seed
  b <- bootstrap_lrtest(f0, f1, B = 5, seed = 2)
  expect_identical(.Random.seed, before)
  expect_s3_class(b, "htest")
  expect_length(b$boot, 5L)
  expect_true(all(b$boot >= -1e-6))
  expect_equal(unname(b$statistic), 2 * (f1$loglik - f0$loglik))
  expect_equal(b$p.value, (1 + sum(b$boot >= b$statistic - 1e-8)) / 6)
  expect_identical(bootstrap_lrtest(f0, f1, B = 5, seed = 2)$boot, b$boot)
  expect_error(bootstrap_lrtest(f1, f0, B = 5), "nested|parameters")
})
