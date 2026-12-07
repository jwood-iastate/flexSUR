test_that("lcsur() and mixsur() give the same fit with their own labels", {
  d <- sim_sur(150)
  f1 <- lcsur(sur_forms(), d, classes = 1)
  f2 <- mixsur(sur_forms(), d, components = 1)
  expect_equal(coef(f1), coef(f2))
  expect_equal(vcov(f1), vcov(f2))
  expect_equal(logLik(f1), logLik(f2))
  expect_identical(f1$model$spec$labels, "Class 1")
  expect_identical(f2$model$spec$labels, "Component 1")
  expect_identical(f1$model$spec$vocabulary, "class")
  expect_identical(f2$model$spec$vocabulary, "component")
  expect_s3_class(f2, c("lcsur", "fsur"))
  expect_output(print(f1), "Latent class")
  expect_output(print(f2), "Finite mixture")
  # Parameter names always use Component<k>, with both vocabularies
  expect_true(all(startsWith(names(coef(f1)), "Component1:")))
})

test_that("parameter names follow the documented pattern", {
  d <- sim_sur(100)
  f <- lcsur(list(a = y1 ~ x1, b = y2 ~ x2), d, classes = 1)
  expect_identical(names(coef(f)), c(
    "Component1:a:(Intercept)", "Component1:a:x1",
    "Component1:b:(Intercept)", "Component1:b:x2",
    "Component1:Sigma:a:a", "Component1:Sigma:a:b", "Component1:Sigma:b:b"))
  expect_identical(names(f$model$theta)[5:7], c(
    "Component1:logL:a:a", "Component1:L:b:a", "Component1:logL:b:b"))
  fe <- lcsur(list(a = y1 ~ x1, b = y2 ~ x2), d, classes = 1,
              covariance = "equal")
  expect_identical(names(coef(fe, "covariance")), c(
    "Common:Sigma:a:a", "Common:Sigma:a:b", "Common:Sigma:b:b"))
  fd <- lcsur(list(a = y1 ~ x1, b = y2 ~ x2), d, classes = 1,
              covariance = "diagonal")
  expect_identical(names(coef(fd, "covariance")),
                   c("Component1:Sigma:a:a", "Component1:Sigma:b:b"))
  expect_identical(names(fd$model$theta)[5:6],
                   c("Component1:logSD:a", "Component1:logSD:b"))
  fde <- lcsur(list(a = y1 ~ x1, b = y2 ~ x2), d, classes = 1,
               covariance = "diagonal_equal")
  expect_identical(names(coef(fde, "covariance")),
                   c("Common:Sigma:a:a", "Common:Sigma:b:b"))
  # With one class, "equal" and "unrestricted" are the same model
  expect_equal(unname(coef(fe)), unname(coef(f)), tolerance = 1e-8)
  expect_equal(unname(coef(fde)), unname(coef(fd)), tolerance = 1e-8)
})

test_that("a bare formula fits one equation, labelled by its response", {
  d <- sim_sur(100)
  f <- lcsur(y1 ~ x1, d, classes = 1)
  expect_identical(f$model$spec$M, 1L)
  expect_identical(f$model$spec$eq_names, "y1")
  ols <- stats::lm(y1 ~ x1, d)
  expect_equal(unname(coef(f, "regression")), unname(coef(ols)),
               tolerance = 1e-8)
  expect_equal(unname(coef(f, "covariance")),
               mean(stats::residuals(ols)^2), tolerance = 1e-8)
  # Unnamed lists are labelled by the deparsed responses
  f2 <- lcsur(list(y1 ~ x1, I(2 * y3) ~ x2), d, classes = 1)
  expect_identical(f2$model$spec$eq_names, c("y1", "I(2 * y3)"))
})

test_that("invalid formulas and data give informative errors", {
  d <- sim_sur(50)
  expect_error(lcsur("y1 ~ x1", d, classes = 1), "two-sided formula")
  expect_error(lcsur(list(), d, classes = 1), "two-sided formula")
  expect_error(lcsur(list(y1 ~ x1, ~ x2), d, classes = 1),
               "Element 2 of `formula`")
  expect_error(lcsur(list(a = y1 ~ x1, a = y2 ~ x2), d, classes = 1),
               "unique")
  expect_error(lcsur(list(y1 ~ x1, y1 ~ x2), d, classes = 1), "unique")
  expect_error(lcsur(list(`a:b` = y1 ~ x1), d, classes = 1), "':' or '\\|'")
  expect_error(lcsur(y1 ~ x1, as.list(d), classes = 1), "data frame")
  expect_error(lcsur(y1 ~ nothere, d, classes = 1), "Could not evaluate")
})

test_that("invalid or unavailable arguments give informative errors", {
  d <- sim_sur(50)
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
  expect_error(lcsur(f, d, classes = 3, membership = list(Class1 = ~ x1)),
               "no formula for class(es) 2", fixed = TRUE)
  expect_error(lcsur(f, d, classes = 2,
                     membership = list(Class1 = ~ x1, Class2 = ~ x2)),
               "formula for the reference class")
  expect_error(lcsur(f, d, classes = 2, membership = list(a = ~ x1)),
               "named Class<k>")
  expect_error(lcsur(f, d, classes = 2, membership = list(Class3 = ~ x1)),
               "named Class<k>")
  expect_error(lcsur(f, d, classes = 2, membership = list(Class1 = "x")),
               "Element `Class1` of `membership`")
  expect_error(mixsur(f, d, components = 2,
                      mixing_formula = ~ x1 + offset(x2)), "offset")
  expect_error(lcsur(f, d, classes = 2, membership = ~ x1 + I(2 * x1)),
               "membership formula is rank deficient: I(2 * x1)",
               fixed = TRUE)
  expect_error(lcsur(f, d, classes = 2, reference = 3), "`reference`")
  expect_error(lcsur(f, d, classes = 2, reference = "a"), "`reference`")
  expect_error(lcsur(f, d, classes = 0), "`classes`")
  expect_error(mixsur(f, d, components = 1.5), "`components`")
  expect_error(lcsur(f, d, classes = 1, membership = "x"),
               "`membership` must be a one-sided formula")
  expect_error(mixsur(f, d, components = 1, mixing_formula = y1 ~ x1),
               "`mixing_formula` must be a one-sided formula")
  expect_error(lcsur(f, d, classes = 1,
                     membership = list(Class1 = ~ x1)),
               "need more than one class")
  expect_error(lcsur(f, d, classes = 1,
                     class_formula = list(Class1 = list(y1 = ~ x2))),
               "`class_formula` needs more than one class")
  expect_error(lcsur(f, d, classes = 1, shared = list(y1 = "x1")),
               "`shared` needs more than one class")
  expect_error(lcsur(f, d, classes = 1, restrictions = "a = 0"),
               "Could not read restriction")
  expect_error(lcsur(f, d, classes = 1, restrictions = 3),
               "`restrictions` must be")
  expect_error(lcsur(f, d, classes = 1, weights = rep(1, 3)),
               "one value per row of `data`")
  expect_error(lcsur(f, d, classes = 1, group_var = "nope"),
               "`group_var` column(s) not found", fixed = TRUE)
  expect_error(lcsur(f, d, classes = 1, rpar_formula = list(y1 = ~ x1),
                     rpardists = "beta"), "Unknown random-parameter")
  expect_error(lcsur(f, d, classes = 1, correlated = TRUE),
               "need `rpar_formula`")
  expect_error(lcsur(f, d, classes = 1, reference = 2), "`reference`")
  expect_error(lcsur(f, d, classes = 1, covariance = "full"),
               "`covariance` must be one of")
  expect_error(lcsur(f, d, classes = 1, rpar_engine = "exact"),
               "should be one of")
  expect_error(lcsur(f, d, classes = 1, stderr = "sandwich"),
               "should be one of")
  expect_error(lcsur(f, d, classes = 1, stderr = c("normal", "robust")),
               "`stderr` must be one of")
  expect_error(lcsur(f, d, classes = 1, stderr = "cluster"),
               "needs `cluster`")
  expect_error(lcsur(f, d, classes = 1, bootstraps = 1), "`bootstraps`")
  expect_error(lcsur(f, d, classes = 1, n_starts = 0), "`n_starts`")
  expect_error(lcsur(f, d, classes = 1, keep_data = NA), "`keep_data`")
  expect_error(lcsur(f, d, classes = 1, verbose = "yes"), "`verbose`")
  expect_error(lcsur(f, d, classes = 1, seed = 1.5), "`seed`")
  expect_error(mixsur(f, d, components = 1, classes = 1),
               "do not give `classes`")
  expect_error(mixsur(f, d, components = 1, wrong_arg = 1), "unused")
  expect_warning(lcsur(f, d, classes = 1, stderr = "robust",
                       cluster = ~ g), "ignored")
})

test_that("`cluster` alone selects clustering; 'clustered' is an alias", {
  d <- sim_sur(80)
  f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
  a <- lcsur(f, d, classes = 1, cluster = ~ g)
  b <- lcsur(f, d, classes = 1, stderr = "clustered", cluster = ~ g)
  expect_identical(a$vcov_type, "cluster")
  expect_identical(b$vcov_type, "cluster")
  expect_equal(vcov(a), vcov(b))
})

test_that("membership variables define the complete cases with one class", {
  d <- sim_sur(60)
  d$z <- d$x1
  d$z[1:5] <- NA
  f <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), d, classes = 1,
             membership = ~ z)
  expect_identical(nobs(f), 55L)
  expect_equal(unname(f$model$na.action), 1:5)
})
