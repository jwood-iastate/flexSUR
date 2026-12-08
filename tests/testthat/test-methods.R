test_that("coef() and vcov() return blocks with matching names", {
  d <- sim_sur(100)
  fit <- lcsur(sur_forms(), d, classes = 1)
  p <- length(coef(fit))
  expect_identical(p, 7L + 3L + 6L)
  reg <- coef(fit, block = "regression")
  cv <- coef(fit, block = "covariance")
  expect_length(reg, 10L)
  expect_length(cv, 6L)
  expect_length(coef(fit, block = "membership"), 0L)
  expect_identical(c(reg, cv), coef(fit))
  expect_identical(coef(fit, "cov"), cv)
  expect_identical(dimnames(vcov(fit, block = "covariance")),
                   list(names(cv), names(cv)))
  expect_identical(dim(vcov(fit, block = "regression")), c(10L, 10L))
  expect_error(coef(fit, block = "means"), "should be one of")
  # The covariance block holds Sigma on the natural scale
  S <- sigma(fit)[[1]]
  expect_equal(unname(cv[c("Component1:Sigma:y1:y1",
                           "Component1:Sigma:y1:y2",
                           "Component1:Sigma:y2:y3")]),
               c(S[1, 1], S[1, 2], S[2, 3]))
})

test_that("logLik(), nobs(), AIC() and BIC() are consistent", {
  d <- sim_sur(100)
  d$x1[1:4] <- NA
  fit <- lcsur(sur_forms(), d, classes = 1)
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_identical(attr(ll, "df"), 16L)
  expect_identical(attr(ll, "nobs"), 96L)
  expect_identical(nobs(fit), 96L)
  expect_equal(stats::AIC(fit), -2 * as.numeric(ll) + 2 * 16)
  expect_equal(stats::BIC(fit), -2 * as.numeric(ll) + log(96) * 16)
  expect_equal(fit$AIC, stats::AIC(fit))
  expect_equal(fit$BIC, stats::BIC(fit))
  expect_equal(fit$ICL, fit$BIC)
  expect_identical(fit$entropy, 0)
  expect_true(is.na(fit$relative_entropy))
  expect_identical(fit$class_sizes$modal, 96L)
  expect_true(fit$converged)
})

test_that("sigma() gives covariance and correlation matrices", {
  d <- sim_sur(150)
  fit <- lcsur(sur_forms(), d, classes = 1)
  S <- sigma(fit)
  expect_named(S, "Class 1")
  expect_identical(dimnames(S[[1]]), list(c("y1", "y2", "y3"),
                                          c("y1", "y2", "y3")))
  R <- sigma(fit, type = "correlation")
  expect_equal(unname(diag(R[[1]])), rep(1, 3))
  expect_equal(R[[1]], stats::cov2cor(S[[1]]))
  expect_named(sigma(mixsur(sur_forms(), d, components = 1)), "Component 1")
})

test_that("print() shows the model", {
  d <- sim_sur(80)
  fit <- lcsur(sur_forms(), d, classes = 1)
  out <- capture.output(print(fit))
  expect_true(any(grepl("1 class, 3 equations", out)))
  expect_true(any(grepl("Equation y2", out)))
  expect_true(any(grepl("Error covariance", out)))
  expect_true(any(grepl("Standard errors: hessian", out)))
  f1 <- lcsur(y1 ~ x1, d, classes = 1, stderr = "none")
  expect_output(print(f1), "1 class, 1 equation,")
  f1$converged <- FALSE
  expect_output(print(f1), "did not converge")
})

test_that("the fitted object has the documented structure", {
  d <- sim_sur(80)
  fit <- lcsur(sur_forms(), d, classes = 1, seed = 4)
  expect_s3_class(fit, c("lcsur", "fsur"), exact = TRUE)
  m <- fit$model
  expect_identical(names(m$theta), m$map$name)
  expect_identical(m$map$natural, names(coef(fit)))
  expect_true(all(c("name", "block", "component", "equation", "term",
                    "shared", "restricted") %in% names(m$map)))
  expect_identical(unique(m$map$block), c("regression", "covariance"))
  expect_identical(m$seed, 4L)
  expect_s3_class(m$control, "fsur_control")
  expect_identical(m$data, d)
  expect_null(lcsur(sur_forms(), d, classes = 1, keep_data = FALSE)$model$data)
  expect_identical(names(fit$formula), c("y1", "y2", "y3"))
  expect_identical(fit$model$spec$formulas[[1]]$y1, y1 ~ x1 + f,
                   ignore_attr = TRUE)
  expect_false(fit$model$numerical$eig_bound_active)
  expect_false(fit$model$numerical$eig_at_bound)
  expect_true(fit$model$numerical$information_pd)
})

test_that("verbose = TRUE reports progress through messages", {
  d <- sim_sur(60)
  msgs <- testthat::capture_messages(lcsur(y1 ~ x1, d, classes = 1,
                                           verbose = TRUE))
  expect_match(msgs, "ECM: [0-9]+ iterations", all = FALSE)
  expect_match(msgs, "Polished log-likelihood", all = FALSE)
})

test_that("an active eigenvalue bound is reported", {
  d <- sim_sur(100)
  expect_warning(
    fit <- lcsur(sur_forms(), d, classes = 1,
                 control = lcsur_control(eig_min_rel = 0.9,
                                         eig_max_rel = 1.1,
                                         polish_maxit = 0)),
    "eigenvalue bound of the error covariance is active")
  expect_true(fit$model$numerical$eig_bound_active)
  expect_true(any(fit$model$numerical$eig_at_bound))
})

test_that("mixture fits print and give their blocks", {
  d <- sim_mix(200)
  a <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1)
  b <- mixsur(mix_forms(), d, components = 2, n_starts = 3, seed = 1)
  expect_output(print(a), "2 classes, 2 equations")
  expect_output(print(a), "Class 2 (share", fixed = TRUE)
  expect_output(print(b), "2 components, 2 equations")
  expect_named(coef(a, "membership"), "Membership:Component1:(Intercept)")
  expect_length(sigma(a), 2L)
  expect_identical(nobs(a), 200L)
  expect_equal(sum(a$class_sizes$posterior_sum), 200)
  expect_equal(rowSums(a$model$posterior), rep(1, 200))
  V <- vcov(a, "membership")
  expect_identical(dim(V), c(1L, 1L))
  expect_true(all(is.finite(vcov(a))))
})

test_that("summary() gives full tables and prints every part", {
  skip_on_cran()
  d <- sim_moe(300)
  fit <- lcsur(mix_forms(), d, classes = 2, membership = ~ z, n_starts = 3,
               seed = 1)
  s <- summary(fit)
  expect_s3_class(s, "summary.fsur")
  cf <- s$coefficients
  expect_identical(cf$term, names(coef(fit)))
  expect_equal(cf$estimate, unname(coef(fit)))
  expect_equal(cf$std.error, unname(sqrt(diag(vcov(fit)))))
  reg <- cf$block != "covariance"
  expect_equal(cf$statistic[reg], cf$estimate[reg] / cf$std.error[reg])
  expect_equal(cf$p.value[reg], 2 * pnorm(-abs(cf$statistic[reg])))
  expect_true(all(is.na(cf$p.value[!reg])))
  expect_identical(s$starts[["n_starts"]], 3L)
  expect_identical(s$warnings, character(0))
  expect_named(s$fit, c("logLik", "df", "AIC", "BIC", "ICL", "entropy",
                        "relative_entropy", "nobs"))
  out <- capture.output(print(s))
  expect_true(any(grepl("== Class 1 (prior share", out, fixed = TRUE)))
  expect_true(any(grepl("Class membership (log-odds against Class 2)",
                        out, fixed = TRUE)))
  expect_true(any(grepl("Error correlation", out)))
  expect_true(any(grepl("Best log-likelihood reached by 3 of 3 starts",
                        out)))
  expect_identical(sum(grepl("Signif. codes", out)), 1L)
  m <- capture.output(print(summary(mixsur(mix_forms(), d, components = 2,
                                           n_starts = 2, seed = 1))))
  expect_true(any(grepl("Mixing proportions", m)))
  one <- capture.output(print(summary(lcsur(y1 ~ x1, d, classes = 1))))
  expect_false(any(grepl("Error correlation|membership|starts", one)))
})

test_that("summary() lists the warnings of a problematic fit", {
  d <- sim_moe(200)
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 2, seed = 1)
  # Flags of a problematic fit, set by hand
  fit$class_sizes$small <- c(FALSE, TRUE)
  fit$model$numerical$eig_at_bound <- c(TRUE, FALSE)
  fit$converged <- FALSE
  fit$model$numerical$information_pd <- FALSE
  fit$model$numerical$offending <- "Component1:y1:x1"
  fit$model$numerical$membership_ridge <- TRUE
  s <- summary(fit)
  w <- paste(s$warnings, collapse = " ")
  expect_match(w, "Small class")
  expect_match(w, "not positive definite.*Component1:y1:x1")
  expect_match(w, "eigenvalue bound")
  expect_match(w, "ridge")
  expect_match(w, "did not converge")
  out <- capture.output(print(s))
  expect_true(any(grepl("covariance at eigenvalue bound", out)))
  expect_true(any(grepl("^Warnings:", out)))
})
