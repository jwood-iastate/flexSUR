test_that("a problem rebuilt from the fit reproduces its log-likelihood", {
  fit <- p8_fit()
  np <- .fsur_new_problem(fit, NULL, weights = TRUE)
  expect_equal(.fsur_loglik(fit$model$theta, np$prob), fit$loglik,
               tolerance = 1e-10)
  d <- lcsur_example
  d$w <- (d$id %% 3) + 0.5
  fw <- lcsur(p8_forms(), d, classes = 2, membership = ~ z,
              group_var = "id", weights = "w", n_starts = 1, seed = 1)
  np <- .fsur_new_problem(fw, NULL, weights = TRUE)
  expect_equal(.fsur_loglik(fw$model$theta, np$prob), fw$loglik,
               tolerance = 1e-10)
})

test_that("prior and posterior predictions match hand computations", {
  fit <- p8_fit()
  h <- p8_coef_parts(fit)
  mix <- h$prior[, 1] * h$mu[[1]] + h$prior[, 2] * h$mu[[2]]
  expect_equal(unname(predict(fit)), unname(mix), tolerance = 1e-8)
  expect_equal(colnames(predict(fit)), c("y1", "y2"))
  cls <- predict(fit, type = "class")
  expect_equal(dim(cls), c(600L, 2L, 2L))
  expect_equal(unname(cls[, , 2]), unname(h$mu[[2]]), tolerance = 1e-8)
  expect_equal(unname(predict(fit, type = "membership")), h$prior,
               tolerance = 1e-8)
  post <- p8_posterior(fit)
  expect_equal(unname(class_probs(fit, conditioning = "posterior")),
               unname(post), tolerance = 1e-6)
  pr <- post[match(lcsur_example$id, rownames(post)), ]
  expect_equal(unname(predict(fit, conditioning = "posterior")),
               unname(pr[, 1] * h$mu[[1]] + pr[, 2] * h$mu[[2]]),
               tolerance = 1e-6)
  expect_equal(unname(class_probs(fit)),
               unname(h$prior[!duplicated(lcsur_example$id), ]),
               tolerance = 1e-8)
  expect_identical(component_probs(fit), class_probs(fit))
})

test_that("predictive variances and densities match hand computations", {
  fit <- p8_fit()
  h <- p8_coef_parts(fit)
  i <- c(1, 50, 333)
  V <- predict(fit, type = "variance")
  m <- predict(fit)
  for (r in i) {
    hand <- -tcrossprod(m[r, ])
    for (k in 1:2) {
      hand <- hand + h$prior[r, k] *
        (h$Sigma[[k]] + tcrossprod(h$mu[[k]][r, ]))
    }
    expect_equal(unname(V[[r]]), unname(hand), tolerance = 1e-8)
  }
  D <- predict(fit, type = "variance", diag_only = TRUE)
  expect_equal(unname(D[r, ]), unname(diag(V[[r]])))
  Y <- as.matrix(lcsur_example[, c("y1", "y2")])
  lf <- sapply(1:2, function(k) p8_ldmvn(Y, h$mu[[k]], h$Sigma[[k]]))
  dens <- log(rowSums(h$prior * exp(lf)))
  expect_equal(predict(fit, type = "density"), dens, tolerance = 1e-8)
  post <- p8_posterior(fit)
  pr <- post[match(lcsur_example$id, rownames(post)), ]
  expect_equal(predict(fit, type = "density", conditioning = "posterior"),
               unname(log(rowSums(pr * exp(lf)))), tolerance = 1e-6)
})

test_that("new data, missing rows and history are handled", {
  fit <- p8_fit()
  nd <- lcsur_example[1:6, ]
  nd$x1[2] <- NA
  p <- predict(fit, newdata = nd)
  expect_equal(nrow(p), 6L)
  expect_true(all(is.na(p[2, ])))
  expect_equal(p[-2, ], predict(fit)[c(1, 3:6), ], tolerance = 1e-12)
  # History: posterior of units 1-2 from their rows, used for rows
  # without responses
  new <- lcsur_example[1:6, c("id", "z", "x1", "x2")]
  hist <- lcsur_example[lcsur_example$id %in% 1:2, ]
  ph <- predict(fit, newdata = new, history = hist,
                conditioning = "posterior")
  expect_equal(ph, predict(fit, conditioning = "posterior")[1:6, ],
               tolerance = 1e-10)
  cp <- class_probs(fit, newdata = new, history = hist,
                    conditioning = "posterior")
  expect_equal(unname(cp), unname(class_probs(fit, conditioning =
                                                "posterior")[1:2, ]),
               tolerance = 1e-10)
  expect_error(predict(fit, newdata = new, conditioning = "posterior"),
               "respons")
})

test_that("delta-method standard errors match numDeriv", {
  skip_if_not_installed("numDeriv")
  fit <- p8_fit()
  nd <- lcsur_example[c(1, 7, 100), ]
  p <- predict(fit, nd, se.fit = TRUE)
  f <- function(th) {
    fit2 <- fit
    fit2$model$theta <- th
    as.vector(predict(fit2, nd))
  }
  J <- numDeriv::jacobian(f, fit$model$theta)
  se <- sqrt(rowSums((J %*% fit$model$vcov_theta) * J))
  expect_equal(as.vector(p$se.fit), se, tolerance = 1e-5)
  ci <- predict(fit, nd, interval = "confidence", level = 0.9)
  expect_named(ci, c("y1", "y2"))
  expect_equal(ci$y2$upr, p$fit[, 2] + qnorm(0.95) * p$se.fit[, 2])
  expect_error(predict(fit, type = "class", se.fit = TRUE), "se.fit")
  expect_error(predict(fit, level = 2), "level")
})

test_that("prediction intervals are reproducible and leave the RNG alone", {
  fit <- p8_fit()
  nd <- lcsur_example[1:3, ]
  set.seed(42)
  before <- .Random.seed
  a <- predict(fit, nd, interval = "prediction", nsim = 300, seed = 7)
  expect_identical(.Random.seed, before)
  b <- predict(fit, nd, interval = "prediction", nsim = 300, seed = 7)
  expect_identical(a, b)
  expect_identical(attr(a, "seed"), 7L)
  expect_true(all(a$y1$lwr < a$y1$fit & a$y1$fit < a$y1$upr))
  # Width against the predictive SD: about 2 * 1.96 SD
  sdv <- sqrt(predict(fit, nd, type = "variance", diag_only = TRUE))
  expect_true(all(abs((a$y1$upr - a$y1$lwr) / sdv[, 1] - 3.92) < 1.2))
  s <- attr(predict(fit, nd, interval = "prediction", nsim = 10), "seed")
  expect_true(is.numeric(s))
})

test_that("fitted values and residuals of every type", {
  fit <- p8_fit()
  h <- p8_coef_parts(fit)
  Y <- as.matrix(lcsur_example[, c("y1", "y2")])
  expect_equal(fitted(fit), predict(fit))
  expect_equal(unname(residuals(fit)), unname(Y - predict(fit)),
               tolerance = 1e-10)
  rc <- residuals(fit, type = "class")
  expect_equal(unname(rc[, , 1]), unname(Y - h$mu[[1]]), tolerance = 1e-8)
  md <- residuals(fit, type = "mahalanobis")
  # Weighted by the posterior class probabilities of the row's unit
  post <- p8_posterior(fit)
  tau <- post[match(lcsur_example$id, rownames(post)), ]
  hand <- tau[, 1] * rowSums((Y - h$mu[[1]]) %*%
                                   solve(h$Sigma[[1]]) * (Y - h$mu[[1]])) +
    tau[, 2] * rowSums((Y - h$mu[[2]]) %*% solve(h$Sigma[[2]]) *
                             (Y - h$mu[[2]]))
  expect_equal(md, unname(hand), tolerance = 1e-6)
  qr <- residuals(fit, type = "quantile")
  Fh <- h$prior[, 1] * pnorm((Y[, 2] - h$mu[[1]][, 2]) /
                               sqrt(h$Sigma[[1]][2, 2])) +
    h$prior[, 2] * pnorm((Y[, 2] - h$mu[[2]][, 2]) /
                           sqrt(h$Sigma[[2]][2, 2]))
  expect_equal(unname(qr[, 2]), qnorm(Fh), tolerance = 1e-8)
  # Under the model, quantile residuals are close to standard normal
  expect_lt(abs(mean(qr)), 0.15)
  expect_lt(abs(sd(qr) - 1), 0.15)
})

test_that("predictions need the data when it was not kept", {
  fit <- lcsur(p8_forms(), lcsur_example, classes = 1, keep_data = FALSE)
  expect_error(predict(fit), "keep_data")
  expect_equal(nrow(predict(fit, lcsur_example[1:3, ])), 3L)
})
