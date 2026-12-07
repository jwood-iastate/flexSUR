test_that("each equation gets its own design, with factors and interactions", {
  d <- sim_sur(120)
  f <- lcsur(list(y1 = y1 ~ x1 * f, y2 = y2 ~ poly(x2, 2) + I(x3^2)), d,
             classes = 1)
  info <- f$model$design_info[[1]]
  expect_identical(info[[1]]$columns,
                   colnames(stats::model.matrix(~ x1 * f, d)))
  expect_identical(info[[2]]$columns,
                   colnames(stats::model.matrix(~ poly(x2, 2) + I(x3^2),
                                                d)))
  expect_identical(info[[1]]$xlevels, list(f = c("a", "b", "c")))
  expect_identical(names(info[[1]]$contrasts), "f")
  expect_identical(names(f$model$beta$Component1[[1]]), info[[1]]$columns)
})

test_that("`.` excludes the responses of the other equations", {
  d <- sim_sur(80)[, c("x1", "x2", "y1", "y2")]
  f <- lcsur(list(y1 = y1 ~ ., y2 = y2 ~ x2), d, classes = 1)
  expect_identical(f$model$design_info[[1]][[1]]$columns,
                   c("(Intercept)", "x1", "x2"))
  expect_false(any(grepl("y2", names(coef(f, "regression"))[1:3])))
})

test_that("offsets enter as known additive terms", {
  d <- sim_sur(100)
  a <- lcsur(list(y1 = y1 ~ x1 + offset(0.5 * x2), y2 = y2 ~ x2), d,
             classes = 1)
  d2 <- d
  d2$y1o <- d$y1 - 0.5 * d$x2
  b <- lcsur(list(y1 = y1o ~ x1, y2 = y2 ~ x2), d2, classes = 1)
  expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-8)
  expect_equal(logLik(a), logLik(b), ignore_attr = TRUE, tolerance = 1e-8)
})

test_that("missing values are removed listwise over every variable", {
  d <- sim_sur(100)
  d$x1[c(3, 7)] <- NA
  d$y2[10] <- NA
  d$x3[c(7, 20)] <- NA
  f <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3), d, classes = 1)
  expect_identical(nobs(f), 96L)
  expect_s3_class(f$model$na.action, "omit")
  expect_equal(sort(unname(f$model$na.action)), c(3L, 7L, 10L, 20L))
  expect_identical(f$model$rows, setdiff(1:100, c(3L, 7L, 10L, 20L)))
  g <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3), d[f$model$rows, ],
             classes = 1)
  expect_equal(coef(f), coef(g))
  # Transformations that give NA count as missing
  d$x3[5] <- -1
  expect_warning(h <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ log(x3)), d,
                            classes = 1),
                 "NaN")
  expect_true(5L %in% h$model$na.action)
})

test_that("design problems give informative errors", {
  d <- sim_sur(60)
  d$x1b <- 2 * d$x1
  expect_error(lcsur(list(y1 = y1 ~ x1 + x1b, y2 = y2 ~ x2), d,
                     classes = 1),
               "equation `y1` is rank deficient: x1b is a linear")
  d$fy <- factor(rep(c("u", "v"), 30))
  expect_error(lcsur(list(y1 = fy ~ x1), d, classes = 1),
               "must be a numeric vector")
  expect_error(lcsur(list(y1 = y1 ~ 0), d, classes = 1), "no regressors")
  d$y1[] <- NA
  expect_error(lcsur(list(y1 = y1 ~ x1), d, classes = 1),
               "No row of `data`")
  small <- sim_sur(3)
  expect_error(lcsur(list(y1 = y1 ~ x1 + x2 + x3), small, classes = 1),
               "only 3 complete rows")
  d2 <- sim_sur(20)
  d2$y1 <- 1 + d2$x1
  d2$y2 <- 2 - d2$x2
  expect_error(lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2, y3 = y3 ~ x1), d2,
                     classes = 1),
               "equation.s. `y1`, `y2` have zero variance")
})

test_that("designs rebuilt from new data match the training designs", {
  d <- sim_sur(90)
  f <- lcsur(list(y1 = y1 ~ x1 * f + offset(x3),
                  y2 = y2 ~ poly(x2, 2)), d, classes = 1)
  nd <- .fsur_design_newdata(f$model$design_info, d, f$model$spec$eq_names,
                             responses = TRUE)
  prob <- make_prob(list(y1 = y1 ~ x1 * f + offset(x3),
                         y2 = y2 ~ poly(x2, 2)), d)
  expect_equal(nd$X, prob$X, ignore_attr = TRUE)
  expect_equal(nd$offset, prob$offset)
  expect_equal(nd$Y, prob$Y)
  # poly() keeps the training basis on a subset of rows
  nd2 <- .fsur_design_newdata(f$model$design_info, d[1:5, ],
                              f$model$spec$eq_names)
  expect_equal(unname(nd2$X[[1]][[2]]), unname(prob$X[[1]][[2]][1:5, ]),
               ignore_attr = TRUE)
  # Unseen factor levels give an informative error
  bad <- d[1:3, ]
  bad$f <- factor(c("a", "b", "z"))
  expect_error(.fsur_design_newdata(f$model$design_info, bad,
                                    f$model$spec$eq_names),
               "Factor levels must be among those seen in the fit")
  expect_error(.fsur_design_newdata(f$model$design_info, as.list(d),
                                    f$model$spec$eq_names), "data frame")
})
