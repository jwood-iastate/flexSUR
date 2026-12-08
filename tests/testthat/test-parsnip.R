skip_if_not_installed("parsnip")
skip_if_not_installed("hardhat")

p8_spec <- function() {
  lcsur_reg(classes = 2) |>
    parsnip::set_engine("flexSUR", group_var = "id", membership = ~ z,
                        n_starts = 2, seed = 1)
}

test_that("lcsur_reg() fits the same model as lcsur()", {
  skip_on_cran()
  pf <- parsnip::fit(p8_spec(), cbind(y1, y2) ~ x1 + x2,
                     data = lcsur_example)
  expect_s3_class(pf$fit, "fsur")
  direct <- lcsur(list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x1 + x2), lcsur_example,
                  classes = 2, membership = ~ z, group_var = "id",
                  n_starts = 2, seed = 1)
  expect_equal(coef(pf$fit), coef(direct))
  p <- predict(pf, new_data = lcsur_example[1:4, ])
  expect_named(p, c(".pred_y1", ".pred_y2"))
  expect_equal(unname(as.matrix(p)), unname(predict(direct)[1:4, ]))
  ci <- predict(pf, new_data = lcsur_example[1:4, ], type = "conf_int",
                level = 0.9)
  expect_named(ci, c(".pred_lower_y1", ".pred_upper_y1", ".pred_lower_y2",
                     ".pred_upper_y2"))
  ref <- predict(direct, lcsur_example[1:4, ], interval = "confidence",
                 level = 0.9)
  expect_equal(ci$.pred_upper_y2, ref$y2$upr)
  pi <- predict(pf, new_data = lcsur_example[1:4, ], type = "pred_int")
  expect_true(all(pi$.pred_lower_y1 < p$.pred_y1 &
                    p$.pred_y1 < pi$.pred_upper_y1))
  raw <- predict(pf, new_data = lcsur_example[1:4, ], type = "raw",
                 opts = list(type = "membership"))
  expect_equal(dim(raw), c(4L, 2L))
  a <- parsnip::augment(pf, new_data = lcsur_example[1:4, ])
  expect_true(all(c(".pred_y1", ".resid_y2", "x1") %in% names(a)))
  expect_equal(a$.resid_y1, lcsur_example$y1[1:4] - p$.pred_y1)
  expect_equal(nrow(predict(pf, new_data = lcsur_example[0, ])), 0L)
})

test_that("the dot leaves out columns with a role of their own", {
  pf <- parsnip::fit(p8_spec(), cbind(y1, y2) ~ ., data = lcsur_example)
  expect_identical(lapply(formula(pf$fit), function(f) deparse(f[[3]])),
                   list(y1 = "x1 + x2", y2 = "x1 + x2"))
  eqs <- .fsur_parsnip_equations(cbind(y1, y2) ~ log(.), lcsur_example,
                                 list(group_var = "id", membership = ~ z))
  expect_identical(deparse(eqs$y2[[3]]), "log((x1 + x2))")
  expect_error(.fsur_parsnip_equations(~ x1, lcsur_example, list()),
               "two-sided")
})

test_that("engine arguments: equations, predict_args, checks", {
  spec <- lcsur_reg(classes = 2) |>
    parsnip::set_engine("flexSUR", group_var = "id", membership = ~ z,
                        n_starts = 1, seed = 1,
                        equations = list(y1 = y1 ~ x1, y2 = y2 ~ x2),
                        predict_args = list(type = "membership"))
  pf <- parsnip::fit(spec, cbind(y1, y2) ~ x1 + x2, data = lcsur_example)
  expect_identical(lapply(formula(pf$fit), function(f) deparse(f[[3]])),
                   list(y1 = "x1", y2 = "x2"))
  bad <- lcsur_reg(classes = 2) |>
    parsnip::set_engine("flexSUR", nonsense = 1)
  expect_error(parsnip::fit(bad, cbind(y1, y2) ~ x1, data = lcsur_example),
               "nonsense")
  one <- lcsur_reg(classes = 1) |> parsnip::set_engine("flexSUR")
  p1 <- parsnip::fit(one, y1 ~ x1, data = lcsur_example)
  pr <- predict(p1, new_data = lcsur_example[1:3, ])
  expect_named(pr, ".pred")
  ci <- predict(p1, new_data = lcsur_example[1:3, ], type = "conf_int")
  expect_named(ci, c(".pred_lower", ".pred_upper"))
  sp2 <- stats::update(p8_spec(), classes = 3)
  expect_equal(rlang::eval_tidy(sp2$args$classes), 3)
  expect_output(print(p8_spec()), "lcsur")
})

test_that("case weights and update() of a parsnip fit", {
  d <- lcsur_example
  d$w <- hardhat::frequency_weights(rep(c(1L, 2L), each = 3, length.out =
                                          600))
  pf <- parsnip::fit(p8_spec(), cbind(y1, y2) ~ x1 + x2, data = d,
                     case_weights = d$w)
  direct <- lcsur(list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x1 + x2), d,
                  classes = 2, membership = ~ z, group_var = "id",
                  weights = as.numeric(d$w), n_starts = 2, seed = 1)
  expect_equal(coef(pf$fit), coef(direct))
  up <- stats::update(pf$fit, n_starts = 1)
  expect_s3_class(up, "fsur")
  expect_identical(up$parsnip$weights, pf$fit$parsnip$weights)
  expect_equal(up$model$weights, pf$fit$model$weights)
})

test_that("workflows with several outcomes", {
  skip_on_cran()
  skip_if_not_installed("workflows")
  wf <- workflows::workflow() |>
    workflows::add_variables(outcomes = c(y1, y2),
                             predictors = c(x1, x2, id, z)) |>
    workflows::add_model(p8_spec(), formula = cbind(y1, y2) ~ x1 + x2)
  wff <- parsnip::fit(wf, lcsur_example)
  direct <- lcsur(list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x1 + x2), lcsur_example,
                  classes = 2, membership = ~ z, group_var = "id",
                  n_starts = 2, seed = 1)
  expect_equal(coef(workflows::extract_fit_engine(wff)), coef(direct))
  p <- predict(wff, lcsur_example[1:3, ])
  expect_named(p, c(".pred_y1", ".pred_y2"))
  wf2 <- workflows::workflow() |>
    workflows::add_variables(outcomes = c(y1, y2),
                             predictors = c(x1, x2, id, z)) |>
    workflows::add_model(p8_spec())
  f2 <- workflows::extract_fit_engine(parsnip::fit(wf2, lcsur_example))
  expect_equal(coef(f2), coef(direct))
})
