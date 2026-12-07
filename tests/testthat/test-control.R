test_that("lcsur_control() has the documented defaults", {
  ct <- lcsur_control()
  expect_s3_class(ct, "fsur_control")
  expect_identical(ct$algorithm, "ecm")
  expect_identical(ct$em_maxit, 500L)
  expect_equal(ct$em_tol, 1e-8)
  expect_identical(ct$cm_inner, 1L)
  expect_identical(ct$short_em_iter, 25L)
  expect_identical(ct$n_polish, 3L)
  expect_identical(ct$polish_method, "BFGS")
  expect_identical(ct$hessian_method, "maxLik")
  expect_identical(ct$start_strategies,
                   c("residual_kmeans", "random_partition", "random_soft"))
  expect_equal(ct$eig_min_rel, 1e-6)
  expect_equal(ct$eig_max_rel, 1e6)
  expect_identical(ct$min_class_n, 5L)
  expect_equal(ct$small_class, 0.05)
  expect_identical(ct$order_by, "size")
  expect_identical(ct$boot_starts, 5L)
  expect_identical(ct$membership_maxit, 50L)
  expect_identical(ct$draw_type, "halton_shifted")
  expect_identical(ct$rpar_em_maxit, 25L)
  expect_equal(ct$rpar_sd_tol, 1e-6)
  expect_identical(ct$rpar_chunk, 10000000L)
  expect_identical(ct$cores, 1L)
})

test_that("lcsur_control() rejects invalid settings with informative errors", {
  expect_error(lcsur_control(algorithm = "em"), "should be one of")
  expect_error(lcsur_control(em_maxit = -1), "`em_maxit`")
  expect_error(lcsur_control(em_maxit = 2.5), "whole number")
  expect_error(lcsur_control(em_tol = 0), "`em_tol`")
  expect_error(lcsur_control(em_tol = 2), "below 1")
  expect_error(lcsur_control(cm_inner = 0), "`cm_inner`")
  expect_error(lcsur_control(polish_method = "LBFGS"), "`polish_method`")
  expect_error(lcsur_control(hessian_method = "exact"), "should be one of")
  expect_error(lcsur_control(start_strategies = "kmeans"),
               "`start_strategies`")
  expect_error(lcsur_control(eig_min_rel = 10, eig_max_rel = 1),
               "smaller than")
  expect_error(lcsur_control(small_class = 1), "`small_class`")
  expect_error(lcsur_control(order_by = "mean"), "should be one of")
  expect_error(lcsur_control(draw_type = "sobol"), "should be one of")
  expect_error(lcsur_control(rpar_sd_tol = -1), "`rpar_sd_tol`")
  expect_error(lcsur_control(n_polish = NA), "`n_polish`")
})

test_that("the control object prints", {
  expect_output(print(lcsur_control()), "flexSUR control settings")
  expect_output(print(lcsur_control()), "hessian_method")
})

test_that("`control` must come from lcsur_control()", {
  d <- sim_sur(60)
  expect_error(lcsur(y1 ~ x1, d, classes = 1, control = list(em_maxit = 5)),
               "lcsur_control")
})
