test_that("lcsur_control() validates `cores`", {
  expect_identical(lcsur_control()$cores, 1L)
  expect_identical(lcsur_control(cores = 2)$cores, 2L)
  expect_error(lcsur_control(cores = 0), "`cores`")
  expect_error(lcsur_control(cores = 1.5), "`cores`")
})

test_that("no pool is opened for one core or one task", {
  expect_null(.fsur_pool_open(1L, 10L))
  expect_null(.fsur_pool_open(4L, 1L))
  expect_identical(.fsur_lapply(1:3, function(i, a) i + a, a = 1),
                   list(2, 3, 4))
})

test_that("tasks on two workers give the sequential results", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 2L, "fewer than two cores")
  pool <- .fsur_pool_open(2L, 3L)
  on.exit(.fsur_pool_close(pool))
  # The workers have flexSUR's internal functions (the engine's tasks are
  # closures of the namespace)
  f <- function(i) .fsur_lse_rows(matrix(c(i, 0), 1L))
  environment(f) <- asNamespace("flexSUR")
  expect_identical(.fsur_lapply(1:3, f, pool = pool), lapply(1:3, f))
  expect_error(.fsur_lapply(1:2, function(i) stop("task ", i), pool = pool),
               "task")
})

test_that("search tasks do not carry the caller's frame to workers", {
  # Regression test: unforced `prob` and `starts` arguments of
  # .fsur_search_tasks() were promises holding the caller's frame, whose
  # settings held formulas in the user's environment (here chained to an
  # environment named like an attached package, which serialize() warns
  # about, as under devtools::test())
  fake <- new.env(parent = globalenv())
  attr(fake, "name") <- "package:fsurfake"
  user <- new.env(parent = fake)
  forms <- eval(quote(list(y1 ~ x1, y2 ~ x2)), user)
  prob <- make_prob(forms, sim_mix(60), K = 2)
  caller <- function(st, p0) {
    p <- p0
    s <- list(list(theta = NULL))
    .fsur_search_tasks(p, lcsur_control(), s)
  }
  tasks <- caller(list(formulas = forms), prob)
  expect_no_warning(serialize(tasks$screen, NULL))
  expect_no_warning(serialize(tasks$finish, NULL))
  expect_warning(serialize(forms, NULL), "may not be available")
})

test_that("the fit, start table and bootstrap do not depend on `cores`", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 2L, "fewer than two cores")
  d <- sim_mix(200)
  fit <- function(cores) {
    lcsur(mix_forms(), d, classes = 2, n_starts = 4, seed = 7,
          stderr = "boot", bootstraps = 4,
          control = lcsur_control(cores = cores, boot_starts = 2))
  }
  set.seed(42)
  before <- .Random.seed
  a <- fit(1L)
  b <- fit(2L)
  expect_identical(.Random.seed, before)
  expect_identical(coef(a), coef(b))
  expect_identical(a$loglik, b$loglik)
  expect_identical(a$model$starts, b$model$starts)
  expect_identical(vcov(a), vcov(b))
  expect_identical(a$model$boot$theta, b$model$boot$theta)
})
