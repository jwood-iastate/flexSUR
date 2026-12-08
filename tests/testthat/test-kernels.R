# Compiled kernels (src/kernels.cpp) against their R reference
# implementations (.fsur_sim_kernel_r(), .fsur_rpar_kernel_r()), which the
# option flexSUR.reference_r = TRUE selects: every output of .fsur_eval()
# that the kernels feed (log-likelihood, posteriors, the per-unit moments,
# draw weights, scores), with and without fixed draw weights.

krn_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

krn_configs <- function() {
  list(
    ana_full = list(K = 2, membership = ~ z,
                    rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
                    correlated = TRUE),
    ana_within = list(K = 2, rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
                      correlated = "within_equation",
                      class_rpar = list(Class1 = NULL)),
    ana_indep = list(K = 1, rpar_formula = list(y1 = ~ x1, y2 = ~ x2)),
    sim_mixed = list(K = 2, membership = ~ z, rpar_engine = "simulation",
                     rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2 + x3),
                     rpardists = c("y1:x1" = "t", "y2:x2" = "ln",
                                   "y2:x3" = "g")),
    sim_normal_full = list(K = 2, rpar_engine = "simulation",
                           rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                           correlated = TRUE),
    sim_uniform_shared = list(K = 2, rpar_engine = "simulation",
                              rpar_formula = list(y1 = ~ x1),
                              rpardists = "u", shared_rpar = TRUE),
    sim_lognormal = list(K = 1, rpar_engine = "simulation",
                         rpar_formula = list(y2 = ~ x2), rpardists = "ln"),
    # Gaussian copula (correlated non-normal terms), with heterogeneous
    # scales in the second
    sim_copula_full = list(K = 2, membership = ~ z, correlated = TRUE,
                           rpar_formula = list(y1 = ~ 1 + x1,
                                               y2 = ~ x2 + x3),
                           rpardists = c("y1:x1" = "t", "y2:x2" = "ln",
                                         "y2:x3" = "g")),
    sim_copula_within = list(K = 1, correlated = "within_equation",
                             rpar_formula = list(y1 = ~ x1, y2 = ~ x2 + x3),
                             rpardists = c("y2:x2" = "u", "y2:x3" = "g"),
                             het_var_formula = ~ z)
  )
}

krn_prob <- function(cfg, d, ...) {
  do.call(make_prob, c(list(krn_forms(), d, group_var = "id",
                            rpar_draws = 20), cfg, list(...)))
}

# A parameter vector with positive means for gamma terms; `gamma_mean`
# overrides them (a large mean with a small SD reaches the normal limit).
krn_theta <- function(prob, seed, gamma_mean = NULL) {
  th <- random_theta(prob, seed)
  rp <- prob$rp
  for (k in seq_len(prob$K)) {
    tk <- rp$terms[[k]]
    if (!length(tk$label)) next
    g <- which(unname(rp$dists[tk$label]) == "g")
    for (q in g) {
      nm <- grep(paste0(":", tk$equation[q], ":", tk$column[q], "$"),
                 prob$map$names, value = TRUE)
      blk <- prob$map$table$block[match(nm, prob$map$names)]
      reg <- nm[blk == "regression"]
      th[reg] <- if (is.null(gamma_mean)) abs(th[reg]) + 0.5 else gamma_mean
    }
  }
  th
}

# .fsur_eval() with the compiled kernels and with the R references.
krn_both <- function(th, prob, ...) {
  a <- withr::with_options(list(flexSUR.reference_r = FALSE),
                           .fsur_eval(th, prob, ...))
  b <- withr::with_options(list(flexSUR.reference_r = TRUE),
                           .fsur_eval(th, prob, ...))
  list(c = a, r = b)
}

krn_expect_same <- function(ab, prob, th, info) {
  a <- ab$c
  b <- ab$r
  expect_false(is.null(a), info = info)
  # The compiled and R versions add in different orders, and compilers
  # may fuse multiply-adds (gcc on Linux does), so they agree to about
  # 1e-9, not to the last digit.
  expect_equal(a$ll_i, b$ll_i, tolerance = 1e-8, info = info)
  expect_equal(a$tau, b$tau, tolerance = 1e-8, info = info)
  if (!is.null(a$Q)) expect_equal(a$Q, b$Q, tolerance = 1e-8, info = info)
  for (k in seq_len(prob$K)) {
    if (is.null(b$rp[[k]])) next
    for (el in c("corr", "bhat", "Vhat", "vhat", "Cinv", "m1", "m2", "Lsc",
                 "bext", "W")) {
      expect_equal(a$rp[[k]][[el]], b$rp[[k]][[el]], tolerance = 1e-8,
                   info = paste(info, "class", k, el))
    }
  }
  expect_equal(.fsur_scores(th, prob, a), .fsur_scores(th, prob, b),
               tolerance = 1e-8, info = paste(info, "scores"))
}

test_that("the compiled kernels equal their R references", {
  d <- sim_rpar(G = 30, seed = 41)
  d$x2 <- abs(d$x2)
  # One parameter vector per configuration on CRAN (where this is the only
  # check of the compiled code), two elsewhere
  ss <- if (identical(Sys.getenv("NOT_CRAN"), "true")) 1:2 else 1L
  for (nm in names(krn_configs())) {
    prob <- krn_prob(krn_configs()[[nm]], d)
    for (s in ss) {
      th <- krn_theta(prob, s)
      sim <- identical(prob$rp$engine, "simulation")
      ab <- krn_both(th, prob, deriv = TRUE, keep_w = sim)
      krn_expect_same(ab, prob, th, paste(nm, s))
      if (sim) {
        # Generalized EM: fixed draw weights and posteriors
        wfix <- list(w = lapply(ab$r$rp, function(m) m$W), tau = ab$r$tau)
        th2 <- th + 0.05
        krn_expect_same(krn_both(th2, prob, deriv = TRUE, wfix = wfix),
                        prob, th2, paste(nm, s, "wfix"))
      }
    }
  }
})

test_that("the kernels agree across unit blocks, weights and draw types", {
  # More than one block of 128 units in the compiled kernel, several in
  # the R reference (rpar_chunk), case weights and scrambled draws
  d <- sim_rpar(G = 300, seed = 42, T = 2)
  d$x2 <- abs(d$x2)
  d$wu <- (d$id %% 3) + 0.5
  prob <- krn_prob(krn_configs()$sim_mixed, d, weights = "wu",
                   control = lcsur_control(rpar_chunk = 500,
                                           draw_type = "halton_scrambled"))
  th <- krn_theta(prob, 3)
  krn_expect_same(krn_both(th, prob, deriv = TRUE, keep_w = TRUE), prob, th,
                  "blocks")
  prob <- krn_prob(krn_configs()$ana_full, d, weights = "wu")
  th <- krn_theta(prob, 4)
  krn_expect_same(krn_both(th, prob, deriv = TRUE), prob, th, "analytic G")
})

test_that("gamma terms in the normal limit agree", {
  d <- sim_rpar(G = 25, seed = 43)
  prob <- krn_prob(list(K = 1, rpar_engine = "simulation",
                        rpar_formula = list(y2 = ~ x2), rpardists = "g"),
                   d)
  th <- krn_theta(prob, 5, gamma_mean = 100)
  th[prob$map$table$block == "rpar"] <- 0.05  # shape 4e6 > 1e6
  krn_expect_same(krn_both(th, prob, deriv = TRUE, keep_w = TRUE), prob, th,
                  "gamma normal limit")
})

test_that("the analytic kernel matches its reference and fails alike", {
  withr::local_seed(44)
  Q <- 3
  G <- 7
  S <- matrix(rnorm(G * Q), G, Q)
  A <- t(vapply(seq_len(G), function(u) {
    X <- matrix(rnorm(Q * 4), 4, Q)
    as.vector(crossprod(X))
  }, numeric(Q * Q)))
  expect_equal(.fsur_rpar_kernel_c(A, S), .fsur_rpar_kernel_r(A, S),
               tolerance = 1e-12)
  # Only the upper triangle is read, as chol() does
  A2 <- A
  A2[, 2] <- A2[, 2] + 5  # element (2, 1), lower triangle
  expect_equal(.fsur_rpar_kernel_c(A2, S), .fsur_rpar_kernel_r(A, S),
               tolerance = 1e-12)
  bad <- A
  bad[3, 1] <- -10
  expect_error(.fsur_rpar_kernel_c(bad, S), "not positive")
  expect_error(.fsur_rpar_kernel_r(bad, S), "not positive")
})

test_that("fits are the same with the compiled kernels and the references", {
  skip_on_cran()
  d <- sim_rpar(G = 40, seed = 45)
  f <- krn_forms()
  fit <- function(ref, ...) withr::with_options(
    list(flexSUR.reference_r = ref),
    suppressWarnings(lcsur(f, d, group_var = "id", seed = 1, n_starts = 1,
                           ...)))
  args <- list(classes = 1, rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
               correlated = TRUE)
  a <- do.call(fit, c(list(TRUE), args))
  b <- do.call(fit, c(list(FALSE), args))
  expect_equal(b$loglik, a$loglik, tolerance = 1e-10)
  expect_equal(coef(b), coef(a), tolerance = 1e-6)
  expect_equal(vcov(b), vcov(a), tolerance = 1e-5)
  args <- c(args, list(rpar_engine = "simulation", rpar_draws = 25))
  a <- do.call(fit, c(list(TRUE), args))
  b <- do.call(fit, c(list(FALSE), args))
  expect_equal(b$loglik, a$loglik, tolerance = 1e-10)
  expect_equal(coef(b), coef(a), tolerance = 1e-6)
})

test_that("the kernels' exp() is accurate to a few units in the last place", {
  withr::local_seed(46)
  x <- c(seq(-700, 700, length.out = 20001), rnorm(5000, sd = 3),
         -1e-12, 1e-12, 0.5 * log(2), -0.5 * log(2))
  expect_lt(max(abs(.fsur_exp_c(x) / exp(x) - 1)),
            4 * .Machine$double.eps)
  # Limits, non-finite values and results near overflow or subnormal
  edge <- c(NaN, NA, Inf, -Inf, 710, -746, 0, 709.7, -740, -745)
  expect_equal(.fsur_exp_c(edge), exp(edge), tolerance = 1e-14)
})
