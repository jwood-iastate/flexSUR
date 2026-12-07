# Random parameters: argument validation, random terms, identification
# checks, parameter names and sign normalization (SPEC 3.6, 4.4).

rp_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

test_that("random-parameter arguments are validated", {
  d <- sim_rpar(G = 30, seed = 1)
  f <- rp_forms()
  fit_rp <- function(...) {
    lcsur(f, d, classes = 2, group_var = "id", n_starts = 1, ...)
  }
  expect_error(fit_rp(class_rpar = list(Class1 = NULL)),
               "need `rpar_formula`")
  expect_error(fit_rp(rpardists = "n"), "need `rpar_formula`")
  expect_error(fit_rp(shared_rpar = TRUE), "need `rpar_formula`")
  expect_error(fit_rp(rpar_formula = list(y1 = y1 ~ 1)),
               "one-sided formula")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ offset(x1))),
               "offset")
  expect_error(fit_rp(rpar_formula = list(y9 = ~ 1)), "named by equation")
  expect_error(fit_rp(rpar_formula = ~ 1), "named by")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ x2)),
               "must also be in the equation's formula")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 0)), "has no terms")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1),
                      class_rpar = list(Class5 = NULL)),
               "`class_rpar` must be a list named")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1),
                      class_rpar = list(Class1 = NULL, Class2 = NULL)),
               "no random terms in any")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1), correlated = "yes"),
               "`correlated` must be")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1), shared_rpar = NA),
               "`shared_rpar` must be TRUE or FALSE")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                      shared_rpar = TRUE,
                      class_rpar = list(Class2 = list(y2 = NULL))),
               "same random terms in every")
  expect_error(lcsur(f, d, classes = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ 1),
                     class_rpar = list(Class1 = NULL)),
               "needs more than one class")
  expect_error(lcsur(f, d, classes = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ 1), shared_rpar = TRUE),
               "needs more than one class")
  expect_error(mixsur(f, d, components = 1, group_var = "id",
                      rpar_formula = list(y1 = ~ 1), shared_rpar = TRUE),
               "needs more than one component")
  # Distributions
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1), rpardists = "beta"),
               "Unknown random-parameter distribution")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1), rpardists = c("n", "n")),
               "single code or a vector named")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1),
                      rpardists = c("y1:x1" = "n")),
               "names a term that is not random")
  # Correlated non-normal terms (Gaussian copula) need the simulation engine
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1 + x1), correlated = TRUE,
                      rpar_engine = "analytic",
                      rpardists = c("y1:x1" = "ln")),
               "needs normal random parameters")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1 + x1),
                      rpar_engine = "analytic",
                      rpardists = c("y1:x1" = "ln")),
               "needs normal random parameters")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1 + x1),
                      rpardists = c("y1:x2" = "t")), "not random")
  expect_error(fit_rp(rpar_formula = list(y1 = ~ 1),
                      rpar_engine = "exact"), "should be one of")
})

test_that("the engine follows the distributions and rpar_engine", {
  d <- sim_rpar(G = 20, seed = 2)
  eng <- function(...) {
    make_prob(rp_forms(), d, K = 2, group_var = "id", rpar_draws = 5,
              ...)$rp$engine
  }
  expect_identical(eng(rpar_formula = list(y1 = ~ 1)), "analytic")
  expect_identical(eng(rpar_formula = list(y1 = ~ 1),
                       rpar_engine = "analytic"), "analytic")
  expect_identical(eng(rpar_formula = list(y1 = ~ 1),
                       rpar_engine = "simulation"), "simulation")
  expect_identical(eng(rpar_formula = list(y1 = ~ 1 + x1),
                       rpardists = c("y1:x1" = "t")), "simulation")
  expect_identical(eng(rpar_formula = list(y1 = ~ 1 + x1), rpardists = "u"),
                   "simulation")
  # A distribution given once applies to every term
  p <- make_prob(rp_forms(), d, K = 2, group_var = "id", rpar_draws = 5,
                 rpar_formula = list(y1 = ~ 1 + x1), rpardists = "g")
  expect_identical(unname(p$rp$dists), c("g", "g"))
  expect_identical(p$rp$terms[[1]]$dist, c("g", "g"))
})

test_that("random terms follow the formulas, by class and equation", {
  d <- sim_rpar(G = 30, seed = 2)
  d$f <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  f <- list(y1 = y1 ~ x1 + f, y2 = y2 ~ x2 + x3)
  # An implicit intercept is not random; a factor gives all its columns
  prob <- make_prob(f, d, K = 2, group_var = "id",
                    rpar_formula = list(y1 = ~ x1 + f, y2 = ~ 1 + x2),
                    class_rpar = list(Class2 = list(y1 = NULL)))
  rp <- prob$rp
  expect_identical(rp$terms[[1]]$label,
                   c("y1:x1", "y1:fb", "y1:fc", "y2:(Intercept)", "y2:x2"))
  expect_identical(rp$terms[[2]]$label, c("y2:(Intercept)", "y2:x2"))
  expect_identical(rp$Q, c(5L, 2L))
  expect_identical(rp$terms[[1]]$term,
                   c("x1", "f", "f", "(Intercept)", "x2"))
  expect_identical(rp$dists, stats::setNames(rep("n", 5), c(
    "y1:x1", "y1:fb", "y1:fc", "y2:(Intercept)", "y2:x2")))
  # The regressors of the random terms, and their unit cross-products
  expect_equal(unname(rp$Xr[[1]][, 2]), as.numeric(d$f == "b"))
  expect_equal(unname(rp$Xr[[2]][, 1]), rep(1, nrow(d)))
  expect_equal(rp$Gu[[2]][, 1], as.numeric(table(d$id)))
  expect_equal(rp$Gu[[2]][, 4], as.vector(tapply(d$x2^2, d$id, sum)))
  # A distribution given by term covers a factor's columns
  prob2 <- make_prob(f, d, K = 1, group_var = "id",
                     rpar_formula = list(y1 = ~ f), rpardists = c(
                       "y1:f" = "n"))
  expect_identical(prob2$rp$terms[[1]]$dist, c("n", "n"))
  # A class without random terms
  prob3 <- make_prob(f, d, K = 2, group_var = "id",
                     rpar_formula = list(y1 = ~ 1),
                     class_rpar = list(Class1 = NULL))
  expect_identical(prob3$rp$Q, c(0L, 1L))
  expect_identical(prob3$map$names[prob3$map$table$block == "rpar"],
                   "Component2:SD:y1:(Intercept)")
  # class_rpar may also be given as a single formula for one equation
  prob4 <- make_prob(list(y1 = y1 ~ x1), d, K = 2, group_var = "id",
                     rpar_formula = ~ 1, class_rpar = list(Class2 = ~ x1))
  expect_identical(prob4$rp$terms[[2]]$label, "y1:x1")
})

test_that("identification is checked (SPEC 3.6)", {
  d <- sim_rpar(G = 40, seed = 3)
  f <- rp_forms()
  expect_error(make_prob(f, d, rpar_formula = list(y1 = ~ 1)),
               "random intercept needs panels")
  expect_warning(make_prob(f, d, rpar_formula = list(y1 = ~ x1)),
                 "heteroskedasticity")
  expect_warning(make_prob(f, d, rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                           correlated = TRUE),
                 "correlated across equations")
  # Uncorrelated across equations: the ordinary warning
  expect_warning(make_prob(f, d, rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                           correlated = "within_equation"),
                 "identification is weak")
  # Panels of mostly one row
  d1 <- d[!duplicated(d$id) | d$id <= 5, ]
  expect_warning(make_prob(f, d1, group_var = "id",
                           rpar_formula = list(y1 = ~ 1)),
                 "single row")
  expect_silent(make_prob(f, d, group_var = "id",
                          rpar_formula = list(y1 = ~ 1)))
})

test_that("random-parameter scales have the names of SPEC 4.4", {
  d <- sim_rpar(G = 30, seed = 4)
  f <- rp_forms()
  rf <- list(y1 = ~ 1 + x1, y2 = ~ x2)
  nm <- function(...) {
    p <- make_prob(f, d, K = 2, group_var = "id", rpar_formula = rf, ...)
    p$map$names[p$map$table$block == "rpar"]
  }
  lab <- c("y1:(Intercept)", "y1:x1", "y2:x2")
  expect_identical(nm(), paste0(rep(c("Component1", "Component2"),
                                    each = 3), ":SD:", lab))
  expect_identical(nm(correlated = "within_equation")[1:4], paste0(
    "Component1:Chol:", c("y1:(Intercept)|y1:(Intercept)",
                          "y1:x1|y1:(Intercept)", "y1:x1|y1:x1",
                          "y2:x2|y2:x2")))
  full <- nm(correlated = TRUE)
  expect_identical(full[1:6], paste0("Component1:Chol:", c(
    "y1:(Intercept)|y1:(Intercept)", "y1:x1|y1:(Intercept)",
    "y2:x2|y1:(Intercept)", "y1:x1|y1:x1", "y2:x2|y1:x1",
    "y2:x2|y2:x2")))
  expect_length(full, 12)
  expect_identical(nm(shared_rpar = TRUE), paste0("Shared:SD:", lab))
  expect_identical(nm(shared_rpar = TRUE, correlated = TRUE)[1],
                   "Shared:Chol:y1:(Intercept)|y1:(Intercept)")
  # The rpar block follows the covariance block in theta
  p <- make_prob(f, d, K = 2, group_var = "id", rpar_formula = rf,
                 membership = ~ z)
  b <- p$map$table$block
  expect_identical(b[(length(b) - 5):length(b)], rep("rpar", 6))
  expect_true(max(which(b == "covariance")) < min(which(b == "rpar")))
  expect_identical(p$map$table$natural[b == "rpar"],
                   p$map$names[b == "rpar"])
  # The map's per-class indices of the scales
  expect_identical(p$map$rp_Q, c(3L, 3L))
  ps <- make_prob(f, d, K = 2, group_var = "id", rpar_formula = rf,
                  shared_rpar = TRUE)
  expect_identical(ps$map$rp_idx[[1]], ps$map$rp_idx[[2]])
})

test_that("pack and unpack round-trip the random-parameter factors", {
  d <- sim_rpar(G = 30, seed = 5)
  for (cr in list(FALSE, "within_equation", TRUE)) {
    p <- make_prob(rp_forms(), d, K = 2, group_var = "id",
                   rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
                   correlated = cr)
    th <- random_theta(p, 6)
    u <- .fsur_unpack(th, p$map)
    expect_length(u$Lr, 2)
    expect_true(all(u$Lr[[1]][upper.tri(u$Lr[[1]])] == 0))
    if (isFALSE(cr)) expect_true(all(u$Lr[[2]][lower.tri(u$Lr[[2]])] == 0))
    if (identical(cr, "within_equation")) {
      expect_identical(u$Lr[[1]][3, 1:2], c(0, 0))
    }
    th2 <- .fsur_pack(u$beta, u$Sigma, p$map, u$gamma, u$Lr)
    expect_equal(th2, th, info = toString(cr))
  }
  # Without random parameters the factors are NULL
  p0 <- make_prob(rp_forms(), d, K = 2, group_var = "id")
  Lr0 <- .fsur_unpack(random_theta(p0), p0$map)$Lr
  expect_true(all(vapply(Lr0, is.null, logical(1))))
})

test_that("sign normalization keeps Omega and the log-likelihood", {
  d <- sim_rpar(G = 40, seed = 6)
  for (cr in list(FALSE, "within_equation", TRUE)) {
    for (sh in c(FALSE, TRUE)) {
      p <- make_prob(rp_forms(), d, K = 2, group_var = "id",
                     rpar_formula = list(y1 = ~ 1 + x1, y2 = ~ x2),
                     correlated = cr, shared_rpar = sh)
      th <- random_theta(p, 7)
      i <- p$map$rp_all
      th[i] <- -abs(th[i])
      thn <- .fsur_rpar_normalize(th, p$map)
      Lr <- .fsur_unpack(th, p$map)$Lr
      Ln <- .fsur_unpack(thn, p$map)$Lr
      info <- paste(toString(cr), sh)
      for (k in 1:2) {
        expect_true(all(diag(Ln[[k]]) >= 0), info = info)
        expect_equal(tcrossprod(Ln[[k]]), tcrossprod(Lr[[k]]), info = info)
      }
      expect_equal(.fsur_loglik(thn, p), .fsur_loglik(th, p), info = info)
      # Normalizing twice changes nothing (shared scales flipped once)
      expect_identical(.fsur_rpar_normalize(thn, p$map), thn, info = info)
      # Only the scales change
      expect_identical(thn[-i], th[-i], info = info)
    }
  }
  # Regression test: shared Cholesky scales were flipped once per class,
  # so with two classes a negative diagonal stayed negative
  p <- make_prob(rp_forms(), d, K = 2, group_var = "id",
                 rpar_formula = list(y1 = ~ 1 + x1), correlated = TRUE,
                 shared_rpar = TRUE)
  th <- random_theta(p, 8)
  th["Shared:Chol:y1:(Intercept)|y1:(Intercept)"] <- -0.5
  th["Shared:Chol:y1:x1|y1:(Intercept)"] <- 0.2
  thn <- .fsur_rpar_normalize(th, p$map)
  expect_equal(thn[["Shared:Chol:y1:(Intercept)|y1:(Intercept)"]], 0.5)
  expect_equal(thn[["Shared:Chol:y1:x1|y1:(Intercept)"]], -0.2)
})

test_that("fits with random parameters report and record them", {
  skip_on_cran()
  d <- sim_rpar(G = 60, seed = 7, K = 1)
  rf <- list(y1 = ~ 1, y2 = ~ x2)
  fit <- lcsur(rp_forms(), d, classes = 1, group_var = "id",
               rpar_formula = rf, correlated = TRUE)
  nm <- c("Component1:Chol:y1:(Intercept)|y1:(Intercept)",
          "Component1:Chol:y2:x2|y1:(Intercept)",
          "Component1:Chol:y2:x2|y2:x2")
  expect_identical(names(coef(fit, block = "rpar")), nm)
  expect_identical(tail(names(coef(fit)), 3), nm)
  expect_identical(colnames(vcov(fit, block = "rpar")), nm)
  expect_true(all(coef(fit)[nm[c(1, 3)]] > 0))
  r <- fit$model$rpar
  expect_identical(r$engine, "analytic")
  expect_identical(r$correlated, "full")
  expect_false(r$shared)
  L <- matrix(c(coef(fit)[nm[1:2]], 0, coef(fit)[nm[3]]), 2)
  expect_equal(unname(r$Omega$Component1), tcrossprod(L))
  expect_identical(rownames(r$Omega$Component1),
                   c("y1:(Intercept)", "y2:x2"))
  expect_identical(r$boundary$label, c("y1:(Intercept)", "y2:x2"))
  expect_equal(r$boundary$sd, sqrt(diag(tcrossprod(L))))
  expect_false(any(r$boundary$at_boundary))
  expect_identical(fit$model$spec$rpar_forms[[1]], list(
    y1 = rf$y1, y2 = rf$y2))
  # A partial start for the scales is an error
  expect_error(lcsur(rp_forms(), d, classes = 1, group_var = "id",
                     rpar_formula = rf, correlated = TRUE,
                     start = c(coef(fit, "regression"),
                               coef(fit, "rpar")[1])),
               "all of the random-parameter scales or none")
  # A full start reproduces the fit
  fit2 <- lcsur(rp_forms(), d, classes = 1, group_var = "id",
                rpar_formula = rf, correlated = TRUE, start = coef(fit))
  expect_equal(fit2$loglik, fit$loglik, tolerance = 1e-8)
  # Cross-sectional random slopes: a warning, and a fit
  expect_warning(f3 <- lcsur(rp_forms(), d, classes = 1,
                             rpar_formula = list(y2 = ~ x2)),
                 "heteroskedasticity")
  expect_s3_class(f3, "lcsur")
  expect_identical(names(coef(f3, block = "rpar")), "Component1:SD:y2:x2")
})
