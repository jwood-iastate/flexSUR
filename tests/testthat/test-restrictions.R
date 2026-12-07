# Shared coefficients, linear restrictions and class-specific equations
# (SPEC 3.4, 5.3, 5.6).

test_that("oracle 5: shared coefficients equal the explicit restrictions", {
  skip_on_cran()
  d <- sim_mix(300)
  a <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
             shared = list(y2 = "x3", y1 = "(Intercept)"))
  b <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
             restrictions = c("Class1:y2:x3 = Class2:y2:x3",
                              "Component1:y1:(Intercept) = Class2:y1:(Intercept)"))
  expect_equal(b$loglik, a$loglik, tolerance = 1e-8)
  expect_identical(a$df, b$df)
  expect_identical(a$df, 15L)
  ca <- coef(a)
  cb <- coef(b)
  expect_equal(unname(cb[c("Component1:y2:x3", "Component2:y2:x3")]),
               rep(unname(ca["Shared:y2:x3"]), 2), tolerance = 1e-6)
  se_a <- sqrt(diag(vcov(a)))
  se_b <- sqrt(diag(vcov(b)))
  expect_equal(unname(se_b[c("Component1:y2:x3", "Component2:y2:x3")]),
               rep(unname(se_a["Shared:y2:x3"]), 2), tolerance = 1e-4)
  common <- intersect(names(ca), names(cb))
  # b names classes in its restrictions, so its labels stay as estimated,
  # while a's exchangeable classes are ordered by size. Which labelling b's
  # best start reaches differs between platforms (Linux and macOS give the
  # other one), so compare up to relabelling.
  cb_swap <- stats::setNames(
    .fsur_natural(.fsur_permute(b$model$theta, b$model$pmap, 2:1),
                  b$model$pmap),
    names(cb)
  )
  gap <- function(x) max(abs(x[common] - ca[common]))
  expect_equal(if (gap(cb_swap) < gap(cb)) cb_swap[common] else cb[common],
               ca[common], tolerance = 1e-6)
  expect_true(all(a$model$natural_map$shared[grep("^Shared", names(ca))]))
  # A shared factor is one term with all its columns; three classes
  d3 <- sim_sur(400)
  f <- list(y1 = y1 ~ x1 + f, y2 = y2 ~ x2)
  s3 <- lcsur(f, d3, classes = 3, n_starts = 3, seed = 2,
              shared = list(y1 = "f"))
  expect_true(all(c("Shared:y1:fb", "Shared:y1:fc") %in% names(coef(s3))))
  r3 <- lcsur(f, d3, classes = 3, n_starts = 3, seed = 2,
              restrictions = c("Class1:y1:fb = Class2:y1:fb",
                               "Class1:y1:fb = Class3:y1:fb",
                               "Class1:y1:fc = Class2:y1:fc",
                               "Class1:y1:fc = Class3:y1:fc"))
  expect_equal(r3$loglik, s3$loglik, tolerance = 1e-6)
})

test_that("the restricted CM-step is the constrained maximum of Q", {
  d <- sim_mix(200)
  prob <- make_prob(mix_forms(), d, K = 2)
  st0 <- list(K = 2, reference = 2L, M = 2, eq_names = c("y1", "y2"),
              covariance = "unrestricted", symmetric = TRUE,
              shared = list(y1 = "x1"),
              restrictions = c("Class1:y2:x3 + 2 * Class2:y2:x2 = 1"))
  design <- list(X = prob$X, info = NULL, mem_cols = prob$map$mem_cols)
  map <- .fsur_map(st0, design)
  prob$map <- map
  tau <- .fsur_onehot(d$cl, 2) * 0.9 + 0.05
  V <- prob$w * tau
  caches <- lapply(1:2, function(k) .fsur_gls_cache(prob, k, V[, k]))
  Sigma <- list(matrix(c(1, 0.3, 0.3, 1), 2), matrix(c(0.6, -0.1, -0.1, 1), 2))
  beta <- .fsur_cm_beta(prob, caches, Sigma)
  # The solution satisfies the restriction and the sharing
  expect_equal(beta[[1]][[2]][["x3"]] + 2 * beta[[2]][[2]][["x2"]], 1)
  expect_equal(beta[[1]][[1]][["x1"]], beta[[2]][[1]][["x1"]])
  # Q as a function of the free coefficients, maximized by optim
  Q <- function(th) {
    t_full <- numeric(length(map$names))
    t_full[map$reg_theta] <- th
    b <- .fsur_unpack(t_full, map)$beta
    sum(vapply(1:2, function(k) {
      mu <- .fsur_means(b[[k]], prob$X[[k]], prob$offset[[k]], prob$n)
      E <- prob$Y - mu
      Si <- solve(Sigma[[k]])
      -0.5 * sum(V[, k] * rowSums((E %*% Si) * E))
    }, numeric(1)))
  }
  th_cm <- .fsur_theta_reg(unlist(lapply(beta, unlist)), map)
  op <- stats::optim(th_cm + 0.2, Q, method = "BFGS",
                     control = list(fnscale = -1, reltol = 1e-14,
                                    maxit = 5000))
  expect_equal(unname(th_cm), op$par, tolerance = 1e-5)
  expect_gte(Q(th_cm), op$value - 1e-8)
})

test_that("restrictions are parsed, validated and imposed", {
  g <- c("Component1:y1:(Intercept)", "Component1:y1:x1",
         "Component2:y1:x1", "Shared:y2:x2")
  r <- .fsur_restrictions(c("2 * Class1:y1:x1 - Component2:y1:x1 = 1",
                            "Shared:y2:x2 = 0.5 + Class1:y1:(Intercept)"),
                          g)
  expect_equal(unname(r$R), rbind(c(0, 2, -1, 0), c(-1, 0, 0, 1)))
  expect_equal(r$q, c(1, 0.5))
  m <- .fsur_restrictions(list(R = matrix(c(1, -1), 1, dimnames = list(
    NULL, c("Class2:y1:x1", "Component1:y1:x1"))), q = 0), g)
  expect_equal(unname(m$R), matrix(c(0, -1, 1, 0), 1))
  expect_error(.fsur_restrictions("Class9:y1:x1 = 0", g),
               "Could not read restriction")
  expect_error(.fsur_restrictions("Class1:y1:x1 * Class2:y1:x1 = 0", g),
               "not linear")
  expect_error(.fsur_restrictions("Class1:y1:x1 == 0", g), "single '='")
  expect_error(.fsur_restrictions("Class1:y1:x1", g), "single '='")
  expect_error(.fsur_restrictions("1 = 1", g), "involves no coefficient")
  expect_error(.fsur_restrictions(c("Class1:y1:x1 = 0", "Class1:y1:x1 = 1"),
                                  g), "inconsistent")
  expect_warning(r2 <- .fsur_restrictions(
    c("Class1:y1:x1 = 0", "2 * Class1:y1:x1 = 0"), g), "redundant")
  expect_identical(nrow(r2$R), 1L)
  expect_error(.fsur_restrictions(list(R = matrix(1, 1, 3)), g),
               "one column per regression coefficient")
  expect_error(.fsur_restrictions(list(R = diag(4), q = 1:4), g),
               "fix every regression coefficient")
  expect_error(.fsur_restrictions(list(R = matrix(1, 1, 4), q = 1:2), g),
               "one value per row")
  expect_error(.fsur_restrictions(list(R = matrix(1, 1, 1,
    dimnames = list(NULL, "nope"))), g), "Unknown coefficient")
  expect_error(.fsur_restrictions(list(R = matrix("a", 1, 4)), g),
               "numeric matrix")

  d <- sim_mix(250)
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
               restrictions = "Class2:y2:x3 = 0")
  expect_identical(coef(fit)[["Component2:y2:x3"]], 0)
  expect_equal(sqrt(vcov(fit)["Component2:y2:x3", "Component2:y2:x3"]), 0)
  expect_false("Component2:y2:x3" %in% names(fit$model$theta))
  expect_true(fit$model$natural_map$dependent[
    names(coef(fit)) == "Component2:y2:x3"])
  expect_false(fit$model$spec$symmetric)
  expect_identical(fit$df, 16L)
  # Restrictions only on shared coefficients keep the classes exchangeable
  sh <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
              shared = list(y2 = "x3"), restrictions = "Shared:y2:x3 = 0")
  expect_true(sh$model$spec$symmetric)
  expect_identical(coef(sh)[["Shared:y2:x3"]], 0)
  # estfun and bread give the delta-method sandwich with a singular J
  skip_if_not_installed("sandwich")
  fr <- lcsur(mix_forms(), d, classes = 2, n_starts = 3, seed = 1,
              restrictions = "Class1:y1:x1 = -Class2:y1:x1",
              stderr = "robust")
  expect_equal(sandwich::sandwich(fr), vcov(fr), tolerance = 1e-8)
})

test_that("shared, restricted and class-specific gradients match numDeriv", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- sim_moe(150)
  specs <- list(
    list(shared = list(y1 = "x1", y2 = c("(Intercept)", "x3"))),
    list(restrictions = c("Class1:y1:x1 + Class2:y2:x2 = 1",
                          "Class3:y2:x3 = 2 * Class1:y2:x3")),
    list(class_formula = list(Class2 = list(y2 = ~ x2 + u),
                              Class3 = list(y1 = ~ 1)),
         shared = list(y2 = "x2")))
  for (s in specs) {
    for (cv in c("unrestricted", "diagonal")) {
      a <- list(entry = "lcsur", formula = mix_forms(), data = d,
                classes = 3, membership = ~ z, covariance = cv,
                class_formula = s$class_formula, shared = s$shared,
                restrictions = s$restrictions, rpar_engine = "auto",
                rpar_draws = 500, correlated = FALSE, shared_rpar = FALSE,
                n_starts = 1, stderr_missing = TRUE, bootstraps = 200,
                control = lcsur_control(), keep_data = TRUE,
                verbose = FALSE)
      st <- .fsur_settings(a)
      design <- .fsur_design(st, d)
      map <- .fsur_map(st, design)
      prob <- .fsur_problem(st, design, map)
      prob$eig_lo <- 1e-10
      prob$eig_hi <- 1e10
      th <- random_theta(prob, 21)
      gn <- numDeriv::grad(function(t) .fsur_loglik(t, prob), th)
      expect_equal(unname(.fsur_gradient(th, prob)), gn, tolerance = 1e-5)
      # natural <-> theta round trip through pack and unpack
      p <- .fsur_unpack(th, map)
      expect_equal(.fsur_pack(p$beta, p$Sigma, map, p$gamma), th,
                   tolerance = 1e-10)
      J <- numDeriv::jacobian(function(t) .fsur_natural(t, map), th)
      expect_equal(unname(.fsur_natural_jacobian(th, map)), J,
                   tolerance = 1e-7)
    }
  }
})

test_that("class-specific equations are validated and fitted", {
  skip_on_cran()
  d <- sim_mix(300)
  f <- mix_forms()
  expect_error(lcsur(f, d, classes = 2, class_formula = list(y2 = ~ x2)),
               "named Class<k>")
  expect_error(lcsur(f, d, classes = 2,
                     class_formula = list(Class2 = ~ x2)),
               "list of one-sided formulas named by equation")
  expect_error(lcsur(f, d, classes = 2,
                     class_formula = list(Class2 = list(y9 = ~ x2))),
               "named by equation")
  expect_error(lcsur(f, d, classes = 2,
                     class_formula = list(Class2 = list(y2 = "x"))),
               "`class_formula\\$Class2\\$y2` must be a one-sided formula")
  expect_error(lcsur(f, d, classes = 2, shared = list(y2 = "nope")),
               "no term `nope`")
  expect_error(lcsur(f, d, classes = 2, shared = list(y9 = "x1")),
               "`shared` must be a list named by equation")
  fit <- lcsur(f, d, classes = 2, n_starts = 4, seed = 1,
               class_formula = list(Class2 = list(y2 = ~ x2)))
  expect_false(fit$model$spec$symmetric)
  expect_identical(fit$model$numerical$label_permutation, 1:2)
  expect_false("Component2:y2:x3" %in% names(coef(fit)))
  expect_true("Component1:y2:x3" %in% names(coef(fit)))
  expect_lt(fit$model$numerical$max_gradient, 1e-4)
  st <- fit$model$starts
  part <- st$strategy %in% c("residual_kmeans", "random_partition")
  expect_true(all(st$permutation[part] %in% c("1,2", "2,1")))
  expect_true(all(is.na(st$permutation[!part])))
  # The summary lists the shared and class-specific terms
  sh <- lcsur(f, d, classes = 2, n_starts = 3, seed = 1,
              shared = list(y2 = "x3"))
  out <- capture.output(print(summary(sh)))
  expect_identical(sum(grepl("^x3 \\(shared\\)", out)), 2L)
  # A shared term warns when only one class has it
  expect_warning(lcsur(f, d, classes = 2, n_starts = 2, seed = 1,
                       class_formula = list(Class2 = list(y2 = ~ x2)),
                       shared = list(y2 = "x3")), "only one class")
})

test_that("partition starts of asymmetric models try label permutations", {
  d <- sim_mix(300)
  st <- .fsur_settings(list(
    entry = "lcsur", formula = mix_forms(), data = d, classes = 2,
    membership = ~ 1, class_formula = list(Class2 = list(y2 = ~ x2)),
    covariance = "unrestricted", rpar_engine = "auto", rpar_draws = 500,
    correlated = FALSE, shared_rpar = FALSE, n_starts = 1,
    stderr_missing = TRUE, bootstraps = 200, control = lcsur_control(),
    keep_data = TRUE, verbose = FALSE))
  design <- .fsur_design(st, d)
  prob <- .fsur_problem(st, design, .fsur_map(st, design))
  base <- .fsur_baseline(prob, lcsur_control())
  prob$eig_lo <- base$eig_lo
  prob$eig_hi <- base$eig_hi
  tau <- .fsur_onehot(d$cl, 2)
  bp <- .fsur_best_permutation(prob, tau, base, 1L)
  ll <- vapply(list(1:2, 2:1), function(p)
    .fsur_loglik(.fsur_theta_from_tau(prob, tau[, p], base), prob),
    numeric(1))
  expect_equal(bp$ll, max(ll))
  expect_identical(bp$perm, list(1:2, 2:1)[[which.max(ll)]])
  # More than four classes: 24 permutations drawn from the seed
  P5 <- .fsur_with_seed(3L, rbind(1:5, t(replicate(23, sample.int(5)))))
  expect_identical(dim(P5), c(24L, 5L))
})

test_that("the weighted rank check names aliased terms", {
  d <- sim_mix(200)
  d$x4 <- ifelse(d$cl == 2, d$x1, rnorm(200))
  f <- list(y1 = y1 ~ x1 + x4, y2 = y2 ~ x2 + x3)
  prob <- make_prob(f, d, K = 2)
  tau <- .fsur_onehot(d$cl, 2)
  expect_identical(.fsur_weighted_rank(prob, tau, c("Class 1", "Class 2")),
                   "Class 2, equation y1: x4")
  expect_identical(.fsur_weighted_rank(prob, tau * 0 + 0.5,
                                       c("Class 1", "Class 2")),
                   character(0))
  fit <- lcsur(mix_forms(), d, classes = 2, n_starts = 2, seed = 1)
  fit$model$numerical$rank_deficient <- "Class 2, equation y1: x4"
  expect_match(paste(summary(fit)$warnings, collapse = " "),
               "Rank-deficient.*Class 2, equation y1: x4")
})

test_that("permute_start tries a user partition under label permutations", {
  skip_on_cran()
  d <- sim_mix(300)
  cf <- list(Class2 = list(y2 = ~ x2))
  wrong <- 3L - d$cl
  f0 <- lcsur(mix_forms(), d, classes = 2, class_formula = cf,
              start = wrong, n_starts = 1, seed = 1)
  f1 <- lcsur(mix_forms(), d, classes = 2, class_formula = cf,
              start = wrong, n_starts = 1, seed = 1,
              control = lcsur_control(permute_start = TRUE))
  s0 <- f0$model$starts
  s1 <- f1$model$starts
  expect_true(is.na(s0$permutation[1]))
  expect_true(s1$permutation[1] %in% c("1,2", "2,1"))
  expect_gte(s1$loglik_screen[1], s0$loglik_screen[1] - 1e-8)
  # Both labelings are tried: the result is that of the best one
  f2 <- lcsur(mix_forms(), d, classes = 2, class_formula = cf,
              start = d$cl, n_starts = 1, seed = 1,
              control = lcsur_control(permute_start = TRUE))
  expect_equal(f2$loglik, f1$loglik, tolerance = 1e-8)
  # Symmetric specifications are not permuted
  f3 <- lcsur(mix_forms(), d, classes = 2, start = wrong, n_starts = 1,
              seed = 1, control = lcsur_control(permute_start = TRUE))
  expect_true(is.na(f3$model$starts$permutation[1]))
  expect_error(lcsur_control(permute_start = NA), "TRUE or FALSE")
})
