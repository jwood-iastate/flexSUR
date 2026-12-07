# Draws of the simulation engine (SPEC 5.10): Halton points, per-unit
# blocks and shifts, scrambling, seeds, and the quantile transforms of the
# random-parameter distributions (flexCountReg's halton_dists()
# parametrization).

test_that("primes and radical inverses are right", {
  expect_identical(.fsur_primes(10), c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L,
                                       23L, 29L))
  expect_equal(.fsur_radical_inverse(1:6, 2),
               c(1 / 2, 1 / 4, 3 / 4, 1 / 8, 5 / 8, 3 / 8))
  expect_equal(.fsur_radical_inverse(c(0, 1, 2, 3, 4), 3),
               c(0, 1 / 3, 2 / 3, 1 / 9, 4 / 9))
  # Digit permutations act digit by digit
  perms <- list(c(0L, 2L, 1L), c(0L, 1L, 2L))
  expect_equal(.fsur_radical_inverse(c(1, 2, 5), 3, perms),
               c(2 / 3, 1 / 3, 1 / 3 + 1 / 9))
})

test_that(".fsur_halton() equals randtoolbox::halton()", {
  skip_if_not_installed("randtoolbox")
  h <- randtoolbox::halton(200, 6)
  expect_equal(.fsur_halton(200, 6), h, tolerance = 1e-12,
               ignore_attr = TRUE)
  # A later start gives the later points
  expect_equal(.fsur_halton(20, 3, start = 101), h[101:120, 1:3],
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(dim(.fsur_halton(1, 4)), c(1L, 4L))
})

test_that("scrambled Halton points keep their stratification", {
  # Any digit permutation that keeps 0 maps the first b^2 points onto the
  # b^2 strata of width b^-2, one point per stratum
  perms <- .fsur_with_seed(3, lapply(.fsur_primes(3), function(b)
    lapply(1:6, function(j) c(0L, sample.int(b - 1L)))))
  h <- .fsur_halton(25, 3, start = 0, perms = perms)
  for (j in 1:3) {
    b <- .fsur_primes(3)[j]
    n <- b^2
    # (points can sit on a stratum's lower edge: floor with a tolerance)
    expect_equal(sort(floor(h[seq_len(n), j] * n + 1e-8)), 0:(n - 1),
                 info = paste(j))
  }
  # They differ from the plain points
  expect_false(isTRUE(all.equal(h[, 3], .fsur_halton(25, 3, start = 0)[, 3])))
})

test_that("each unit gets its own block of shifted Halton points", {
  G <- 4
  R <- 7
  J <- 3
  u <- .fsur_unit_uniforms(G, R, J, "halton_shifted", seed = 11)
  expect_length(u, J)
  expect_true(all(vapply(u, function(m) identical(dim(m), c(4L, 7L)),
                         logical(1))))
  expect_true(all(vapply(u, function(m) all(m > 0 & m < 1), logical(1))))
  h <- .fsur_halton(10 + G * R, J)
  shift <- .fsur_with_seed(11, matrix(stats::runif(G * J), G, J))
  for (j in seq_len(J)) {
    for (g in seq_len(G)) {
      pts <- h[10 + (g - 1) * R + seq_len(R), j]
      expect_equal(u[[j]][g, ], (pts + shift[g, j]) %% 1, tolerance = 1e-12,
                   info = paste(j, g))
    }
  }
})

test_that("draws are reproducible and leave the caller's RNG alone", {
  for (type in c("halton_shifted", "halton_scrambled", "pseudo")) {
    s0 <- withr::with_seed(1, {
      runif(1)
      .Random.seed
    })
    withr::with_seed(1, {
      runif(1)
      a <- .fsur_unit_uniforms(5, 6, 2, type, seed = 7)
      expect_identical(.Random.seed, s0, info = type)
    })
    b <- .fsur_unit_uniforms(5, 6, 2, type, seed = 7)
    cc <- .fsur_unit_uniforms(5, 6, 2, type, seed = 8)
    expect_identical(a, b, info = type)
    expect_false(isTRUE(all.equal(a, cc)), info = type)
    expect_true(all(unlist(a) > 0 & unlist(a) < 1), info = type)
  }
  # Pseudo-random draws are runif() from the seed
  p <- .fsur_unit_uniforms(3, 4, 2, "pseudo", seed = 5)
  r <- .fsur_with_seed(5, stats::runif(24))
  expect_equal(p[[2]], matrix(r[13:24], 3, 4))
  # Scrambled draws: plain Halton blocks with permuted digits
  sc <- .fsur_unit_uniforms(3, 4, 2, "halton_scrambled", seed = 5)
  expect_false(isTRUE(all.equal(sc[[2]],
                                matrix(.fsur_halton(12, 2, 11)[, 2], 3, 4,
                                       byrow = TRUE))))
})

test_that("standardized draws follow the distributions", {
  u <- c(0.01, 0.2, 0.5, 0.7, 0.99)
  expect_equal(.fsur_std_draws(u, "n"), stats::qnorm(u))
  expect_equal(.fsur_std_draws(u, "ln"), stats::qnorm(u))
  expect_equal(.fsur_std_draws(u, "u"), 2 * u - 1)
  expect_identical(.fsur_std_draws(u, "g"), u)
  # Triangular on [-1, 1]: its CDF at the draws gives back u
  tri_cdf <- function(x) ifelse(x <= 0, (x + 1)^2 / 2, 1 - (1 - x)^2 / 2)
  expect_equal(tri_cdf(.fsur_std_draws(u, "t")), u)
  expect_error(.fsur_std_draws(u, "beta"), "Unknown")
})

test_that("coefficient draws use flexCountReg's parametrizations", {
  # halton_dists(dist, mean, sdev, hdraw) of flexCountReg: normal
  # qnorm(u, mean, sdev); lognormal qlnorm(u, mean, sdev); triangular with
  # mode `mean` and half-width `sdev`; uniform mean + (2u - 1) sdev; gamma
  # with mean `mean` and SD `sdev`
  u <- c(0.03, 0.25, 0.5, 0.8, 0.97)
  mu <- 0.7
  s <- 0.4
  expect_equal(mu + s * .fsur_std_draws(u, "n"), stats::qnorm(u, mu, s))
  expect_equal(exp(mu + s * .fsur_std_draws(u, "ln")),
               stats::qlnorm(u, mu, s))
  expect_equal(mu + s * .fsur_std_draws(u, "u"), mu + (2 * u - 1) * s)
  tri_q <- function(p, m, h) {
    ifelse(p < 0.5, m - h + h * sqrt(2 * p), m + h - h * sqrt(2 * (1 - p)))
  }
  expect_equal(mu + s * .fsur_std_draws(u, "t"), tri_q(u, mu, s))
  g <- .fsur_gamma_draws(u, mu, s)
  expect_equal(g$c, stats::qgamma(u, shape = mu^2 / s^2, rate = mu / s^2))
  # The SD enters squared
  expect_equal(.fsur_gamma_draws(u, mu, -s)$c, g$c)
  # Near-degenerate gamma: the normal limit
  gl <- .fsur_gamma_draws(u, 5, 1e-6)
  expect_equal(gl$c, 5 + 1e-6 * stats::qnorm(u))
})

test_that("gamma draw derivatives match numDeriv", {
  skip_if_not_installed("numDeriv")
  u <- c(0.02, 0.3, 0.6, 0.95)
  for (p in list(c(0.7, 0.4), c(2, 3), c(1.5, -0.5))) {
    g <- .fsur_gamma_draws(u, p[1], p[2], deriv = TRUE)
    dmu <- numDeriv::jacobian(function(m)
      .fsur_gamma_draws(u, m, p[2])$c, p[1])
    ds <- numDeriv::jacobian(function(s)
      .fsur_gamma_draws(u, p[1], s)$c, p[2])
    expect_equal(g$dmu, as.vector(dmu), tolerance = 1e-6)
    expect_equal(g$ds, as.vector(ds), tolerance = 1e-6)
  }
})

test_that("problems share draws across classes (common random numbers)", {
  d <- sim_rpar(G = 20, seed = 1)
  p <- make_prob(list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3), d, K = 2,
                 group_var = "id",
                 rpar_formula = list(y1 = ~ 1, y2 = ~ x2),
                 class_rpar = list(Class2 = list(y1 = NULL)),
                 rpardists = c("y2:x2" = "u"), rpar_draws = 30)
  rp <- p$rp
  expect_identical(rp$engine, "simulation")
  expect_identical(names(rp$Zs), c("y1:(Intercept)", "y2:x2"))
  expect_identical(rp$jk, list(1:2, 2L))
  expect_identical(rp$signs, list(c(1, 1), 1))
  expect_identical(rp$R, 30L)
  expect_identical(rp$draw_type, "halton_shifted")
  expect_identical(dim(rp$Zs[[1]]), c(20L, 30L))
  # Uniform draws are standardized on [-1, 1]
  expect_true(all(abs(rp$Zs[[2]]) <= 1))
  # The draws come from the draw seed (1 without one) and the draw type
  U <- .fsur_unit_uniforms(20, 30, 2, "halton_shifted", 1L)
  expect_equal(rp$Zs[[1]], stats::qnorm(U[[1]]))
  expect_equal(rp$Zs[[2]], 2 * U[[2]] - 1)
  expect_false(rp$gem)
  p2 <- make_prob(list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3), d, K = 2,
                  group_var = "id", rpar_formula = list(y2 = ~ x2),
                  rpardists = "ln", rpar_draws = 10,
                  control = lcsur_control(draw_type = "pseudo"))
  expect_true(p2$rp$gem)
  expect_identical(p2$rp$draw_type, "pseudo")
})
