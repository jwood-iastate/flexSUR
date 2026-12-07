# Shared test helpers: a small SUR data generator and the internal training
# problem of a one-class model.

sim_sur <- function(n = 300, seed = 1, rho = 0.6) {
  withr::with_seed(seed, {
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = runif(n),
                    f = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
                    g = sample(1:15, n, replace = TRUE),
                    h = sample(1:6, n, replace = TRUE))
    e1 <- rnorm(n)
    e2 <- rho * e1 + sqrt(1 - rho^2) * rnorm(n)
    e3 <- rnorm(n)
    d$y1 <- 1 + 0.5 * d$x1 + 0.3 * (d$f == "b") + e1
    d$y2 <- -1 + 0.3 * d$x2 - 0.7 * d$x3 + 0.5 * e2
    d$y3 <- 2 + 0.2 * d$x1 - 0.4 * d$x2 + 0.8 * e3 + 0.3 * e1
    d
  })
}

sur_forms <- function() {
  list(y1 = y1 ~ x1 + f, y2 = y2 ~ x2 + x3, y3 = y3 ~ x1 + x2)
}

# The training problem of a one-class model, built from the internal
# pieces of the engine.
make_prob <- function(formula, data, covariance = "unrestricted", K = 1,
                      membership = ~ 1, reference = NULL, weights = NULL,
                      group_var = NULL, weight_type = "frequency",
                      shared = NULL, ...) {
  a <- list(entry = "lcsur", formula = formula, data = data, classes = K,
            membership = membership, reference = reference,
            weights = weights, group_var = group_var,
            weight_type = weight_type, shared = shared,
            covariance = covariance,
            rpar_engine = "auto", rpar_draws = 500, correlated = FALSE,
            shared_rpar = FALSE, n_starts = 1, stderr = NULL,
            stderr_missing = TRUE, bootstraps = 200,
            control = lcsur_control(), keep_data = TRUE, verbose = FALSE)
  # Other arguments of lcsur() (random parameters, class_formula, ...)
  extra <- list(...)
  a[names(extra)] <- extra
  st <- .fsur_settings(a)
  design <- .fsur_design(st, data)
  map <- .fsur_map(st, design)
  prob <- .fsur_problem(st, design, map)
  prob$eig_lo <- 1e-10
  prob$eig_hi <- 1e10
  prob
}

# A random parameter vector for a problem.
random_theta <- function(prob, seed = 1) {
  withr::with_seed(seed, {
    th <- stats::rnorm(length(prob$map$names), sd = 0.4)
  })
  names(th) <- prob$map$names
  th
}

cov_types <- c("unrestricted", "equal", "diagonal", "diagonal_equal")

# Two-class SUR mixture: class 1 (share 0.6) and class 2 with different
# coefficients and error covariances. Column `cl` holds the true class.
sim_mix <- function(n = 400, seed = 1) {
  withr::with_seed(seed, {
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = runif(n))
    d$cl <- sample(1:2, n, replace = TRUE, prob = c(0.6, 0.4))
    L1 <- t(chol(matrix(c(1, 0.6, 0.6, 1), 2)))
    L2 <- t(chol(matrix(c(0.5, -0.2, -0.2, 0.8), 2)))
    Z <- matrix(rnorm(2 * n), n, 2)
    E <- Z %*% t(L1)
    E[d$cl == 2, ] <- Z[d$cl == 2, ] %*% t(L2)
    d$y1 <- ifelse(d$cl == 1, 1 + 0.5 * d$x1, -2 - d$x1) + E[, 1]
    d$y2 <- ifelse(d$cl == 1, d$x2 - 0.5 * d$x3, 3 - 0.5 * d$x2 + d$x3) +
      E[, 2]
    d
  })
}

mix_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

# Two-class SUR mixture whose membership depends on a covariate z
# (logit of class 1 against class 2: g0 + g1 z), as in sim_mix().
sim_moe <- function(n = 400, seed = 1, g0 = 0.3, g1 = 1.2) {
  withr::with_seed(seed, {
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = runif(n),
                    z = rnorm(n), u = factor(sample(c("a", "b", "c"), n,
                                                    replace = TRUE)))
    p1 <- stats::plogis(g0 + g1 * d$z)
    d$cl <- ifelse(stats::runif(n) < p1, 1L, 2L)
    L1 <- t(chol(matrix(c(1, 0.6, 0.6, 1), 2)))
    L2 <- t(chol(matrix(c(0.5, -0.2, -0.2, 0.8), 2)))
    Z <- matrix(rnorm(2 * n), n, 2)
    E <- Z %*% t(L1)
    E[d$cl == 2, ] <- Z[d$cl == 2, ] %*% t(L2)
    d$y1 <- ifelse(d$cl == 1, 1 + 0.5 * d$x1, -2 - d$x1) + E[, 1]
    d$y2 <- ifelse(d$cl == 1, d$x2 - 0.5 * d$x3, 3 - 0.5 * d$x2 + d$x3) +
      E[, 2]
    d
  })
}

# Two-class SUR panel: G units with 2..5 rows each (or `T` rows), the class
# of a unit from a logit on the unit-level covariate z (g0 + g1 z for class
# 1 against class 2), row-level regressors. Columns `id` and `cl` (true
# class of the unit).
sim_panel <- function(G = 120, seed = 1, T = NULL, g0 = 0.3, g1 = 1) {
  withr::with_seed(seed, {
    Tg <- if (is.null(T)) sample(2:5, G, replace = TRUE) else rep(T, G)
    zu <- rnorm(G)
    clu <- ifelse(stats::runif(G) < stats::plogis(g0 + g1 * zu), 1L, 2L)
    id <- rep(seq_len(G), Tg)
    n <- length(id)
    d <- data.frame(id = id, z = zu[id], cl = clu[id], x1 = rnorm(n),
                    x2 = rnorm(n), x3 = runif(n))
    L1 <- t(chol(matrix(c(1, 0.5, 0.5, 1), 2)))
    L2 <- t(chol(matrix(c(0.6, -0.2, -0.2, 0.8), 2)))
    Z <- matrix(rnorm(2 * n), n, 2)
    E <- Z %*% t(L1)
    E[d$cl == 2, ] <- Z[d$cl == 2, ] %*% t(L2)
    d$y1 <- ifelse(d$cl == 1, 1 + 0.5 * d$x1, -1 - d$x1) + E[, 1]
    d$y2 <- ifelse(d$cl == 1, d$x2 - 0.5 * d$x3, 2 - 0.5 * d$x2 + d$x3) +
      E[, 2]
    d
  })
}

# Panel with random parameters: sim_panel() plus a unit random intercept
# in y1 (SD sd1, class-specific when sd1 has two values) and a unit random
# slope of x2 in y2 (SD sd2), correlated with correlation rho.
sim_rpar <- function(G = 80, seed = 1, T = NULL, sd1 = c(0.8, 0.5),
                     sd2 = 0.4, rho = 0.3, K = 2) {
  d <- sim_panel(G = G, seed = seed, T = T)
  if (K == 1) d$cl <- 1L
  withr::with_seed(seed + 1000, {
    v <- matrix(rnorm(2 * G), G, 2)
  })
  sd1 <- rep(sd1, length.out = 2)[d$cl[!duplicated(d$id)]]
  b1 <- sd1 * v[, 1]
  b2 <- sd2 * (rho * v[, 1] + sqrt(1 - rho^2) * v[, 2])
  d$y1 <- d$y1 + b1[d$id]
  d$y2 <- d$y2 + b2[d$id] * d$x2
  d
}

# Brute-force log-likelihood of a model with random parameters: for each
# unit and class, the stacked rows of the unit are multivariate normal
# with covariance I_T (x) Sigma_k + Z Omega_k Z' (built here from the
# parameter table, independently of the engine), evaluated with
# mvtnorm::dmvnorm(); then the log of the prior-weighted sum.
brute_rpar_loglik <- function(theta, prob) {
  p <- .fsur_unpack(theta, prob$map)
  tab <- prob$map$table
  K <- prob$K
  M <- ncol(prob$Y)
  lp <- .fsur_log_prior(theta, prob)
  rp <- prob$rp
  Om <- lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    i <- if (rp$shared) which(tab$block == "rpar") else
      which(tab$block == "rpar" & tab$component == k)
    L <- matrix(0, rp$Q[k], rp$Q[k])
    L[cbind(tab$row[i], tab$col[i])] <- theta[i]
    L %*% t(L)
  })
  unit <- if (is.null(prob$unit)) seq_len(prob$n) else prob$unit
  G <- max(unit)
  mu <- lapply(seq_len(K), function(k)
    .fsur_means(p$beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n))
  ll <- numeric(G)
  for (g in seq_len(G)) {
    r <- which(unit == g)
    Tg <- length(r)
    a <- numeric(K)
    for (k in seq_len(K)) {
      V <- kronecker(diag(Tg), p$Sigma[[k]])
      if (rp$Q[k]) {
        tk <- rp$terms[[k]]
        Z <- matrix(0, Tg * M, rp$Q[k])
        for (q in seq_len(rp$Q[k])) {
          Z[(seq_len(Tg) - 1) * M + tk$m[q], q] <-
            prob$X[[k]][[tk$m[q]]][r, tk$j[q]]
        }
        V <- V + Z %*% Om[[k]] %*% t(Z)
      }
      y <- as.vector(t(prob$Y[r, , drop = FALSE]))
      m <- as.vector(t(mu[[k]][r, , drop = FALSE]))
      a[k] <- lp[g, k] + mvtnorm::dmvnorm(y, m, V, log = TRUE)
    }
    ll[g] <- max(a) + log(sum(exp(a - max(a))))
  }
  w <- if (is.null(prob$wu)) prob$w else prob$wu
  sum(w * ll)
}
