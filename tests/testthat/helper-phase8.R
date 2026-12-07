# Fits shared by the Phase 8 method tests, computed once per test run.

.p8_cache <- new.env(parent = emptyenv())

p8_cached <- function(key, expr) {
  if (!exists(key, envir = .p8_cache, inherits = FALSE)) {
    assign(key, expr, envir = .p8_cache)
  }
  get(key, envir = .p8_cache, inherits = FALSE)
}

p8_forms <- function() list(y1 = y1 ~ x1, y2 = y2 ~ x2)

# Two classes, membership on z, panel of 200 units x 3 rows.
p8_fit <- function() {
  p8_cached("fit", lcsur(p8_forms(), lcsur_example, classes = 2,
                         membership = ~ z, group_var = "id", n_starts = 2,
                         seed = 1))
}

# The same with a normal random coefficient of x1 in y1 (analytic engine).
p8_fit_rp <- function() {
  p8_cached("fit_rp", lcsur(p8_forms(), lcsur_example, classes = 2,
                            membership = ~ z, group_var = "id",
                            rpar_formula = list(y1 = ~ x1), n_starts = 1,
                            seed = 1))
}

# One class with a normal random coefficient of x1 in y1.
p8_fit_rp1 <- function() {
  p8_cached("fit_rp1", lcsur(p8_forms(), lcsur_example, classes = 1,
                             group_var = "id",
                             rpar_formula = list(y1 = ~ x1)))
}

# Hand computations from the coefficients (independent of the engine).
p8_coef_parts <- function(fit, data = lcsur_example) {
  cf <- coef(fit)
  K <- fit$model$spec$K
  mu <- lapply(seq_len(K), function(k) {
    b <- function(nm) cf[[paste0("Component", k, ":", nm)]]
    cbind(y1 = b("y1:(Intercept)") + b("y1:x1") * data$x1,
          y2 = b("y2:(Intercept)") + b("y2:x2") * data$x2)
  })
  Sig <- lapply(seq_len(K), function(k) {
    s <- function(nm) cf[[paste0("Component", k, ":Sigma:", nm)]]
    matrix(c(s("y1:y1"), s("y1:y2"), s("y1:y2"), s("y2:y2")), 2, 2)
  })
  prior <- if (K == 1L) matrix(1, nrow(data), 1) else {
    eta <- cf[["Membership:Component1:(Intercept)"]] +
      cf[["Membership:Component1:z"]] * data$z
    cbind(stats::plogis(eta), 1 - stats::plogis(eta))
  }
  list(mu = mu, Sigma = Sig, prior = prior)
}

# Log density of rows of Y under N(mu_i, S), by its Cholesky factor.
p8_ldmvn <- function(Y, mu, S) {
  R <- chol(S)
  Z <- t(backsolve(R, t(Y - mu), transpose = TRUE))
  -0.5 * rowSums(Z^2) - sum(log(diag(R))) - ncol(Y) / 2 * log(2 * pi)
}

# Posterior class probabilities of the units, by hand.
p8_posterior <- function(fit, data = lcsur_example) {
  h <- p8_coef_parts(fit, data)
  Y <- as.matrix(data[, c("y1", "y2")])
  K <- length(h$mu)
  L <- sapply(seq_len(K), function(k) {
    rowsum(p8_ldmvn(Y, h$mu[[k]], h$Sigma[[k]]), data$id)[, 1]
  })
  pu <- h$prior[!duplicated(data$id), , drop = FALSE]
  A <- log(pu) + L
  P <- exp(A - apply(A, 1, max))
  P / rowSums(P)
}
