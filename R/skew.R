# Skewed classes (family = "sn" or "st"; Phase 11, group 3).
#
# The restricted multivariate skew-normal and skew-t distributions
# (Azzalini and Dalla Valle 1996; Azzalini and Capitanio 2003), in the
# hidden-truncation form used for mixtures by Pyne et al. (2009) and Lee
# and McLachlan (2014): within class k the errors of a row are
#   e = delta |U0| / sqrt(w) + U1 / sqrt(w),
#   U0 ~ N(0, 1), U1 ~ N_M(0, Sigma), w = 1 (sn) or w ~ Gamma(nu/2, nu/2)
#   (st),
# so the regression coefficients give the location (not the mean) and
# delta (one vector per class, unrestricted) the skewness; delta = 0 is the
# normal (sn) or t (st) class. With Omega = Sigma + delta delta',
# c = delta' Sigma^{-1} delta, a = delta' Sigma^{-1} e, q = e' Sigma^{-1} e
# and d = e' Omega^{-1} e = q - a^2 / (1 + c):
#   sn: log f = log 2 + log phi_M(e; Omega) + log Phi(a0),
#   st: log f = log 2 + log t_M(e; Omega, nu)
#               + log T_{nu+M}(a0 sqrt((nu + M) / (nu + d))),
#   a0 = a / sqrt(1 + c), log |Omega| = log |Sigma| + log(1 + c).
# Given e (and w), the latent tau = |U0| / sqrt(w) is truncated normal on
# (0, Inf) with mean m = a / (1 + c) and variance s^2 / w, s^2 = 1/(1 + c).
# The E-step needs E[w], E[w tau] and E[w tau^2] (closed forms; Lin 2010,
# Lee and McLachlan 2014): with k = (nu + M) / 2, b = (nu + d) / 2 and
# A = a0 sqrt(k / b),
#   E[w]       = (k / b) T_{2k+2}(a0 sqrt((k + 1) / b)) / T_{2k}(A),
#   R          = E[sqrt(w) phi(sqrt(w) a0) / Phi(sqrt(w) a0)]
#              = Gamma(k + 1/2) b^k / (Gamma(k) (b + a0^2 / 2)^(k + 1/2)
#                sqrt(2 pi) T_{2k}(A)),
#   E[w tau]   = m E[w] + s R,   E[w tau^2] = m^2 E[w] + s^2 + m s R,
# and for sn E[w] = 1 and R = phi(a0) / Phi(a0).
#
# Scores (Fisher's identity): with tt = E[w tau] / E[w] the residual
# r = e - delta tt, and v = E[w tau^2] - E[w tau]^2 / E[w], the expected
# weighted cross-product is E[w] r r' + v delta delta', so the regression
# and covariance scores are those of the normal class with the residual r
# and row weight E[w], plus v (Sigma^{-1} delta)(L^{-1} delta)' for L; the
# score of delta is E[w tau] Sigma^{-1} e - E[w tau^2] Sigma^{-1} delta;
# the score of log nu (st) is the derivative of the row log-density
# (central differences).
#
# ECM: GLS for the coefficients with row weights tau E[w] and responses
# y - delta tt; delta = sum v_i E[w tau] e / sum v_i E[w tau^2] (which
# does not depend on Sigma); Sigma from the expected cross-products; nu
# (st) maximizes the expected log-likelihood given the class posteriors
# (ECME, one dimension).

.fsur_skew_families <- c("sn", "st")

.fsur_is_skew <- function(family) isTRUE(family %in% .fsur_skew_families)

# Skewness vectors (delta) of the classes (zeros without skew).
.fsur_skew_unpack <- function(theta, map) {
  lapply(seq_len(map$K), function(k) {
    i <- map$skew_idx[[k]]
    if (length(i)) unname(theta[i]) else numeric(map$M)
  })
}

# theta with the skewness vectors `skew` (a list by class; unchanged when
# NULL).
.fsur_skew_pack <- function(theta, map, skew = NULL) {
  if (is.null(skew) || !length(map$skew_all)) return(theta)
  for (k in seq_len(map$K)) {
    if (!is.null(skew[[k]])) theta[map$skew_idx[[k]]] <- skew[[k]]
  }
  theta
}

# Row log-densities of a skew-t class from the pieces of
# .fsur_skew_apply(). lgamma((nu + M)/2) - lgamma(nu/2) is computed as
# lgamma(M/2) - lbeta(nu/2, M/2), which keeps its precision for large nu
# (the difference of the two lgamma values loses it: about 3 per row at
# nu = 1e15).
.fsur_st_logdens <- function(base, dq, a0, nu, M) {
  A <- a0 * sqrt((nu + M) / (nu + dq))
  log(2) + base + 0.5 * M * log(2 * pi) + lgamma(0.5 * M) -
    lbeta(0.5 * nu, 0.5 * M) - 0.5 * M * log(nu * pi) -
    0.5 * (nu + M) * log1p(dq / nu) +
    stats::pt(A, nu + M, log.p = TRUE)
}

# The skewed log-density of the rows of a component computed with the
# normal one (.fsur_component(), with Sigma = L L'), and the E-step
# quantities: `w` (E[w]), `ewt` (E[w tau]), `ewt2` (E[w tau^2]), the
# residual quantities of r = e - delta tt (`Us`, `Zs`), `vd` (v),
# `ud` (Sigma^{-1} delta), `zd` (L^{-1} delta) and, for st, `dnu` (the row
# scores of log nu).
.fsur_skew_apply <- function(comp, delta, family, tk, L) {
  M <- ncol(comp$E)
  zd <- drop(forwardsolve(L, delta))
  ud <- drop(backsolve(t(L), zd))
  cc <- sum(zd^2)
  a <- drop(comp$Z %*% zd)
  q <- rowSums(comp$Z^2)
  dq <- pmax(q - a^2 / (1 + cc), 0)
  s <- 1 / sqrt(1 + cc)
  m <- a * s^2
  a0 <- a * s
  # -M/2 log(2 pi) - log |Omega| / 2
  base <- comp$logdens + 0.5 * q - 0.5 * log1p(cc)
  if (family == "sn") {
    lphi <- stats::pnorm(a0, log.p = TRUE)
    logdens <- log(2) + base - 0.5 * dq + lphi
    lam <- exp(stats::dnorm(a0, log = TRUE) - lphi)
    ew <- rep(1, length(a))
    ewt <- m + s * lam
    ewt2 <- m^2 + s^2 + m * s * lam
  } else {
    nu <- tk$df
    k2 <- 0.5 * (nu + M)
    b <- 0.5 * (nu + dq)
    A <- a0 * sqrt(k2 / b)
    lT <- stats::pt(A, nu + M, log.p = TRUE)
    logdens <- .fsur_st_logdens(base, dq, a0, nu, M)
    ew <- (k2 / b) * exp(stats::pt(a0 * sqrt((k2 + 1) / b), nu + M + 2,
                                   log.p = TRUE) - lT)
    R <- exp(lgamma(k2 + 0.5) - lgamma(k2) + k2 * log(b) -
               (k2 + 0.5) * log(b + 0.5 * a0^2) - 0.5 * log(2 * pi) - lT)
    ewt <- m * ew + s * R
    ewt2 <- m^2 * ew + s^2 + m * s * R
    h <- 1e-4
    comp$dnu <- (.fsur_st_logdens(base, dq, a0, nu * exp(h), M) -
                   .fsur_st_logdens(base, dq, a0, nu * exp(-h), M)) /
      (2 * h)
  }
  tt <- ewt / ew
  comp$logdens <- logdens
  comp$w <- ew
  comp$ewt <- ewt
  comp$ewt2 <- ewt2
  comp$vd <- pmax(ewt2 - ewt * tt, 0)
  comp$ud <- ud
  comp$zd <- zd
  comp$tt <- tt
  comp$Us <- comp$U - outer(tt, ud)
  comp$Zs <- comp$Z - outer(tt, zd)
  comp
}

# Expected cross-products and the skewness of class k given its
# coefficients: from the residuals E (n x M), the row weights `vk` (w tau)
# and the E-step quantities of the class (`ck`), delta = sum vk E[w tau] e /
# sum vk E[w tau^2] and the cross-products
# sum vk (E[w] e e' - E[w tau] (e delta' + delta e') + E[w tau^2] delta
# delta').
.fsur_skew_scatter <- function(E, vk, ck) {
  s1 <- colSums((vk * ck$ewt) * E)
  s2 <- sum(vk * ck$ewt2)
  delta <- if (s2 > 0) s1 / s2 else numeric(ncol(E))
  cp <- crossprod(E * sqrt(vk * ck$w)) - outer(s1, delta) -
    outer(delta, s1) + s2 * outer(delta, delta)
  list(delta = delta, cp = (cp + t(cp)) / 2)
}

# CM-step of the degrees of freedom of skew-t classes (ECME): nu maximizes
# sum_i v_ik log f_k(y_i; nu) at the updated coefficients, covariances and
# skewness (over [0.2, 1e4]); the current value is kept when it is better.
.fsur_skew_cm_df <- function(prob, V, beta, Sigma, skew, tail) {
  pars <- list(beta = beta, L = lapply(Sigma, function(S) t(chol(S))))
  M <- prob$M
  lapply(seq_len(prob$K), function(k) {
    ck <- .fsur_component(pars, prob, k)
    zd <- drop(forwardsolve(pars$L[[k]], skew[[k]]))
    cc <- sum(zd^2)
    a <- drop(ck$Z %*% zd)
    q <- rowSums(ck$Z^2)
    dq <- pmax(q - a^2 / (1 + cc), 0)
    a0 <- a / sqrt(1 + cc)
    base <- ck$logdens + 0.5 * q - 0.5 * log1p(cc)
    vk <- V[, k]
    obj <- function(ln) sum(vk * .fsur_st_logdens(base, dq, a0, exp(ln), M))
    opt <- stats::optimize(obj, log(c(0.2, 1e4)), maximum = TRUE,
                           tol = 1e-8)
    nu <- exp(opt$maximum)
    if (obj(log(tail[[k]]$df)) > opt$objective) nu <- tail[[k]]$df
    list(df = nu)
  })
}

# Mean of |U0| / sqrt(w): sqrt(2 / pi) (sn), and for st
# sqrt(nu / pi) Gamma((nu - 1) / 2) / Gamma(nu / 2) (NA for nu <= 1, where
# the mean does not exist).
.fsur_skew_kappa <- function(family, tk = NULL) {
  if (family == "sn") return(sqrt(2 / pi))
  nu <- tk$df
  if (nu <= 1) return(NA_real_)
  exp(0.5 * log(nu / pi) + lgamma(0.5 * (nu - 1)) - lgamma(0.5 * nu))
}

# Covariance of the errors of a skewed class: Sigma + (1 - kappa^2) delta
# delta' (sn); nu / (nu - 2) (Sigma + delta delta') - kappa^2 delta delta'
# (st, Inf for nu <= 2).
.fsur_skew_cov <- function(Sigma, delta, family, tk = NULL) {
  kap <- .fsur_skew_kappa(family, tk)
  dd <- outer(delta, delta)
  if (family == "sn") return(Sigma + (1 - kap^2) * dd)
  nu <- tk$df
  if (nu <= 2) return(matrix(Inf, nrow(Sigma), ncol(Sigma),
                             dimnames = dimnames(Sigma)))
  nu / (nu - 2) * (Sigma + dd) - kap^2 * dd
}

# Draws of the errors of n rows of a skewed class: delta |U0| + U1, each
# row divided by sqrt(w) for st.
.fsur_skew_draw <- function(n, L, delta, family, tk = NULL) {
  M <- length(delta)
  E <- matrix(stats::rnorm(n * M), n, M) %*% t(L) +
    outer(abs(stats::rnorm(n)), delta)
  if (family == "st") E <- E / sqrt(stats::rgamma(n, 0.5 * tk$df,
                                                   0.5 * tk$df))
  E
}

# Moment starting values of the skewness of each class: from the weighted
# residuals E_k of the class (row weights V[, k]), for each equation the
# univariate skew-normal whose skewness matches the residuals' (capped),
# delta_m = sign(g) dt omega with dt = r / sqrt(1 + r^2) / sqrt(2 / pi),
# r = (2 |g| / (4 - pi))^(1/3), omega = sd / sqrt(1 - 2 dt^2 / pi); Sigma =
# the residual covariance minus (1 - 2 / pi) delta delta' (delta halved
# until it is positive definite), and the intercepts lowered by
# sqrt(2 / pi) delta (location = mean - kappa delta).
.fsur_skew_start <- function(prob, beta, Sigma, V) {
  b0 <- sqrt(2 / pi)
  out <- lapply(seq_len(prob$K), function(k) {
    vk <- V[, k]
    E <- prob$Y - .fsur_means(beta[[k]], prob$X[[k]], prob$offset[[k]],
                              prob$n)
    sw <- sum(vk)
    mu <- colSums(vk * E) / sw
    Ec <- sweep(E, 2L, mu)
    v2 <- colSums(vk * Ec^2) / sw
    g <- colSums(vk * Ec^3) / sw / pmax(v2, 1e-300)^1.5
    r <- (2 * abs(g) / (4 - pi))^(1 / 3)
    dt <- pmin(r / sqrt(1 + r^2) / b0, 0.95)
    om <- sqrt(v2 / (1 - b0^2 * dt^2))
    delta <- sign(g) * dt * om
    S0 <- Sigma[[k]]
    for (h in 0:20) {
      S <- S0 - (1 - b0^2) * outer(delta, delta)
      if (!is.null(tryCatch(chol(S), error = function(e) NULL))) break
      delta <- delta / 2
    }
    if (h == 20L) {
      S <- S0
      delta <- numeric(prob$M)
    }
    bk <- beta[[k]]
    for (m in seq_len(prob$M)) {
      j <- which(names(bk[[m]]) == "(Intercept)")
      if (length(j)) bk[[m]][j] <- bk[[m]][j] - b0 * delta[m]
    }
    dimnames(S) <- dimnames(S0)
    list(beta = bk, Sigma = S, delta = delta)
  })
  list(beta = lapply(out, `[[`, "beta"), Sigma = lapply(out, `[[`, "Sigma"),
       skew = lapply(out, `[[`, "delta"))
}
