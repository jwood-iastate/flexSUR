# Heavy-tailed classes (family = "cn" or "t"; Phase 10, P2).
#
# Within class k the error vector of a row (its observed responses, with
# p of them) has, in place of N_p(0, Sigma_k):
#   contaminated normal  (1 - alpha) N_p(0, Sigma) + alpha N_p(0, eta Sigma),
#                        0 < alpha < alpha_max = 1/2, eta > 1
#                        (Mazza and Punzo 2020; Perrone and Soffritti 2023);
#   multivariate t       t_p(0, Sigma, nu), nu > 0.
# Both are scale mixtures of normals. With q = e' Sigma^{-1} e the row's
# squared Mahalanobis distance and ld the normal log-density:
#   cn: ld2 = ld - p/2 log eta + q/2 (1 - 1/eta),
#       log f = log((1 - alpha) exp(ld) + alpha exp(ld2)),
#       v = (1 - alpha) exp(ld) / f, the probability that the row is "good";
#   t:  log f = ld + q/2 + p/2 log(2 pi) + lgamma((nu + p)/2)
#               - lgamma(nu/2) - p/2 log(nu pi) - (nu + p)/2 log(1 + q/nu).
# The derivatives with respect to the location and the covariance are
# those of the normal density with the quadratic part multiplied by a
# row weight w (the conditional expectation of the latent precision):
#   cn: w = v + (1 - v) / eta,   t: w = (nu + p) / (nu + q).
# So the scores scale u and u z' by w (the log-determinant parts keep
# weight one), the coefficient CM-step is GLS with row weights tau w, and
# the covariance CM-step is the scatter of the residuals with those
# weights divided by sum tau. With missing responses the expected
# cross-products of the missing ones (C_p) keep weight one: given the
# latent precision, their conditional covariance is C_p divided by it.
#
# Unconstrained parameters (polishing and standard errors):
#   alpha = alpha_max plogis(theta_a),  eta = 1 + exp(theta_e),
#   nu = exp(theta_n).

.fsur_alpha_max <- 0.5

# Starting values of the tail parameters.
.fsur_tail_default <- function(family) {
  switch(family, cn = list(alpha = 0.05, eta = 5), t = , st = list(df = 10))
}

# Natural values of unconstrained tail parameters (or their derivatives)
# by transform.
.fsur_tail_natural <- function(x, transform, deriv = FALSE) {
  vapply(seq_along(x), function(j) {
    v <- x[j]
    switch(transform[j],
      alpha = {
        a <- .fsur_alpha_max * stats::plogis(v)
        if (deriv) a * (1 - a / .fsur_alpha_max) else a
      },
      eta = if (deriv) exp(v) else 1 + exp(v),
      df = exp(v))
  }, numeric(1))
}

# Unconstrained values of natural tail parameters.
.fsur_tail_theta <- function(x, transform) {
  vapply(seq_along(x), function(j) {
    switch(transform[j],
      alpha = stats::qlogis(x[j] / .fsur_alpha_max),
      eta = log(x[j] - 1),
      df = log(x[j]))
  }, numeric(1))
}

# Tail parameters of each class (a list by class: alpha and eta, or df;
# NULL for normal classes).
.fsur_tail_unpack <- function(theta, map) {
  if (!length(map$tail_all)) return(vector("list", map$K))
  tab <- map$table
  lapply(seq_len(map$K), function(k) {
    i <- map$tail_idx[[k]]
    as.list(stats::setNames(.fsur_tail_natural(theta[i], tab$transform[i]),
                            tab$term[i]))
  })
}

# theta with the tail parameters of `tail` (a list by class; the default
# starting values when NULL or missing for a class).
.fsur_tail_pack <- function(theta, map, tail = NULL) {
  tab <- map$table
  for (k in seq_len(map$K)) {
    i <- map$tail_idx[[k]]
    tk <- if (!is.null(tail)) tail[[k]]
    if (is.null(tk)) tk <- .fsur_tail_default(map$family)
    theta[i] <- .fsur_tail_theta(unlist(tk[tab$term[i]]), tab$transform[i])
  }
  theta
}

# Number of observed responses of each row.
.fsur_n_obs <- function(prob) {
  if (is.null(prob$miss)) return(rep(prob$M, prob$n))
  rowSums(prob$miss$obs)[prob$miss$pat]
}

# Squared Mahalanobis distances of the rows of a component (from
# .fsur_component(); observed responses only).
.fsur_mahal <- function(comp, prob) {
  if (is.null(prob$miss)) rowSums(comp$Z^2) else rowSums(comp$U * comp$E)
}

# The heavy-tailed log-density of the rows of a component computed with
# the normal one (.fsur_component()): adds the row weights `w`, the
# distances `q`, the numbers of observed responses `p_obs`, and `v` (the
# probability of a good row, cn) or `elt` (E[log of the latent
# precision], t).
.fsur_tail_apply <- function(comp, tk, family, prob) {
  q <- .fsur_mahal(comp, prob)
  p <- .fsur_n_obs(prob)
  ld <- comp$logdens
  if (family == "cn") {
    a1 <- log1p(-tk$alpha) + ld
    a2 <- log(tk$alpha) + ld - 0.5 * p * log(tk$eta) +
      0.5 * q * (1 - 1 / tk$eta)
    mx <- pmax(a1, a2)
    f <- mx + log(exp(a1 - mx) + exp(a2 - mx))
    v <- exp(a1 - f)
    comp$v <- v
    comp$w <- v + (1 - v) / tk$eta
  } else {
    nu <- tk$df
    f <- ld + 0.5 * q + 0.5 * p * log(2 * pi) + lgamma(0.5 * (nu + p)) -
      lgamma(0.5 * nu) - 0.5 * p * log(nu * pi) -
      0.5 * (nu + p) * log1p(q / nu)
    comp$w <- (nu + p) / (nu + q)
    comp$elt <- digamma(0.5 * (nu + p)) - log(0.5 * (nu + q))
  }
  comp$logdens <- f
  comp$q <- q
  comp$p_obs <- p
  comp
}

# Row scores of the unconstrained tail parameters of a component (n x the
# number of them, in map order).
.fsur_tail_scores <- function(comp, tk, family) {
  q <- comp$q
  p <- comp$p_obs
  if (family == "cn") {
    a <- tk$alpha
    eta <- tk$eta
    v <- comp$v
    sa <- ((1 - v) / a - v / (1 - a)) * a * (1 - a / .fsur_alpha_max)
    se <- (1 - v) * (-0.5 * p / eta + 0.5 * q / eta^2) * (eta - 1)
    cbind(sa, se)
  } else {
    nu <- tk$df
    cbind(0.5 * (digamma(0.5 * (nu + p)) - digamma(0.5 * nu) - p / nu -
                   log1p(q / nu) + (nu + p) * q / (nu * (nu + q))) * nu)
  }
}

# CM-step of the tail parameters of class k given the E-step quantities of
# the component (`ck`, from the evaluation at the current parameters), the
# row weights `v_k` (w tau_k) and the distances `q_new` at the updated
# regression coefficients and covariance matrix.
#   cn: alpha = sum v_k (1 - v) / sum v_k (at most alpha_max),
#       eta = sum v_k (1 - v) q / sum v_k (1 - v) p (at least 1);
#   t:  nu maximizes sum v_k [nu/2 log(nu/2) - lgamma(nu/2)
#       + nu/2 (E log s - E s)], s the latent precision (one dimension,
#       over [0.2, 1e4]).
.fsur_tail_update <- function(ck, v_k, q_new, family, tk) {
  if (family == "cn") {
    bad <- v_k * (1 - ck$v)
    alpha <- min(max(sum(bad) / sum(v_k), 1e-8),
                 .fsur_alpha_max * (1 - 1e-6))
    den <- sum(bad * ck$p_obs)
    eta <- if (den > 0) sum(bad * q_new) / den else tk$eta
    eta <- max(eta, 1 + 1e-6)
    list(alpha = alpha, eta = eta)
  } else {
    c0 <- sum(v_k * (ck$elt - ck$w)) / sum(v_k)
    obj <- function(ln) {
      nu <- exp(ln)
      0.5 * nu * log(0.5 * nu) - lgamma(0.5 * nu) + 0.5 * nu * c0
    }
    opt <- stats::optimize(obj, log(c(0.2, 1e4)), maximum = TRUE,
                           tol = 1e-8)
    nu <- exp(opt$maximum)
    # Keep the current value when it is better (the CM-step must not
    # decrease the expected complete-data log-likelihood)
    if (obj(log(tk$df)) > opt$objective) nu <- tk$df
    list(df = nu)
  }
}

# Variance multiplier of a heavy-tailed class (the error covariance is the
# multiplier times Sigma; Inf for t with nu <= 2).
.fsur_tail_varmult <- function(tk, family) {
  switch(family %||% "normal",
         cn = 1 - tk$alpha + tk$alpha * tk$eta,
         t = if (tk$df > 2) tk$df / (tk$df - 2) else Inf,
         1)
}

# CM-step of the tail parameters of all classes, after the coefficient and
# covariance steps (`beta`, `Sigma`), with the E-step of evaluation `e` and
# row weights V (w tau).
.fsur_tail_cm <- function(prob, e, V, beta, Sigma) {
  pars <- list(beta = beta, L = lapply(Sigma, function(S) t(chol(S))))
  lapply(seq_len(prob$K), function(k) {
    q_new <- .fsur_mahal(.fsur_component(pars, prob, k), prob)
    .fsur_tail_update(e$comps[[k]], V[, k], q_new, prob$map$family,
                      e$pars$tail[[k]])
  })
}

# Draws of the latent standard-deviation multipliers of n rows of a
# heavy-tailed class: sqrt(eta) with probability alpha (cn), or
# sqrt(nu / chi^2_nu) (t).
.fsur_tail_draw <- function(n, tk, family) {
  if (family == "cn") {
    ifelse(stats::runif(n) < tk$alpha, sqrt(tk$eta), 1)
  } else {
    sqrt(tk$df / stats::rchisq(n, tk$df))
  }
}

# Marginal CDF of a standardized error (z = e / sd, with sd from Sigma) of
# a heavy-tailed class.
.fsur_tail_cdf <- function(z, tk, family) {
  if (family == "cn") {
    (1 - tk$alpha) * stats::pnorm(z) +
      tk$alpha * stats::pnorm(z / sqrt(tk$eta))
  } else {
    stats::pt(z, tk$df)
  }
}

# predict(type = "outlier"): for each row, the posterior probability that
# it is a bad (contaminated) row, sum_k tau_ik (1 - v_ik), given its
# responses (and those of its unit, for the class probabilities).
.fsur_predict_outlier <- function(object, newdata, all_rows = TRUE) {
  if (!identical(object$model$family, "cn")) {
    stop("type = \"outlier\" needs a model fitted with family = \"cn\" ",
         "(for other families, see residuals(type = \"mahalanobis\")).",
         call. = FALSE)
  }
  if (!is.null(newdata) && !.fsur_has_responses(object, newdata)) {
    stop("type = \"outlier\" needs the responses (",
         toString(.fsur_response_vars(object)), ") in `newdata`.",
         call. = FALSE)
  }
  pr <- .fsur_new_problem(object, newdata, responses = TRUE)
  e <- .fsur_eval(object$model$theta, pr$prob)
  if (is.null(e)) stop("The parameters are not valid.", call. = FALSE)
  bad <- 1 - vapply(e$comps, `[[`, numeric(pr$prob$n), "v")
  dim(bad) <- c(pr$prob$n, pr$prob$K)
  .fsur_place(rowSums(e$tau_r * bad), pr$rows, pr$n_data, all_rows)
}
