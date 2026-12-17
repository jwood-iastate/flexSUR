# Prediction, class probabilities, fitted values, residuals and unit
# coefficients (SPEC 4.5, 6.2, 6.3).
#
# Every method works on a problem rebuilt from data (.fsur_new_problem()):
# the designs come from the stored terms, factor levels and contrasts, the
# random terms from the stored random-parameter design, and the draws of
# the simulation engine from the stored draw seed and signs. The training
# problem rebuilt from the stored data reproduces the fitted likelihood
# exactly, so the posteriors, densities and unit coefficients of new data
# use the same code as the fit.

# ---- Problems on new data ------------------------------------------------

# The response variables of the equations.
.fsur_response_vars <- function(object) {
  unique(unlist(lapply(object$model$settings$equations,
                       function(f) all.vars(f[[2L]]))))
}

.fsur_has_responses <- function(object, data) {
  all(.fsur_response_vars(object) %in% names(data))
}

# The problem of `newdata` (the stored data when NULL): designs of the
# rows with complete values of the variables used (and of the responses
# when `responses`), units by `group_var` (each row its own unit with
# `by_row`), the unit weights of the fit when `weights` (training data
# only; otherwise 1), and the random-parameter data and draws. Returns the
# problem, the rows of `newdata` it holds and the number of rows of
# `newdata`.
.fsur_new_problem <- function(object, newdata = NULL, responses = TRUE,
                              by_row = FALSE, weights = FALSE) {
  m <- object$model
  st <- m$settings
  if (is.null(st)) {
    stop("This model was fitted by an older version of flexSUR; refit it.",
         call. = FALSE)
  }
  if (is.null(newdata)) {
    newdata <- m$data
    if (is.null(newdata)) {
      stop("This needs the data of the fit: refit with keep_data = TRUE, ",
           "or give `newdata`.", call. = FALSE)
    }
  } else {
    weights <- FALSE
  }
  if (!is.data.frame(newdata)) {
    stop("`newdata` must be a data frame.", call. = FALSE)
  }
  newdata <- as.data.frame(newdata)
  if (responses && !.fsur_has_responses(object, newdata)) {
    stop("This needs the responses (", toString(.fsur_response_vars(object)),
         ") in the data.", call. = FALSE)
  }
  K <- st$K
  M <- st$M
  eq <- st$eq_names
  nd <- .fsur_design_newdata(m$design_info, newdata, eq, responses)
  n <- nd$n
  ok <- rep(TRUE, n)
  for (k in seq_len(K)) {
    for (j in seq_len(M)) {
      ok <- ok & rowSums(!is.finite(nd$X[[k]][[j]])) == 0 &
        is.finite(nd$offset[[k]][[j]])
    }
  }
  # With missing = "mar" a row needs one observed response
  mar <- identical(st$missing, "mar")
  if (responses) {
    ok <- ok & if (mar) rowSums(is.finite(nd$Y)) > 0 else
      rowSums(!is.finite(nd$Y)) == 0
  }
  W <- NULL
  if (K > 1L) {
    W <- lapply(seq_len(K), function(k) {
      inf <- m$spec$mem_info[[k]]
      if (is.null(inf)) return(matrix(0, n, 0L))
      tt <- stats::delete.response(inf$terms)
      mf <- tryCatch(
        stats::model.frame(tt, newdata, xlev = inf$xlevels,
                           na.action = stats::na.pass),
        error = function(e) {
          stop("Could not build the membership design from the data: ",
               conditionMessage(e), call. = FALSE)
        })
      Wk <- .fsur_tv_finish(
        stats::model.matrix(tt, mf, contrasts.arg = inf$contrasts), tt)
      if (!identical(colnames(Wk), inf$columns)) {
        stop("The membership design from the data does not have the ",
             "columns of the fit.", call. = FALSE)
      }
      Wk
    })
    for (Wk in W) ok <- ok & rowSums(!is.finite(Wk)) == 0
  }
  for (g in st$group_var) {
    if (!g %in% names(newdata)) {
      stop("The data need the `group_var` column `", g, "`.", call. = FALSE)
    }
    ok <- ok & !is.na(newdata[[g]])
  }
  # Serial correlation: the period of each row (not needed when each row
  # is its own unit)
  tv <- st$time_var
  if (!is.null(tv) && !by_row) {
    if (!tv %in% names(newdata)) {
      stop("The data need the `time_var` column `", tv, "`.", call. = FALSE)
    }
    ok <- ok & !is.na(newdata[[tv]])
  }
  # Variables of the heterogeneity in the random-parameter scales
  # Cluster-weighted covariates
  Xcw <- NULL
  if (!is.null(m$cw_info)) {
    Xcw <- .fsur_cw_matrix(NULL, newdata, m$cw_info)$X
    ok <- ok & rowSums(!is.finite(Xcw)) == 0
  }
  het_info <- m$rp_design$het_info
  Sh <- NULL
  if (!is.null(het_info)) {
    Sh <- .fsur_het_matrix(het_info$formula, newdata, het_info)$S
    ok <- ok & rowSums(!is.finite(Sh)) == 0
  }
  st2 <- st
  if (by_row) st2$group_var <- NULL
  if (!weights) {
    st2$weights <- NULL
  } else if (!is.null(st$weights)) {
    wv <- if (is.character(st$weights)) newdata[[st$weights]] else
      st$weights
    ok <- ok & !is.na(wv)
  }
  if (!any(ok)) {
    stop("No row of the data has complete values of the variables the ",
         "model uses.", call. = FALSE)
  }
  rows <- which(ok)
  sub <- function(A) A[rows, , drop = FALSE]
  X <- lapply(nd$X, function(Xk) lapply(Xk, sub))
  offset <- lapply(nd$offset, function(ok_k) lapply(ok_k, function(o)
    o[rows]))
  Y <- if (responses) sub(nd$Y) else
    matrix(0, length(rows), M, dimnames = list(NULL, eq))
  units <- .fsur_units(st2, newdata[rows, , drop = FALSE], newdata, ok)
  if (!is.null(W)) {
    W <- lapply(W, sub)
    if (units$panel) {
      W <- lapply(W, function(Wk)
        .fsur_unit_matrix(Wk, units$unit, units$G,
                          paste0("the ", st$mem_arg, " variables")))
    }
  }
  design <- c(list(X = X, offset = offset, Y = Y,
                   miss = if (responses && mar) .fsur_miss_info(Y),
                   n = length(rows), rows = rows, na.action = NULL,
                   info = m$design_info, W = W,
                   mem_cols = m$pmap$mem_cols,
                   cw = if (!is.null(Xcw)) list(
                     X = Xcw[rows, , drop = FALSE], info = m$cw_info)),
              units)
  if (!is.null(m$rp_design)) {
    design$rp <- .fsur_rpar_data(m$rp_design, design, M)
    if (!is.null(Sh)) {
      design$rp$Sh <- .fsur_het_units(Sh[rows, , drop = FALSE], units)
    }
  }
  prob <- .fsur_problem(st2, design, m$pmap)
  # Serial correlation: each row's previous period (with rows as units,
  # every row is a first period, with the stationary covariance)
  if (!is.null(tv)) {
    prob$ar <- if (by_row) {
      .fsur_ar_setup(prob, numeric(prob$n), tv, first = TRUE)
    } else {
      .fsur_ar_setup(prob, newdata[[tv]][rows], tv)
    }
  }
  if (identical(prob$rp$engine, "simulation")) {
    prob$rp$signs <- m$rp_design$signs
  }
  prob$eig_lo <- m$numerical$eig_bounds[["lower"]]
  prob$eig_hi <- m$numerical$eig_bounds[["upper"]]
  list(prob = prob, rows = rows, n_data = nrow(newdata))
}

# Values of the problem's rows placed in the rows of the data (NA for the
# other rows); `A` a vector, matrix or array with the rows first.
.fsur_place <- function(A, rows, n_data, all = TRUE) {
  if (!all) return(A)
  if (is.null(dim(A))) {
    out <- rep(NA_real_, n_data)
    out[rows] <- A
    return(out)
  }
  d <- dim(A)
  d[1L] <- n_data
  out <- array(NA_real_, d, dimnames = c(list(NULL), dimnames(A)[-1L]))
  if (length(d) == 2L) out[rows, ] <- A else out[rows, , ] <- A
  out
}

# ---- Moments of the predictions --------------------------------------

# Marginal mean of the deviations delta = c - beta of the random
# coefficients of class k and their covariance (Omega_k = L L' when
# correlated, otherwise the variances of the distributions; with the
# Gaussian copula, .fsur_copula_moments()). With heterogeneous scales
# (`cu`, one factor per unit) the moments differ by unit: `mean` is then
# G x Q and `cov` G x Q^2 (column-major).
.fsur_rpar_marginal <- function(rp, pars, k, cu = NULL) {
  Q <- rp$Q[k]
  tk <- rp$terms[[k]]
  L <- pars$Lr[[k]]
  if (isTRUE(rp$copula)) {
    O <- tcrossprod(L)
    s <- sqrt(pmax(diag(O), 0))
    Rho <- O / outer(pmax(s, 1e-300), pmax(s, 1e-300))
    b <- vapply(seq_len(Q), function(q)
      unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]]), numeric(1))
    one <- function(c1) .fsur_copula_moments(tk$dist, b, c1 * s, Rho)
    if (is.null(cu)) return(one(1))
    # One integral per distinct scale factor
    uc <- unique(cu)
    mm <- lapply(uc, one)
    j <- match(cu, uc)
    return(list(
      mean = do.call(rbind, lapply(mm, `[[`, "mean"))[j, , drop = FALSE],
      cov = do.call(rbind, lapply(mm, function(m) as.vector(m$cov)))[
        j, , drop = FALSE]))
  }
  if (!is.null(cu)) {
    G <- length(cu)
    if (rp$correlated != "none") {
      return(list(mean = matrix(0, G, Q),
                  cov = outer(cu^2, as.vector(tcrossprod(L)))))
    }
    b <- vapply(seq_len(Q), function(q)
      unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]]), numeric(1))
    mn <- matrix(0, G, Q)
    cv <- matrix(0, G, Q * Q)
    for (q in seq_len(Q)) {
      st <- vapply(cu, function(c1)
        .fsur_rpar_dist_stats(tk$dist[q], b[q], c1 * L[q, q])[1:2],
        numeric(2))
      mn[, q] <- st[1L, ] - b[q]
      cv[, (q - 1L) * Q + q] <- st[2L, ]^2
    }
    return(list(mean = mn, cov = cv))
  }
  if (rp$correlated != "none") {
    return(list(mean = numeric(Q), cov = tcrossprod(L)))
  }
  b <- vapply(seq_len(Q), function(q)
    unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]]), numeric(1))
  s <- vapply(seq_len(Q), function(q)
    .fsur_rpar_dist_stats(tk$dist[q], b[q], L[q, q])[1:2], numeric(2))
  list(mean = s[1L, ] - b, cov = diag(s[2L, ]^2, Q))
}

# Covariance of the random part of the rows of class k (n x M^2,
# column-major M x M): sum over terms q, r of x_q x_r C[q, r] in the cell of
# their equations. `C` is Q x Q, or with `per_unit` one row per unit
# (G x Q^2).
.fsur_rpar_rowcov <- function(prob, k, C, per_unit = FALSE) {
  rp <- prob$rp
  Q <- rp$Q[k]
  M <- prob$M
  Xr <- rp$Xr[[k]]
  mq <- rp$mq[[k]]
  if (per_unit && isTRUE(prob$panel)) C <- C[prob$unit, , drop = FALSE]
  out <- matrix(0, prob$n, M * M)
  for (q in seq_len(Q)) {
    for (r in seq_len(Q)) {
      cqr <- if (per_unit) C[, (r - 1L) * Q + q] else C[q, r]
      col <- (mq[r] - 1L) * M + mq[q]
      out[, col] <- out[, col] + Xr[, q] * Xr[, r] * cqr
    }
  }
  out
}

# Class weights of the rows (n x K) and of the units (G x K), the class
# means (K matrices n x M) and, with `var`, the class covariances (K
# matrices n x M^2) of the rows of problem `pp`. `src` (NULL or list(prob,
# idx)) holds the problem whose responses condition and the unit of `src`
# of each unit of `pp` (NA: none). Posterior conditioning replaces the
# prior class probabilities of those units by their posteriors; with
# `random = "conditional"` their random parameters have their posterior
# mean and covariance by class instead of the marginal ones.
.fsur_pred_parts <- function(theta, pp, src, conditioning, random,
                             var = FALSE) {
  K <- pp$K
  M <- pp$M
  G <- pp$G
  pars <- .fsur_unpack(theta, pp$map)
  # With cluster-weighted covariates the class probabilities before the
  # responses also use the covariates' densities
  lw <- .fsur_x_prior(theta, pp, pars)
  es <- NULL
  has <- rep(FALSE, G)
  if (!is.null(src)) {
    es <- .fsur_eval(theta, src$prob)
    if (is.null(es)) stop("The parameters are not valid.", call. = FALSE)
    has <- !is.na(src$idx)
    if (conditioning == "posterior" && any(has)) {
      lw[has, ] <- log(es$tau[src$idx[has], , drop = FALSE])
    }
  }
  wu <- exp(lw)
  mu <- S <- cm <- vector("list", K)
  for (k in seq_len(K)) {
    mu[[k]] <- .fsur_means(pars$beta[[k]], pp$X[[k]], pp$offset[[k]], pp$n)
    skewed <- .fsur_is_skew(pp$map$family)
    if (skewed) {
      # Skewed classes: the mean is the location plus kappa delta
      kap <- .fsur_skew_kappa(pp$map$family, pars$tail[[k]])
      mu[[k]] <- sweep(mu[[k]], 2L, kap * pars$skew[[k]], `+`)
    }
    if (var) {
      # Heavy-tailed classes: the error covariance is a multiple of Sigma
      Sk <- if (skewed) {
        .fsur_skew_cov(pars$Sigma[[k]], pars$skew[[k]], pp$map$family,
                       pars$tail[[k]])
      } else {
        .fsur_tail_varmult(pars$tail[[k]], pp$map$family) * pars$Sigma[[k]]
      }
      S[[k]] <- matrix(as.vector(Sk), pp$n, M * M, byrow = TRUE)
    }
    if (is.null(pp$rp) || !pp$rp$Q[k]) next
    Q <- pp$rp$Q[k]
    cu <- .fsur_het_scale(pp, pars, k)
    mg <- .fsur_rpar_marginal(pp$rp, pars, k, cu)
    if (is.null(cu)) {
      bh <- matrix(mg$mean, G, Q, byrow = TRUE)
      Vh <- matrix(as.vector(mg$cov), G, Q * Q, byrow = TRUE)
    } else {
      bh <- mg$mean
      Vh <- mg$cov
    }
    if (random == "conditional" && any(has)) {
      bh[has, ] <- es$rp[[k]]$bhat[src$idx[has], , drop = FALSE]
      Vh[has, ] <- es$rp[[k]]$Vhat[src$idx[has], , drop = FALSE]
      cm[[k]] <- list(bhat = bh, Vhat = Vh, has = has)
    }
    mu[[k]] <- mu[[k]] + .fsur_rpar_zb(pp, k, bh)
    if (var) S[[k]] <- S[[k]] + .fsur_rpar_rowcov(pp, k, Vh, TRUE)
  }
  list(W = wu[pp$unit, , drop = FALSE], wu = wu, mu = mu, S = S,
       cond = cm)
}

# The problems of a prediction: the rows to predict (`pp`) and the source
# of the conditioning (`src`): `history` (rows of the same units with their
# responses, matched by `group_var`), or else the rows themselves (which
# then need their responses).
.fsur_pred_setup <- function(object, newdata, conditioning, random,
                             history = NULL, need_y = FALSE) {
  rand <- random == "conditional" && !is.null(object$model$rpar)
  cond <- conditioning == "posterior" || rand
  own_y <- need_y || (cond && is.null(history))
  if (own_y && !is.null(newdata) && !.fsur_has_responses(object, newdata)) {
    stop(if (need_y) "type = \"density\"" else
      "conditioning = \"posterior\" (or random = \"conditional\")",
      " needs the responses (", toString(.fsur_response_vars(object)),
      ") in `newdata`",
      if (!need_y) ", or `history` with them for the same units", ".",
      call. = FALSE)
  }
  pp <- .fsur_new_problem(object, newdata, responses = own_y)
  src <- NULL
  if (cond) {
    if (!is.null(history)) {
      if (is.null(object$model$settings$group_var)) {
        stop("`history` needs a model fitted with `group_var` (its rows are ",
             "matched to `newdata` by unit).", call. = FALSE)
      }
      hp <- .fsur_new_problem(object, history, responses = TRUE)
      src <- list(prob = hp$prob,
                  idx = match(pp$prob$unit_ids, hp$prob$unit_ids))
    } else {
      src <- list(prob = pp$prob, idx = seq_len(pp$prob$G))
    }
  }
  c(pp, list(src = src))
}

# Mixture mean of the rows (n x M).
.fsur_mix_mean <- function(parts) {
  out <- 0
  for (k in seq_along(parts$mu)) out <- out + parts$W[, k] * parts$mu[[k]]
  out
}

# Numerical Jacobian (central differences) of a vector function of theta.
.fsur_num_jac <- function(f, theta) {
  f0 <- f(theta)
  J <- matrix(0, length(f0), length(theta))
  for (j in seq_along(theta)) {
    h <- 1e-5 * max(abs(theta[j]), 1)
    tp <- tm <- theta
    tp[j] <- tp[j] + h
    tm[j] <- tm[j] - h
    J[, j] <- (f(tp) - f(tm)) / (2 * h)
  }
  J
}

#' Predictions from LC-SUR models
#'
#' Mixture means, class-conditional means, predictive covariances, class
#' probabilities and predictive densities of the equations, for the data of
#' the fit or new data.
#'
#' The mixture mean of row i is sum_k pi_ik mu_ik, with mu_ik the mean of
#' the equations in class k. With `conditioning = "prior"` the class
#' weights are the membership-model probabilities pi_ik, which use only the
#' covariates; with `"posterior"` they are the posterior probabilities
#' tau_ik of the row's unit, which also use its responses. Posterior
#' predictions are a retrospective summary of where each unit most likely
#' belongs (as in flexCountReg's `predict.countreg_mix()`), not forecasts
#' for units whose responses are unknown. They need the responses in
#' `newdata`, or `history`: rows of the same units with their responses
#' (matched by `group_var`), so that the responses of earlier periods
#' condition the predictions of new rows. Units of `newdata` without rows
#' in `history` keep their prior probabilities.
#'
#' With random parameters, `random = "marginal"` (default) integrates them
#' out: the class means use the means of the coefficient distributions
#' (the location for normal, triangular and uniform terms and the mean for
#' gamma terms, exp(location + scale^2 / 2) for lognormal ones) and
#' `type = "variance"` adds their covariance (closed forms for every
#' distribution). `random = "conditional"` uses each unit's posterior mean
#' of its coefficients in each class, and their posterior covariance (see
#' [unit_coefs()]); this needs the unit's responses, as posterior
#' conditioning does. Unlike flexCountReg, whose history conditioning
#' updates only the class probabilities, the random parameters are
#' updated too. With the simulation engine the posterior moments are
#' draw-weighted averages over the draws of the fit.
#'
#' `type = "density"` gives the log predictive density of each row: the
#' mixture over classes of the row's density with its random parameters
#' integrated out (by the fit's engine), with the prior (or posterior)
#' class probabilities.
#'
#' Standard errors (`se.fit = TRUE`) and confidence intervals of the mixture
#' means use the delta method with the covariance of the fit (numerical
#' derivatives); they include the uncertainty of posterior class
#' probabilities. Prediction intervals simulate `nsim` draws from the
#' predictive distribution of each row (class, random parameters and
#' errors) at the estimates; with `random = "conditional"` the random
#' parameters are drawn from a normal distribution with their posterior
#' mean and covariance (exact for the analytic engine).
#'
#' @param object a fitted model from [lcsur()] or [mixsur()].
#' @param newdata a data frame, or `NULL` (default) for the data of the fit
#'   (which needs `keep_data = TRUE`).
#' @param type `"response"` (mixture means), `"class"` (class means),
#'   `"variance"` (predictive covariances), `"membership"` (class
#'   probabilities), `"density"` (log predictive densities) or `"impute"`
#'   (models fitted with `missing = "mar"`: the responses with each missing
#'   one replaced by its conditional mean given the observed responses of
#'   the unit, averaged over the posterior class probabilities; the random
#'   parameters at their posterior means) or `"outlier"` (models fitted
#'   with `family = "cn"`: the posterior probability that each row is
#'   contaminated, which needs the responses).
#' @param conditioning `"prior"` (default) or `"posterior"` class
#'   probabilities.
#' @param random `"marginal"` (default) or `"conditional"`; see Details.
#'   Ignored without random parameters.
#' @param history a data frame of rows of the same units with their
#'   responses, used for posterior conditioning (models with `group_var`).
#' @param interval `"none"` (default), `"confidence"` or `"prediction"`
#'   (`type = "response"` only).
#' @param level the confidence or prediction level.
#' @param se.fit logical; also return delta-method standard errors
#'   (`type = "response"` only).
#' @param diag_only logical; for `type = "variance"`, return only the
#'   variances (an n x M matrix).
#' @param nsim the number of simulations of prediction intervals.
#' @param seed the seed of prediction intervals (`NULL`: drawn from the
#'   current stream, which is left unchanged); recorded in the attribute
#'   `"seed"`.
#' @param ... not used.
#'
#' @returns One row per row of `newdata` (`NA` for rows with missing
#'   values), or per row used in the fit when `newdata` is `NULL`:
#'   * `"response"`: an n x M matrix; with `se.fit = TRUE` a list with
#'     `fit` and `se.fit`; with an interval, a list (one element per
#'     equation) of data frames with columns `fit`, `lwr` and `upr`;
#'   * `"class"`: an n x M x K array;
#'   * `"variance"`: a list of n M x M matrices, or an n x M matrix with
#'     `diag_only = TRUE`;
#'   * `"membership"`: an n x K matrix;
#'   * `"density"`: a vector of length n;
#'   * `"impute"`: an n x M matrix;
#'   * `"outlier"`: a vector of length n.
#' @references
#' \insertRef{galimberti2020}{flexSUR}
#'
#' \insertRef{wood2026flexcountreg}{flexSUR}
#' @seealso [class_probs()], [unit_coefs()], [residuals.fsur()],
#'   [simulate.fsur()], [lcsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' head(predict(fit))
#' head(predict(fit, conditioning = "posterior"))
#' nd <- nhts_travel[1:4, ]
#' predict(fit, nd, type = "membership")
#' predict(fit, nd, se.fit = TRUE)
#' predict(fit, nd, type = "variance", diag_only = TRUE)
#' @export
predict.fsur <- function(object, newdata = NULL,
                         type = c("response", "class", "variance",
                                  "membership", "density", "impute",
                                  "outlier"),
                         conditioning = c("prior", "posterior"),
                         random = c("marginal", "conditional"),
                         history = NULL,
                         interval = c("none", "confidence", "prediction"),
                         level = 0.95, se.fit = FALSE, diag_only = FALSE,
                         nsim = 1000L, seed = NULL, ...) {
  type <- match.arg(type)
  conditioning <- match.arg(conditioning)
  random <- match.arg(random)
  interval <- match.arg(interval)
  .fsur_flag(se.fit, "se.fit")
  .fsur_flag(diag_only, "diag_only")
  if ((se.fit || interval != "none") && type != "response") {
    stop("`se.fit` and `interval` are available for type = \"response\".",
         call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || !(level > 0) ||
      !(level < 1)) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }
  m <- object$model
  theta <- m$theta
  all_rows <- !is.null(newdata)
  labels <- m$spec$labels
  eq <- m$spec$eq_names
  if (type == "density") {
    return(.fsur_predict_density(object, newdata, conditioning, random,
                                 history))
  }
  if (type == "impute") return(.fsur_predict_impute(object, newdata))
  if (type == "outlier") {
    return(.fsur_predict_outlier(object, newdata, all_rows))
  }
  ps <- .fsur_pred_setup(object, newdata, conditioning, random, history)
  pp <- ps$prob
  place <- function(A) .fsur_place(A, ps$rows, ps$n_data, all_rows)
  parts <- .fsur_pred_parts(theta, pp, ps$src, conditioning, random,
                            var = type == "variance")
  K <- pp$K
  M <- pp$M
  if (type == "membership") {
    W <- parts$W
    colnames(W) <- labels
    return(place(W))
  }
  if (type == "class") {
    A <- array(unlist(parts$mu), c(pp$n, M, K),
               dimnames = list(NULL, eq, labels))
    return(place(A))
  }
  mu <- .fsur_mix_mean(parts)
  colnames(mu) <- eq
  if (type == "variance") {
    a <- rep(seq_len(M), M)
    b <- rep(seq_len(M), each = M)
    V <- -mu[, a, drop = FALSE] * mu[, b, drop = FALSE]
    for (k in seq_len(K)) {
      mk <- parts$mu[[k]]
      V <- V + parts$W[, k] * (parts$S[[k]] + mk[, a, drop = FALSE] *
                                 mk[, b, drop = FALSE])
    }
    if (diag_only) {
      D <- V[, (seq_len(M) - 1L) * M + seq_len(M), drop = FALSE]
      colnames(D) <- eq
      return(place(D))
    }
    out <- lapply(seq_len(pp$n), function(i)
      matrix(V[i, ], M, M, dimnames = list(eq, eq)))
    if (all_rows) {
      full <- rep(list(NULL), ps$n_data)
      full[ps$rows] <- out
      out <- full
    }
    return(out)
  }
  # type = "response"
  if (!se.fit && interval == "none") return(place(mu))
  out <- list(fit = place(mu))
  if (se.fit || interval == "confidence") {
    f <- function(th) {
      as.vector(.fsur_mix_mean(.fsur_pred_parts(th, pp, ps$src,
                                                conditioning, random)))
    }
    J <- .fsur_num_jac(f, theta)
    Vt <- m$vcov_theta
    se <- matrix(sqrt(pmax(rowSums((J %*% Vt) * J), 0)), pp$n, M,
                 dimnames = list(NULL, eq))
    out$se.fit <- place(se)
  }
  if (interval == "none") return(out)
  if (interval == "confidence") {
    z <- stats::qnorm(1 - (1 - level) / 2)
    lo <- mu - z * se
    hi <- mu + z * se
  } else {
    seed <- .fsur_master_seed(seed)
    Ys <- .fsur_with_seed(seed, lapply(seq_len(nsim), function(s)
      .fsur_draw_y(theta, pp, parts$wu, parts$cond)$Y))
    arr <- array(unlist(Ys), c(pp$n, M, nsim))
    a <- (1 - level) / 2
    lo <- apply(arr, c(1L, 2L), stats::quantile, probs = a, names = FALSE)
    hi <- apply(arr, c(1L, 2L), stats::quantile, probs = 1 - a,
                names = FALSE)
    dim(lo) <- dim(hi) <- c(pp$n, M)
  }
  res <- lapply(seq_len(M), function(j) {
    data.frame(fit = place(mu[, j]), lwr = place(lo[, j]),
               upr = place(hi[, j]))
  })
  names(res) <- eq
  if (interval == "prediction") attr(res, "seed") <- seed
  res
}

# Log predictive densities of the rows: each row is its own unit (its
# random parameters integrated out by the fit's engine), mixed with the
# prior or posterior class probabilities.
.fsur_predict_density <- function(object, newdata, conditioning, random,
                                  history) {
  theta <- object$model$theta
  pr <- .fsur_new_problem(object, newdata, responses = TRUE, by_row = TRUE)
  e <- .fsur_eval(theta, pr$prob)
  # The density of the responses given the covariates: with cw_formula the
  # covariates' densities move from the class densities to the class
  # probabilities
  logf <- e$A - e$log_prior - (e$cw_ld %||% 0)
  lw <- e$log_prior
  if (!is.null(e$cw_ld)) {
    lw <- lw + e$cw_ld
    lw <- lw - .fsur_lse_rows(lw)
  }
  if (conditioning == "posterior") {
    ps <- .fsur_pred_setup(object, newdata, conditioning, "marginal",
                           history, need_y = TRUE)
    parts <- .fsur_pred_parts(theta, ps$prob, ps$src, conditioning,
                              "marginal")
    lw <- log(parts$W)
  }
  .fsur_place(.fsur_lse_rows(lw + logf), pr$rows, pr$n_data,
              !is.null(newdata))
}

#' Class (component) membership probabilities
#'
#' The prior probabilities of the membership model, or the posterior
#' probabilities given the responses, of each unit.
#'
#' Prior probabilities use only the membership covariates (and, with
#' `cw_formula`, the densities of the cluster-weighted covariates of the
#' unit's rows). Posterior probabilities also use the responses of the
#' unit: those in `newdata`,
#' or in `history` (rows of the same units, matched by `group_var`).
#'
#' @inheritParams predict.fsur
#' @param ... not used.
#' @returns A matrix with one row per unit (named by the unit identifiers
#'   with `group_var`) and one column per class.
#' @seealso [predict.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' head(class_probs(fit))
#' head(class_probs(fit, conditioning = "posterior"))
#' @export
class_probs.fsur <- function(object, newdata = NULL,
                             conditioning = c("prior", "posterior"),
                             history = NULL, ...) {
  conditioning <- match.arg(conditioning)
  m <- object$model
  if (is.null(newdata) && is.null(history) &&
      (conditioning == "posterior" || is.null(m$cw_info))) {
    return(if (conditioning == "prior") m$prior else m$posterior)
  }
  ps <- .fsur_pred_setup(object, newdata, conditioning, "marginal",
                         history)
  parts <- .fsur_pred_parts(m$theta, ps$prob, ps$src, conditioning,
                            "marginal")
  out <- parts$wu
  colnames(out) <- m$spec$labels
  if (isTRUE(ps$prob$panel)) rownames(out) <- ps$prob$unit_ids
  out
}

#' Fitted values and residuals of LC-SUR models
#'
#' Fitted values are the mixture means of the rows used in the fit (see
#' [predict.fsur()]). Residuals:
#' * `"response"`: responses minus the mixture means (n x M);
#' * `"class"`: responses minus the class means (n x M x K);
#' * `"mahalanobis"`: for each row the posterior-weighted squared
#'   Mahalanobis distance sum_k tau_ik (y_i - mu_ik)' S_ik^-1
#'   (y_i - mu_ik), where S_ik is the error covariance of class k plus the
#'   covariance of the row's random part (marginal); under the model each
#'   class's distance is chi-squared with M degrees of freedom (with
#'   missing responses, the distance of the observed ones, with as many
#'   degrees of freedom);
#' * `"quantile"`: for each equation, qnorm(F(y_im)) with F the marginal
#'   predictive distribution function of the equation (a mixture over
#'   classes with the prior probabilities, the random parameters
#'   integrated out: in closed form for normal terms, over the draws of the
#'   fit for the simulation engine). They are standard normal under the
#'   model (the responses are continuous, so no randomization is needed).
#'
#' @inheritParams predict.fsur
#' @param type the type of residuals.
#' @returns `fitted()`: an n x M matrix. `residuals()`: an n x M matrix,
#'   an n x M x K array (`"class"`) or a vector (`"mahalanobis"`); missing
#'   responses (`missing = "mar"`) have `NA` residuals.
#' @references
#' \insertRef{galimberti2020}{flexSUR}
#' @seealso [predict.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' head(fitted(fit))
#' head(residuals(fit))
#' head(residuals(fit, type = "quantile"))
#' summary(residuals(fit, type = "mahalanobis"))
#' @name fitted.fsur
NULL

#' @rdname fitted.fsur
#' @export
fitted.fsur <- function(object, conditioning = c("prior", "posterior"),
                        random = c("marginal", "conditional"), ...) {
  stats::predict(object, conditioning = match.arg(conditioning),
                 random = match.arg(random))
}

#' @rdname fitted.fsur
#' @export
residuals.fsur <- function(object,
                           type = c("response", "class", "mahalanobis",
                                    "quantile"),
                           conditioning = c("prior", "posterior"),
                           random = c("marginal", "conditional"), ...) {
  type <- match.arg(type)
  conditioning <- match.arg(conditioning)
  random <- match.arg(random)
  m <- object$model
  theta <- m$theta
  pp <- .fsur_new_problem(object, NULL, responses = TRUE)$prob
  src <- list(prob = pp, idx = seq_len(pp$G))
  # NA at missing responses (missing = "mar")
  Y <- .fsur_observed_Y(pp)
  eq <- m$spec$eq_names
  K <- pp$K
  M <- pp$M
  if (type == "response") {
    parts <- .fsur_pred_parts(theta, pp, src, conditioning, random)
    R <- Y - .fsur_mix_mean(parts)
    colnames(R) <- eq
    return(R)
  }
  if (type == "class") {
    parts <- .fsur_pred_parts(theta, pp, src, conditioning, random)
    A <- array(unlist(lapply(parts$mu, function(mk) Y - mk)), c(pp$n, M, K),
               dimnames = list(NULL, eq, m$spec$labels))
    return(A)
  }
  if (type == "mahalanobis") {
    parts <- .fsur_pred_parts(theta, pp, src, "posterior", "marginal",
                              var = TRUE)
    d2 <- numeric(pp$n)
    obs <- !is.na(Y)
    for (k in seq_len(K)) {
      E <- Y - parts$mu[[k]]
      dk <- if (!all(obs)) {
        # Missing responses: the distance of the observed ones
        vapply(seq_len(pp$n), function(i) {
          o <- obs[i, ]
          Ri <- chol(matrix(parts$S[[k]][i, ], M, M)[o, o, drop = FALSE])
          sum(forwardsolve(t(Ri), E[i, o])^2)
        }, numeric(1))
      } else if (is.null(pp$rp) || !pp$rp$Q[k]) {
        Lk <- t(chol(matrix(parts$S[[k]][1L, ], M, M)))
        rowSums(t(forwardsolve(Lk, t(E)))^2)
      } else {
        vapply(seq_len(pp$n), function(i) {
          Ri <- chol(matrix(parts$S[[k]][i, ], M, M))
          sum(forwardsolve(t(Ri), E[i, ])^2)
        }, numeric(1))
      }
      d2 <- d2 + parts$W[, k] * dk
    }
    return(d2)
  }
  if (.fsur_is_skew(pp$map$family)) {
    stop("Quantile residuals are not available for skewed classes ",
         "(family = \"", pp$map$family, "\"); use type = \"response\" or ",
         "\"mahalanobis\".", call. = FALSE)
  }
  out <- .fsur_quantile_residuals(theta, pp)
  out[is.na(Y)] <- NA
  out
}

# Quantile residuals (SPEC 6.3): qnorm of the marginal predictive CDF of
# each equation with the prior class probabilities. Normal terms (analytic
# engine) in closed form; the simulation engine averages the conditional
# normal CDF over the draws of each unit.
.fsur_quantile_residuals <- function(theta, pp) {
  K <- pp$K
  M <- pp$M
  parts <- .fsur_pred_parts(theta, pp, NULL, "prior", "marginal",
                            var = TRUE)
  pars <- .fsur_unpack(theta, pp$map)
  sim <- identical(pp$rp$engine, "simulation")
  Fm <- matrix(0, pp$n, M)
  for (k in seq_len(K)) {
    if (sim && pp$rp$Q[k]) {
      D <- .fsur_sim_deltas(pp, k, pars)
      mu0 <- .fsur_means(pars$beta[[k]], pp$X[[k]], pp$offset[[k]], pp$n)
      tk <- pp$rp$terms[[k]]
      sdk <- sqrt(diag(pars$Sigma[[k]]))
      for (j in seq_len(M)) {
        dev <- 0
        for (q in which(tk$m == j)) {
          dev <- dev + pp$rp$Xr[[k]][, q] * D[[q]][pp$unit, , drop = FALSE]
        }
        zj <- (pp$Y[, j] - mu0[, j] - dev) / sdk[j]
        # dev stays 0 in an equation without random terms of the class
        Fk <- if (is.matrix(zj)) rowMeans(stats::pnorm(zj)) else
          stats::pnorm(zj)
        Fm[, j] <- Fm[, j] + parts$W[, k] * Fk
      }
    } else if (!is.null(pars$tail[[k]])) {
      # Heavy-tailed classes: the marginal CDF of the scale mixture
      z <- sweep(pp$Y - parts$mu[[k]], 2L, sqrt(diag(pars$Sigma[[k]])), "/")
      Fm <- Fm + parts$W[, k] *
        .fsur_tail_cdf(z, pars$tail[[k]], pp$map$family)
    } else {
      sdk <- sqrt(parts$S[[k]][, (seq_len(M) - 1L) * M + seq_len(M),
                               drop = FALSE])
      Fm <- Fm + parts$W[, k] *
        stats::pnorm((pp$Y - parts$mu[[k]]) / sdk)
    }
  }
  out <- stats::qnorm(pmin(pmax(Fm, 1e-16), 1 - 1e-16))
  colnames(out) <- pp$map$eq_names
  out
}

# predict(type = "impute"): the responses with the missing ones replaced
# by their conditional means given the observed responses of the unit,
# sum_k tau_uk E[y_m | y_o, k] (.fsur_impute(), with the posterior means of
# the random parameters).
.fsur_predict_impute <- function(object, newdata) {
  m <- object$model
  if (!identical(m$settings$missing, "mar")) {
    stop("type = \"impute\" needs a model fitted with missing = \"mar\".",
         call. = FALSE)
  }
  pr <- .fsur_new_problem(object, newdata, responses = TRUE)
  pp <- pr$prob
  Y <- .fsur_observed_Y(pp)
  if (!is.null(pp$miss)) {
    e <- .fsur_eval(m$theta, pp)
    imp <- .fsur_impute(pp, e, pp$w * e$tau_r, pp$wu * e$tau)
    Yi <- Reduce(`+`, lapply(seq_len(pp$K), function(k)
      e$tau_r[, k] * imp[[k]]$Y))
    Y[is.na(Y)] <- Yi[is.na(Y)]
  }
  colnames(Y) <- m$spec$eq_names
  .fsur_place(Y, pr$rows, pr$n_data, !is.null(newdata))
}

# The deviations delta = c - beta of the random coefficients of class k at
# each unit's draws (simulation engine): Q matrices G x R.
.fsur_sim_deltas <- function(prob, k, pars) {
  rp <- prob$rp
  Q <- rp$Q[k]
  # Heterogeneous scales: one factor per unit (row of the draw matrices)
  cb <- .fsur_het_scale(prob, pars, k) %||% 1
  tk <- rp$terms[[k]]
  code <- .fsur_sim_codes(rp, k)
  sg <- rp$signs[[k]]
  mu <- vapply(seq_len(Q), function(q)
    unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]]), numeric(1))
  Z <- lapply(seq_len(Q), function(l) {
    z <- rp$Zs[[rp$jk[[k]][l]]]
    if (code[l] == 2L) z else sg[l] * z
  })
  lapply(seq_len(Q), function(q)
    .fsur_term_delta(code[q], q, Z, pars$Lr[[k]], rp$mask[[k]], mu, cb)$d)
}

#' Unit-specific coefficients
#'
#' The posterior means of the coefficients of each unit given its
#' responses, by class and overall, with their posterior SDs.
#'
#' In class k, the coefficient of a random term of unit u is its posterior
#' mean E\[c_u | y_u, k\]: with the analytic engine the conditional mean of
#' a linear mixed model (BLUP type; Laird and Ware 1982), with the
#' simulation engine the average over the unit's draws weighted by their
#' likelihood (Train 2009, ch. 11). Fixed coefficients are those of the
#' class (posterior SD 0). The overall coefficient averages the classes
#' with the unit's posterior class probabilities, and its SD includes the
#' spread between classes. Coefficients absent from a class (with
#' `class_formula`) have no overall value.
#'
#' @inheritParams predict.fsur
#' @param newdata a data frame with the responses (and `group_var`), or
#'   `NULL` for the data of the fit.
#' @param history not used: the responses in `newdata` condition the
#'   unit coefficients.
#' @param ... not used.
#' @returns A data frame with one row per unit, class (`"Overall"` and
#'   the class labels) and coefficient: `unit`, `class`, `equation`,
#'   `term`, `estimate`, `std.dev` and `posterior` (the unit's posterior
#'   probability of the class; 1 for `"Overall"`).
#' @references
#' \insertRef{laird1982}{flexSUR}
#'
#' \insertRef{train2009}{flexSUR}
#' @seealso [rpar_summary()], [predict.fsur()]
#' @examples
#' fit <- lcsur(list(w_food ~ log_exp + log_size,
#'                   w_housing ~ log_exp + log_size),
#'              ce_budget, classes = 1, group_var = "cu",
#'              rpar_formula = list(w_food = ~ log_exp), seed = 1)
#' uc <- unit_coefs(fit)
#' head(uc[uc$term == "log_exp", ])
#' @export
unit_coefs.fsur <- function(object, newdata = NULL, history = NULL, ...) {
  if (!is.null(history)) {
    stop("unit_coefs() for flexSUR models conditions on the responses in ",
         "`newdata`; `history` is not used.", call. = FALSE)
  }
  m <- object$model
  theta <- m$theta
  pp <- .fsur_new_problem(object, newdata, responses = TRUE)$prob
  e <- .fsur_eval(theta, pp)
  pars <- e$pars
  K <- pp$K
  G <- pp$G
  labels <- m$spec$labels
  ids <- pp$unit_ids
  by_class <- lapply(seq_len(K), function(k) {
    full <- m$pmap$full[m$pmap$full$component == k, ]
    est <- matrix(unlist(pars$beta[[k]]), G, nrow(full), byrow = TRUE)
    sdv <- matrix(0, G, nrow(full))
    if (!is.null(pp$rp) && pp$rp$Q[k]) {
      tk <- pp$rp$terms[[k]]
      Q <- nrow(tk)
      pos <- match(paste(tk$equation, tk$column), paste(full$equation,
                                                         full$column))
      est[, pos] <- est[, pos] + e$rp[[k]]$bhat
      sdv[, pos] <- sqrt(pmax(e$rp[[k]]$Vhat[, (seq_len(Q) - 1L) * Q +
                                               seq_len(Q), drop = FALSE], 0))
    }
    list(key = paste(full$equation, full$column, sep = "\r"),
         eq = full$equation, term = full$column, est = est, sd = sdv)
  })
  keys <- unique(unlist(lapply(by_class, `[[`, "key")))
  common <- Reduce(intersect, lapply(by_class, `[[`, "key"))
  tab <- function(cls, eqs, terms, est, sdv, post) {
    data.frame(unit = rep(ids, times = length(eqs)), class = cls,
               equation = rep(eqs, each = G), term = rep(terms, each = G),
               estimate = as.vector(est), std.dev = as.vector(sdv),
               posterior = rep(post, times = length(eqs)),
               stringsAsFactors = FALSE)
  }
  out <- list()
  if (length(common)) {
    mean_o <- var_o <- matrix(0, G, length(common))
    for (k in seq_len(K)) {
      j <- match(common, by_class[[k]]$key)
      mk <- by_class[[k]]$est[, j, drop = FALSE]
      sk <- by_class[[k]]$sd[, j, drop = FALSE]
      mean_o <- mean_o + e$tau[, k] * mk
      var_o <- var_o + e$tau[, k] * (sk^2 + mk^2)
    }
    var_o <- pmax(var_o - mean_o^2, 0)
    j1 <- match(common, by_class[[1L]]$key)
    out[[1L]] <- tab("Overall", by_class[[1L]]$eq[j1],
                     by_class[[1L]]$term[j1], mean_o, sqrt(var_o), rep(1, G))
  }
  for (k in seq_len(K)) {
    b <- by_class[[k]]
    out[[length(out) + 1L]] <- tab(labels[k], b$eq, b$term, b$est, b$sd,
                                   e$tau[, k])
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}
