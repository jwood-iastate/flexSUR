# Simulation from fitted models and the data generator sim_lcsur()
# (SPEC 4.5, 7).

# Draws of the deviations delta = c - beta of the random coefficients of
# class k for `nu` units from their marginal distributions (nu x Q):
# correlated normal terms L z; correlated non-normal terms through the
# Gaussian copula (the quantile of each term at Phi of its standardized
# latent normal (L z)_q / s_q); otherwise each term by the quantile
# transform of a uniform (the parametrizations of .fsur_sim_moments()).
# `cu` (NULL or one factor per unit) multiplies the units' scales
# (heterogeneity in the variances).
.fsur_draw_rpar <- function(rp, pars, k, nu, cu = NULL) {
  Q <- rp$Q[k]
  L <- pars$Lr[[k]]
  cb <- cu %||% 1
  tk <- rp$terms[[k]]
  if (isTRUE(rp$copula)) {
    E <- matrix(stats::rnorm(nu * Q), nu, Q) %*% t(L)
    s <- sqrt(rowSums(L^2))
    D <- matrix(0, nu, Q)
    for (q in seq_len(Q)) {
      b <- unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]])
      D[, q] <- .fsur_copula_dev(tk$dist[q], b, cb * s[q],
                                 E[, q] / max(s[q], 1e-300))
    }
    return(D)
  }
  if (rp$correlated != "none") {
    return(cb * (matrix(stats::rnorm(nu * Q), nu, Q) %*% t(L)))
  }
  D <- matrix(0, nu, Q)
  for (q in seq_len(Q)) {
    b <- unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]])
    s <- cb * L[q, q]
    U <- stats::runif(nu)
    D[, q] <- switch(tk$dist[q],
      ln = exp(b + s * stats::qnorm(U)) - b,
      g = if (length(s) == 1L) .fsur_gamma_draws(U, b, s)$c - b else
        vapply(seq_len(nu), function(i)
          .fsur_gamma_draws(U[i], b, s[i])$c, numeric(1)) - b,
      s * .fsur_std_draws(U, tk$dist[q]))
  }
  D
}

# One draw from N(0, V) for a positive semi-definite V.
.fsur_mvn_draw <- function(V) {
  e <- eigen(V, symmetric = TRUE)
  drop(e$vectors %*% (sqrt(pmax(e$values, 0)) *
                        stats::rnorm(length(e$values))))
}

# Responses drawn from the model for the rows of problem `prob`: a class
# per unit with probabilities `tau_units` (G x K), the random parameters
# of each unit (from their marginal distributions, or for the units marked
# in `cond[[k]]$has` from a normal distribution with their posterior mean
# and covariance) and the errors. Returns the responses (n x M), the
# classes of the units and the deviations of the random coefficients by
# class (one row per unit of the class).
.fsur_draw_y <- function(theta, prob, tau_units, cond = NULL) {
  pars <- .fsur_unpack(theta, prob$map)
  K <- prob$K
  M <- prob$M
  G <- prob$G
  n <- prob$n
  cls <- if (K == 1L) rep(1L, G) else {
    cum <- t(apply(tau_units, 1L, cumsum))
    u <- stats::runif(G)
    pmin(rowSums(u > cum[, -K, drop = FALSE]) + 1L, K)
  }
  rowcl <- cls[prob$unit]
  Y <- matrix(0, n, M, dimnames = list(NULL, prob$map$eq_names))
  deltas <- vector("list", K)
  for (k in seq_len(K)) {
    i <- which(rowcl == k)
    ug <- which(cls == k)
    if (!length(ug)) next
    mu <- .fsur_means(pars$beta[[k]], prob$X[[k]], prob$offset[[k]],
                      n)[i, , drop = FALSE]
    E <- if (!is.null(prob$ar)) {
      # Serial correlation: each row from the unit's previous period
      .fsur_ar_draw(prob, i, pars$Sigma[[k]], pars$rho[[k]])
    } else if (.fsur_is_skew(prob$map$family)) {
      # Skewed classes: delta |U0| + U1 (divided by sqrt(w) for st)
      .fsur_skew_draw(length(i), pars$L[[k]], pars$skew[[k]],
                      prob$map$family, pars$tail[[k]])
    } else {
      matrix(stats::rnorm(length(i) * M), length(i), M) %*% t(pars$L[[k]])
    }
    # Heavy-tailed classes: each row's errors scaled by its latent scale
    if (!is.null(pars$tail[[k]]) && !.fsur_is_skew(prob$map$family)) {
      E <- E * .fsur_tail_draw(length(i), pars$tail[[k]], prob$map$family)
    }
    if (!is.null(prob$rp) && prob$rp$Q[k]) {
      Q <- prob$rp$Q[k]
      cu <- .fsur_het_scale(prob, pars, k)
      D <- .fsur_draw_rpar(prob$rp, pars, k, length(ug), cu[ug])
      ck <- cond[[k]]
      if (!is.null(ck)) {
        for (j in which(ck$has[ug])) {
          u <- ug[j]
          D[j, ] <- ck$bhat[u, ] + .fsur_mvn_draw(matrix(ck$Vhat[u, ], Q, Q))
        }
      }
      B <- matrix(0, G, Q)
      B[ug, ] <- D
      mu <- mu + .fsur_rpar_zb(prob, k, B)[i, , drop = FALSE]
      dimnames(D) <- list(prob$unit_ids[ug], prob$rp$terms[[k]]$label)
      deltas[[k]] <- D
    }
    Y[i, ] <- mu + E
  }
  list(Y = Y, class = cls, deltas = deltas)
}

#' Simulate responses from a fitted LC-SUR model
#'
#' Draws new responses for the rows used in the fit: a class for each unit
#' from its prior class probabilities, the unit's random parameters (if
#' any) from their distributions in that class, and the errors of each row
#' from the class's error distribution, all at the estimates.
#'
#' @param object a fitted model from [lcsur()] or [mixsur()], fitted with
#'   `keep_data = TRUE`.
#' @param nsim the number of simulated data sets.
#' @param seed the seed (`NULL`: one drawn from the current stream, which
#'   is left unchanged); recorded in the attribute `"seed"`.
#' @param ... not used.
#' @returns A list of `nsim` data frames, one column per equation (named by
#'   the equations) and one row per row used in the fit, with attributes
#'   `"seed"` and `"classes"` (the simulated class of each unit, a matrix
#'   with one column per simulation).
#' @seealso [sim_lcsur()], [bootstrap_lrtest()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' s <- simulate(fit, nsim = 2, seed = 4)
#' head(s$sim_1)
#' table(attr(s, "classes")[, 1])
#' @export
simulate.fsur <- function(object, nsim = 1, seed = NULL, ...) {
  nsim <- .fsur_whole(nsim, "nsim", 1)
  seed <- .fsur_master_seed(seed)
  pp <- .fsur_new_problem(object, NULL, responses = TRUE)$prob
  theta <- object$model$theta
  tau <- exp(.fsur_x_prior(theta, pp))
  sims <- .fsur_with_seed(seed, lapply(seq_len(nsim), function(s)
    .fsur_draw_y(theta, pp, tau)))
  out <- lapply(sims, function(s) as.data.frame(s$Y))
  names(out) <- paste0("sim_", seq_len(nsim))
  cls <- matrix(vapply(sims, function(s) as.integer(s$class),
                       integer(pp$G)), pp$G, nsim,
                dimnames = list(pp$unit_ids, names(out)))
  structure(out, seed = seed, classes = cls)
}

#' Simulate data from a latent class SUR model
#'
#' Generates a data set from a specified LC-SUR model, for examples, tests
#' and simulation studies, with the true parameters named as in [coef()]
#' of a fitted model.
#'
#' Each unit has `n_per_unit` rows and belongs to one class, drawn from a
#' multinomial logit on unit-level membership covariates. In class k, the
#' responses of a row are `y = X_k beta_k + e`, with `e ~ N(0, Sigma_k)`
#' and one design per equation; the regressors (and membership covariates)
#' named in `beta` (and `membership`) are independent standard normal
#' variables, row-level and unit-level respectively. Random parameters
#' vary across units within a class: their location (mean for normal,
#' triangular, uniform and gamma terms, log-scale location for lognormal
#' ones) is the coefficient in `beta`, their scale is given in `rpar`, with
#' the parametrizations of [lcsur()].
#'
#' @param n the number of units.
#' @param n_per_unit the number of rows per unit (one value, or one per
#'   unit).
#' @param classes the number of classes K (taken from `beta` when given).
#' @param equations the number of equations M (taken from `beta` when
#'   given); they are named `y1`, ..., `yM`.
#' @param beta the coefficients: a list with one element per class
#'   (`Class1`, ...), each a list with one named numeric vector per
#'   equation (names are the regressors, `"(Intercept)"` for the
#'   constant). `NULL` gives each equation m an intercept and the regressor
#'   `x<m>`, with class-specific values.
#' @param Sigma the error covariance matrices: one M x M matrix for all
#'   classes, or a list with one per class. `NULL` gives class-specific
#'   matrices with correlations of +-0.3.
#' @param membership the membership logit: a list with one named vector per
#'   class except the last (the reference), as `list(Class1 =
#'   c("(Intercept)" = 0.3, z = 1))`; a single vector when K = 2. `NULL`
#'   gives equal class probabilities.
#' @param rpar the random-parameter scales: a list with one element per
#'   class, each a list with one named vector of scales per equation, as
#'   `list(Class1 = list(y1 = c(x1 = 0.4)))`. Classes or equations left
#'   out have no random terms.
#' @param rpardists the distributions of the random terms, named
#'   `"<equation>:<regressor>"` (codes `"n"`, `"ln"`, `"t"`, `"u"`,
#'   `"g"`; default `"n"`).
#' @param rpar_cor correlation matrices of the random terms: a list with
#'   one matrix per class (or `NULL` for uncorrelated terms in a class),
#'   whose rows follow the class's random terms in equation order. The
#'   truth then holds the Cholesky elements, as in a fit with
#'   `correlated = TRUE`. With non-normal terms these are the correlations
#'   of the latent normals of a Gaussian copula (as in [lcsur()]).
#' @param seed the seed (`NULL`: one drawn from the current stream, which
#'   is left unchanged); recorded in the attribute `"seed"`.
#' @returns A data frame with the unit identifier `id`, the membership
#'   covariates, the regressors and the responses, with attributes
#'   `"truth"` (the true parameters, named and ordered as `coef()` of the
#'   matching fit with the last class as reference), `"classes"` (the true
#'   class of each unit), `"unit_coefs"` (the true coefficients of the
#'   random terms of each unit, in its class) and `"seed"`.
#' @seealso [lcsur()], [simulate.fsur()]
#' @examples
#' d <- sim_lcsur(n = 100, classes = 2, seed = 1,
#'                membership = c("(Intercept)" = 0.3, z = 1))
#' head(d)
#' attr(d, "truth")
#' @export
sim_lcsur <- function(n = 200L, n_per_unit = 1L, classes = 2L,
                      equations = 2L, beta = NULL, Sigma = NULL,
                      membership = NULL, rpar = NULL, rpardists = NULL,
                      rpar_cor = NULL, seed = NULL) {
  G <- .fsur_whole(n, "n", 1)
  if (!is.null(beta)) {
    if (!is.list(beta) || !length(beta) ||
        !all(vapply(beta, is.list, logical(1)))) {
      stop("`beta` must be a list with one element per class, each a list ",
           "of named coefficient vectors by equation.", call. = FALSE)
    }
    K <- length(beta)
    M <- length(beta[[1L]])
    eq <- names(beta[[1L]]) %||% paste0("y", seq_len(M))
    if (any(vapply(beta, length, integer(1)) != M)) {
      stop("Every class of `beta` needs the same equations.", call. = FALSE)
    }
  } else {
    K <- .fsur_whole(classes, "classes", 1)
    M <- .fsur_whole(equations, "equations", 1)
    eq <- paste0("y", seq_len(M))
    a <- if (K == 1L) 0 else seq(-1, 1, length.out = K)
    s <- if (K == 1L) 0.5 else seq(0.5, -1, length.out = K)
    beta <- lapply(seq_len(K), function(k) {
      out <- lapply(seq_len(M), function(m) {
        sg <- if (m %% 2L) 1 else -1
        stats::setNames(c(2 * a[k] * sg, s[k] * sg),
                        c("(Intercept)", paste0("x", m)))
      })
      names(out) <- eq
      out
    })
  }
  names(beta) <- paste0("Class", seq_len(K))
  beta <- lapply(beta, function(b) stats::setNames(b, eq))
  if (is.null(Sigma)) {
    Sigma <- lapply(seq_len(K), function(k) {
      v <- 1 - 0.4 * (k - 1) / max(1, K - 1)
      r <- if (M > 1L) 0.3 * (-1)^(k - 1) / (M - 1) else 0
      v * ((1 - r) * diag(M) + r)
    })
  } else if (is.matrix(Sigma)) {
    Sigma <- rep(list(Sigma), K)
  }
  if (length(Sigma) != K || !all(vapply(Sigma, function(S)
    is.matrix(S) && all(dim(S) == M), logical(1)))) {
    stop("`Sigma` must be one M x M matrix or a list of K of them.",
         call. = FALSE)
  }
  for (S in Sigma) {
    if (!isSymmetric(unname(S)) || inherits(try(chol(S), silent = TRUE),
                                            "try-error")) {
      stop("Each `Sigma` must be symmetric positive definite.",
           call. = FALSE)
    }
  }
  if (!is.null(membership) && !is.list(membership)) {
    membership <- list(membership)
  }
  if (!is.null(membership)) {
    if (K < 2L || length(membership) != K - 1L) {
      stop("`membership` needs one coefficient vector for each class but ",
           "the last (the reference).", call. = FALSE)
    }
    if (any(vapply(membership, function(g) is.null(names(g)), logical(1)))) {
      stop("The coefficient vectors of `membership` must be named.",
           call. = FALSE)
    }
  }
  # The element of a per-class list for class k: by name (Class<k>) when
  # the list is named, otherwise by position; NULL when absent
  by_class <- function(x, k) {
    if (is.null(x)) return(NULL)
    if (!is.null(names(x))) return(x[[paste0("Class", k)]])
    if (k <= length(x)) x[[k]]
  }
  # Random terms by class: equation, regressor, scale, distribution
  rtab <- lapply(seq_len(K), function(k) {
    rk <- by_class(rpar, k)
    if (is.null(rk)) return(NULL)
    out <- NULL
    for (m in seq_len(M)) {
      sd <- rk[[eq[m]]]
      if (is.null(sd)) next
      miss <- setdiff(names(sd), names(beta[[k]][[m]]))
      if (length(miss)) {
        stop("Random terms must have a coefficient in `beta`: ",
             toString(miss), " in equation ", eq[m], ".", call. = FALSE)
      }
      lab <- paste0(eq[m], ":", names(sd))
      dist <- if (is.null(rpardists)) rep("n", length(sd)) else
        ifelse(lab %in% names(rpardists), rpardists[lab], "n")
      out <- rbind(out, data.frame(m = m, equation = eq[m],
                                   column = names(sd), label = lab,
                                   scale = unname(sd), dist = unname(dist),
                                   stringsAsFactors = FALSE))
    }
    out
  })
  bad <- setdiff(unlist(lapply(rtab, `[[`, "dist")),
                 c("n", "ln", "t", "u", "g"))
  if (length(bad)) {
    stop("Unknown random-parameter distribution(s): ", toString(bad),
         ". Use \"n\", \"ln\", \"t\", \"u\" or \"g\".", call. = FALSE)
  }
  Tg <- rep_len(as.integer(n_per_unit), G)
  if (any(Tg < 1L)) stop("`n_per_unit` must be positive.", call. = FALSE)
  xs <- setdiff(unique(unlist(lapply(beta, function(b)
    lapply(b, names)))), "(Intercept)")
  zs <- setdiff(unique(unlist(lapply(membership, names))), "(Intercept)")
  seed <- .fsur_master_seed(seed)
  out <- .fsur_with_seed(seed, {
    id <- rep(seq_len(G), Tg)
    nr <- length(id)
    d <- data.frame(id = id)
    Zu <- matrix(stats::rnorm(G * length(zs)), G, length(zs),
                 dimnames = list(NULL, zs))
    for (z in zs) d[[z]] <- Zu[id, z]
    for (x in xs) d[[x]] <- stats::rnorm(nr)
    eta <- matrix(0, G, K)
    for (k in seq_along(membership)) {
      g <- membership[[k]]
      w <- cbind("(Intercept)" = 1, Zu)[, names(g), drop = FALSE]
      eta[, k] <- drop(w %*% g)
    }
    p <- exp(eta - apply(eta, 1L, max))
    p <- p / rowSums(p)
    cls <- if (K == 1L) rep(1L, G) else
      vapply(seq_len(G), function(u) sample.int(K, 1L, prob = p[u, ]),
             integer(1))
    Xall <- cbind("(Intercept)" = 1, as.matrix(d[, xs, drop = FALSE]))
    Y <- matrix(0, nr, M)
    ucoef <- NULL
    for (k in seq_len(K)) {
      ug <- which(cls == k)
      i <- which(cls[id] == k)
      if (!length(i)) next
      for (m in seq_len(M)) {
        b <- beta[[k]][[m]]
        Y[i, m] <- drop(Xall[i, names(b), drop = FALSE] %*% b)
      }
      Y[i, ] <- Y[i, ] + matrix(stats::rnorm(length(i) * M), length(i), M) %*%
        chol(Sigma[[k]])
      rt <- rtab[[k]]
      if (is.null(rt)) next
      Q <- nrow(rt)
      Rk <- by_class(rpar_cor, k)
      cf <- matrix(0, length(ug), Q)
      if (!is.null(Rk)) {
        if (!all(dim(Rk) == Q)) {
          stop("`rpar_cor` needs a Q x Q matrix for each class (Q its ",
               "number of random terms).", call. = FALSE)
        }
        if (all(rt$dist == "n")) {
          Om <- outer(rt$scale, rt$scale) * Rk
          V <- matrix(stats::rnorm(length(ug) * Q), length(ug), Q) %*%
            chol(Om)
          for (q in seq_len(Q)) {
            cf[, q] <- beta[[k]][[rt$m[q]]][[rt$column[q]]] + V[, q]
          }
        } else {
          # Gaussian copula: correlated standard normals, then each term's
          # quantile function at Phi
          E <- matrix(stats::rnorm(length(ug) * Q), length(ug), Q) %*%
            chol(Rk)
          for (q in seq_len(Q)) {
            bq <- beta[[k]][[rt$m[q]]][[rt$column[q]]]
            cf[, q] <- bq + .fsur_copula_dev(rt$dist[q], bq, rt$scale[q],
                                             E[, q])
          }
        }
      } else {
        for (q in seq_len(Q)) {
          bq <- beta[[k]][[rt$m[q]]][[rt$column[q]]]
          U <- stats::runif(length(ug))
          s <- rt$scale[q]
          cf[, q] <- switch(rt$dist[q],
            ln = exp(bq + s * stats::qnorm(U)),
            g = .fsur_gamma_draws(U, bq, s)$c,
            bq + s * .fsur_std_draws(U, rt$dist[q]))
        }
      }
      # The fixed part used the coefficient of `beta` (the location of
      # lognormal terms); each row adds x (c_u - beta) of its unit
      for (q in seq_len(Q)) {
        b0 <- beta[[k]][[rt$m[q]]][[rt$column[q]]]
        dev <- cf[match(id[i], ug), q] - b0
        Y[i, rt$m[q]] <- Y[i, rt$m[q]] + Xall[i, rt$column[q]] * dev
      }
      ucoef <- rbind(ucoef, data.frame(
        unit = rep(ug, Q), class = k, term = rep(rt$label, each = length(ug)),
        coefficient = as.vector(cf), stringsAsFactors = FALSE))
    }
    for (m in seq_len(M)) d[[eq[m]]] <- Y[, m]
    list(d = d, cls = cls, ucoef = ucoef)
  })
  # The truth, named and ordered as coef() (reference: the last class)
  tr <- c()
  for (k in seq_len(K)) {
    for (m in seq_len(M)) {
      b <- beta[[k]][[m]]
      tr <- c(tr, stats::setNames(b, paste0("Component", k, ":", eq[m], ":",
                                            names(b))))
    }
  }
  for (k in seq_along(membership)) {
    g <- membership[[k]]
    tr <- c(tr, stats::setNames(g, paste0("Membership:Component", k, ":",
                                          names(g))))
  }
  vi <- .fsur_vech_index(M)
  for (k in seq_len(K)) {
    tr <- c(tr, stats::setNames(Sigma[[k]][vi], paste0(
      "Component", k, ":Sigma:", eq[vi[, "col"]], ":", eq[vi[, "row"]])))
  }
  for (k in seq_len(K)) {
    rt <- rtab[[k]]
    if (is.null(rt)) next
    Rk <- if (!is.null(rpar_cor)) rpar_cor[[k]]
    if (is.null(Rk)) {
      tr <- c(tr, stats::setNames(rt$scale, paste0("Component", k, ":SD:",
                                                   rt$label)))
    } else {
      L <- t(chol(outer(rt$scale, rt$scale) * Rk))
      ix <- which(lower.tri(L, diag = TRUE), arr.ind = TRUE)
      ix <- ix[order(ix[, 2L], ix[, 1L]), , drop = FALSE]
      tr <- c(tr, stats::setNames(L[ix], paste0(
        "Component", k, ":Chol:", rt$label[ix[, 1L]], "|",
        rt$label[ix[, 2L]])))
    }
  }
  d <- out$d
  attr(d, "truth") <- tr
  attr(d, "classes") <- out$cls
  attr(d, "unit_coefs") <- out$ucoef
  attr(d, "seed") <- seed
  d
}
