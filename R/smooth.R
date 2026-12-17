# Smooth terms in the equations (Phase 11), as in generalized additive
# models: s(), te(), ti() and t2() terms of the mgcv package, whose bases
# and penalties mgcv builds (mgcv is called, never copied; the design
# follows flexCountReg's smooth terms).
#
# A smooth f(x) = X_f beta_f adds the columns X_f (identifiability
# constraints absorbed, so they are centered) to its equation's design, and
# the penalty lambda beta_f' S_f beta_f / 2 to the log-likelihood. Each
# class's copy of a smooth has its own smoothing parameter lambda (a smooth
# shared by the classes, `shared`, has one); te() and t2() terms have one
# per margin. The estimates maximize the penalized log-likelihood
#   l_p(theta) = l(theta) - sum_j lambda_j beta' S_j beta / 2:
# the GLS step of ECM solves (A + S_lambda) beta = b (penalized
# conditional maximization, so ECM increases l_p), and polishing maximizes
# l_p directly. The smoothing parameters are chosen by the generalized
# Fellner-Schall update of Wood and Fasiolo (2017),
#   lambda_j <- lambda_j (tr(S_lambda^- S_j) - tr(V S_j)) / beta' S_j beta,
# V = (H + S_lambda)^{-1}, H the observed information, alternated with
# refits until the log smoothing parameters change by less than 0.01. The
# covariance of the estimates is the Bayesian V, and the effective degrees
# of freedom are diag(V H).

.fsur_smooth_specials <- c("s", "te", "ti", "t2")

# Does a formula have smooth terms?
.fsur_has_smooth <- function(f) {
  if (!inherits(f, "formula")) return(FALSE)
  tt <- tryCatch(stats::terms(f, specials = .fsur_smooth_specials),
                 error = function(e) NULL)
  !is.null(tt) && length(unlist(attr(tt, "specials"))) > 0L
}

.fsur_need_mgcv <- function() {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Smooth terms (s(), te(), ti(), t2()) need the mgcv package, ",
         "which builds their bases. Install it with ",
         "install.packages(\"mgcv\").", call. = FALSE)
  }
}

# The parametric part of a formula with smooth terms, the formula of all
# its variables, and the smooth specifications.
.fsur_smooth_split <- function(f) {
  .fsur_need_mgcv()
  ig <- mgcv::interpret.gam(f)
  pf <- ig$pf
  fake <- ig$fake.formula
  environment(pf) <- environment(fake) <- environment(f)
  list(pf = pf, fake = fake, specs = ig$smooth.spec)
}

# A formula whose variables can be evaluated by model.frame(): smooth
# terms replaced by their variables.
.fsur_plain_formula <- function(f) {
  if (.fsur_has_smooth(f)) .fsur_smooth_split(f)$fake else f
}

# Model frame and matrix of an equation formula with smooth terms: the
# parametric columns, then the basis of each smooth, built by
# mgcv::smoothCon() with the identifiability constraints absorbed and the
# penalties scaled (as mgcv::gam() does). The smooth objects are kept
# (without their training basis) to rebuild the basis on new data with
# mgcv::PredictMat().
.fsur_smooth_design <- function(f, dk) {
  sp <- .fsur_smooth_split(f)
  mf <- stats::model.frame(sp$pf, dk, drop.unused.levels = TRUE,
                           na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  Xp <- .fsur_tv_finish(stats::model.matrix(tt, mf), tt)
  p_terms <- c("(Intercept)", attr(tt, "term.labels"))[
    attr(Xp, "assign") + 1L]
  # Variables that are expressions, as log(x): evaluated here in the
  # formula's environment, in columns named by them, which mgcv uses as
  # they are (it would look for the functions in its own environment)
  dk <- .fsur_smooth_eval_cols(dk, sp$specs, environment(f))
  sms <- unlist(lapply(sp$specs, function(s)
    mgcv::smoothCon(s, data = dk, absorb.cons = TRUE,
                    scale.penalty = TRUE)), recursive = FALSE)
  X <- Xp
  col_terms <- p_terms
  info <- vector("list", length(sms))
  for (j in seq_along(sms)) {
    sm <- sms[[j]]
    Xs <- sm$X
    cols <- paste0(sm$label, ".", seq_len(ncol(Xs)))
    colnames(Xs) <- cols
    X <- cbind(X, Xs)
    col_terms <- c(col_terms, rep(sm$label, ncol(Xs)))
    vars <- sm$term
    # A variable can be an expression, as log(x): its values decide the
    # range of the smoothest() grid
    ranges <- lapply(vars, function(v) {
      x <- .fsur_smooth_var(v, dk, environment(f))
      if (is.numeric(x)) range(x[is.finite(x)])
    })
    names(ranges) <- vars
    sm$X <- NULL
    # R with R'R = X'X (the smooth's values at the data are X b, whose
    # covariance the smooth test uses)
    ev <- eigen(crossprod(Xs), symmetric = TRUE)
    Rx <- sqrt(pmax(ev$values, 0)) * t(ev$vectors)
    info[[j]] <- list(smooth = sm, label = sm$label, columns = cols,
                      S = sm$S, vars = vars, by = sm$by,
                      by_level = sm$by.level, ranges = ranges, R = Rx)
  }
  attr(X, "contrasts") <- attr(Xp, "contrasts")
  list(mf = mf, terms = tt, X = X, column_terms = col_terms,
       smooths = info)
}

# The values in `data` of a smooth's variable `v`, a name or an expression
# such as log(x) or qlogis(x) (a column of that name first, as mgcv's
# get.var() does), evaluated with the environment of the formula `env`
# as enclosure (so functions of stats or the user's are found); NULL if it
# cannot be evaluated.
.fsur_smooth_var <- function(v, data, env = globalenv()) {
  x <- data[[v]]
  if (is.null(x)) {
    x <- tryCatch(eval(str2lang(v), data, enclos = env %||% globalenv()),
                  error = function(e) NULL)
  }
  x
}

# `data` with a column for each variable of the smooth specifications
# `specs` that is an expression (as log(x)), named by it and evaluated with
# the enclosure `env`; expressions that cannot be evaluated are left to
# mgcv.
.fsur_smooth_eval_cols <- function(data, specs, env) {
  vars <- unique(unlist(lapply(specs, function(s)
    c(s$term, if (!identical(s$by, "NA")) s$by))))
  for (v in setdiff(vars, names(data))) {
    x <- .fsur_smooth_var(v, data, env)
    if (!is.null(x)) data[[v]] <- x
  }
  data
}

# The basis of a smooth on new data (NA rows where its variables, or the
# expressions of them, are missing or not finite); `env` is the
# environment of the equation's formula.
.fsur_smooth_basis <- function(si, newdata, env = globalenv()) {
  vars <- c(si$vars, if (!identical(si$by, "NA")) si$by)
  need <- unlist(lapply(vars, function(v) {
    if (v %in% names(newdata)) character(0) else all.vars(str2lang(v))
  }))
  miss <- setdiff(need, names(newdata))
  if (length(miss)) {
    stop("`newdata` lacks the variable(s) ", toString(unique(miss)),
         " of the smooth ", si$label, ".", call. = FALSE)
  }
  ok <- rep(TRUE, nrow(newdata))
  for (v in vars) {
    x <- .fsur_smooth_var(v, newdata, env)
    if (is.null(x)) {
      stop("Cannot evaluate `", v, "` of the smooth ", si$label,
           " in `newdata`.", call. = FALSE)
    }
    ok <- ok & if (is.numeric(x)) is.finite(x) else !is.na(x)
    newdata[[v]] <- x
  }
  X <- matrix(NA_real_, nrow(newdata), length(si$columns),
              dimnames = list(NULL, si$columns))
  if (any(ok)) {
    X[ok, ] <- mgcv::PredictMat(si$smooth,
                                newdata[ok, , drop = FALSE])
  }
  X
}

# Smooth terms are available in the equation formulas (and class_formula)
# only.
.fsur_smooth_check_settings <- function(a, st) {
  others <- list(membership = st$membership, cw_formula = st$cw_formula)
  others <- c(others, st$mem_forms, st$rpar$forms, list(st$rpar$het))
  bad <- vapply(others, .fsur_has_smooth, logical(1))
  if (any(bad)) {
    stop("Smooth terms (s(), te(), ti(), t2()) are available in the ",
         "equation formulas and `class_formula` only, not in the ",
         "membership, cw_formula, rpar_formula or het_var_formula ",
         "formulas.", call. = FALSE)
  }
  eq_forms <- c(st$equations, unlist(st$class_forms, recursive = FALSE))
  has <- any(vapply(eq_forms, .fsur_has_smooth, logical(1)))
  if (!has) {
    if (!is.null(a[["sp"]])) {
      warning("`sp` is used only with smooth terms; it was ignored.",
              call. = FALSE)
    }
    return(FALSE)
  }
  .fsur_need_mgcv()
  if (st$stderr == "boot") {
    stop("Bootstrap standard errors are not available with smooth terms ",
         "(the smoothing parameters would have to be re-estimated in each ",
         "replicate). Use stderr = \"normal\" (the Bayesian covariance) or ",
         "\"robust\".", call. = FALSE)
  }
  TRUE
}

# ---- Penalty -----------------------------------------------------------------

# The penalties of a problem: one block per smooth (per class, or one for
# a smooth shared by the classes), with the positions of its coefficients
# in the full coefficient vector (map$full), its penalty matrices and the
# indices of their smoothing parameters. `sp` (NULL: estimated from 1) is
# the user's smoothing parameters, one value or one per penalty.
.fsur_pen_setup <- function(design, map, labels, sp = NULL) {
  blocks <- list()
  sp_names <- character(0)
  seen <- character(0)
  first <- list()
  lab <- gsub(" ", "", labels)
  for (k in seq_along(design$info)) {
    for (m in seq_along(design$info[[k]])) {
      inf <- design$info[[k]][[m]]
      if (!length(inf$smooths)) next
      fk <- map$full_idx[[k]][[m]]
      for (si in inf$smooths) {
        idx <- fk[match(si$columns, map$full$column[fk])]
        shared <- isTRUE(map$full$shared[idx[1L]])
        eq <- map$eq_names[m]
        key <- paste0(if (shared) "Shared" else lab[k], ":", eq, ":",
                      si$label)
        Xs <- design$X[[k]][[m]][, si$columns, drop = FALSE]
        if (key %in% seen) {
          # A shared smooth has one set of coefficients and one penalty,
          # so every class must build the same basis (the same label does
          # not ensure it: s(x, k = 5) and s(x, k = 7))
          prev <- first[[key]]
          same <- identical(si$columns, prev$si$columns) &&
            length(si$S) == length(prev$si$S) &&
            all(mapply(function(a, b) isTRUE(all.equal(a, b)), si$S,
                       prev$si$S)) &&
            isTRUE(all.equal(unname(Xs), unname(prev$X)))
          if (!same) {
            stop("`shared`: the smooth ", si$label, " of equation `", eq,
                 "` has a different basis in ", labels[k], " than in ",
                 labels[prev$k], " (its specification differs between ",
                 "the formulas). A shared smooth needs the same ",
                 "specification (k, bs, by, ...) in every class: make ",
                 "them identical, or remove it from `shared`.",
                 call. = FALSE)
          }
          next
        }
        seen <- c(seen, key)
        first[[key]] <- list(si = si, X = Xs, k = k)
        nr <- length(si$S)
        nm <- if (nr == 1L) key else paste0(key, ":", seq_len(nr))
        blocks[[length(blocks) + 1L]] <- list(
          idx = idx, S = si$S, sp = length(sp_names) + seq_len(nr),
          name = key, label = si$label, equation = eq,
          component = if (shared) NA_integer_ else k, info = si,
          class = if (shared) "Shared" else labels[k],
          rank = sum(si$smooth$rank), k = length(idx))
        sp_names <- c(sp_names, nm)
      }
    }
  }
  if (!length(blocks)) return(NULL)
  n_sp <- length(sp_names)
  estimate <- is.null(sp)
  if (estimate) {
    # Restrictions on smooth coefficients turn the penalty into B' S B in
    # the free coordinates, while the Fellner-Schall update uses the
    # blocks' own S_j and |S_lambda|_+, so it would not maximize the
    # marginal likelihood of the restricted model
    rg <- map$natural_table$restricted[map$g_index]
    hit <- vapply(blocks, function(b) any(rg[b$idx]), logical(1))
    if (any(hit)) {
      stop("Estimated smoothing parameters (sp = NULL) are not available ",
           "when `restrictions` involve the coefficients of a smooth (",
           toString(vapply(blocks[hit], `[[`, character(1), "name")),
           "). Give fixed smoothing parameters with `sp`, or restrict ",
           "other coefficients.", call. = FALSE)
    }
    sp <- rep(1, n_sp)
  } else {
    if (!is.numeric(sp) || anyNA(sp) || any(!is.finite(sp)) ||
        any(sp < 0) || !length(sp) %in% c(1L, n_sp)) {
      stop("`sp` must be NULL (estimated) or non-negative smoothing ",
           "parameters: one value, or ", n_sp, " (one per penalty: ",
           toString(sp_names), ").", call. = FALSE)
    }
    if (!is.null(names(sp)) && length(sp) == n_sp) {
      if (!setequal(names(sp), sp_names)) {
        stop("The names of `sp` must be ", toString(sp_names), ".",
             call. = FALSE)
      }
      sp <- sp[sp_names]
    }
    sp <- rep(as.numeric(sp), length.out = n_sp)
  }
  names(sp) <- sp_names
  pen <- list(blocks = blocks, sp_names = sp_names, estimate = estimate,
              P = nrow(map$full))
  .fsur_pen_set(pen, sp)
}

# Set the smoothing parameters (and the full penalty matrix).
.fsur_pen_set <- function(pen, sp) {
  pen$sp <- stats::setNames(as.numeric(sp), pen$sp_names)
  S <- matrix(0, pen$P, pen$P)
  for (b in pen$blocks) {
    S[b$idx, b$idx] <- S[b$idx, b$idx] + .fsur_pen_block(b, pen$sp)
  }
  pen$Sfull <- S
  pen
}

# lambda-weighted penalty matrix of a block.
.fsur_pen_block <- function(b, sp) {
  Reduce(`+`, lapply(seq_along(b$S), function(r) sp[b$sp[r]] * b$S[[r]]))
}

# The penalty and its gradient and Hessian in theta: the quadratic
# penalty of smooth terms plus the L1 penalty of `penalty` (R/lasso.R),
# whose gradient is taken at nonzero coefficients (and is zero at zero)
# and whose Hessian is zero.
.fsur_pen_value <- function(theta, prob) {
  out <- .fsur_lasso_value(theta, prob)
  if (is.null(prob$pen)) return(out)
  bf <- .fsur_beta_full(theta, prob$map)
  out + 0.5 * sum(bf * drop(prob$pen$Sfull %*% bf))
}

.fsur_pen_grad <- function(theta, prob) {
  g <- .fsur_lasso_grad(theta, prob)
  if (is.null(prob$pen)) return(g)
  map <- prob$map
  gf <- drop(prob$pen$Sfull %*% .fsur_beta_full(theta, map))
  g[map$reg_theta] <- g[map$reg_theta] +
    if (map$simple) gf else drop(crossprod(map$B, gf))
  g
}

.fsur_pen_hess <- function(prob, S = prob$pen$Sfull) {
  map <- prob$map
  p <- length(map$names)
  H <- matrix(0, p, p, dimnames = list(map$names, map$names))
  if (is.null(S)) return(H)
  H[map$reg_theta, map$reg_theta] <- if (map$simple) S else
    crossprod(map$B, S %*% map$B)
  H
}

# The objective maximized: the log-likelihood, penalized when the model has
# smooth terms or `penalty`; its gradient and Hessian.
.fsur_objective <- function(theta, prob) {
  ll <- .fsur_loglik(theta, prob)
  if ((is.null(prob$pen) && is.null(prob$lasso)) || !is.finite(ll)) {
    return(ll)
  }
  ll - .fsur_pen_value(theta, prob)
}

.fsur_obj_gradient <- function(theta, prob) {
  g <- .fsur_gradient(theta, prob)
  if (is.null(prob$pen) && is.null(prob$lasso)) g else
    g - .fsur_pen_grad(theta, prob)
}

.fsur_obj_hessian <- function(theta, prob, method) {
  H <- .fsur_hessian(theta, prob, method)
  if (is.null(prob$pen)) H else H - .fsur_pen_hess(prob)
}

# log of the product of the positive eigenvalues of a symmetric matrix.
.fsur_logpdet <- function(A, tol = 1e-10) {
  ev <- eigen((A + t(A)) / 2, symmetric = TRUE, only.values = TRUE)$values
  sum(log(ev[ev > tol * max(abs(ev), 1e-300)]))
}

# Moore-Penrose inverse of a symmetric positive semi-definite matrix.
.fsur_pinv_sym <- function(A, tol = 1e-10) {
  ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
  keep <- ev$values > tol * max(abs(ev$values), 1e-300)
  U <- ev$vectors[, keep, drop = FALSE]
  U %*% (t(U) / ev$values[keep])
}

# Covariance of the full coefficients from the covariance of theta.
.fsur_full_cov <- function(V, map) {
  Vr <- V[map$reg_theta, map$reg_theta, drop = FALSE]
  if (map$simple) Vr else map$B %*% Vr %*% t(map$B)
}

# ---- Smoothing parameters ----------------------------------------------------

# Fellner-Schall iterations (Wood and Fasiolo 2017): update the smoothing
# parameters from the current fit, refit (ECM, then polishing) from the
# current estimates, and repeat. The updates increase the Laplace
# approximation of the marginal likelihood,
#   l_p - log|H + S_lambda| / 2 + log|S_lambda|_+ / 2
# (|.|_+ the product of the positive eigenvalues); the iterations stop
# when the log smoothing parameters change by less than `tol` or that
# criterion by less than 1e-7 (|criterion| + 1) (a smoothing parameter
# that tends to infinity, for a smooth that is linear, never settles), at
# most `maxit` updates. Returns the fit and the problem with the final
# smoothing parameters.
.fsur_fs_loop <- function(theta, prob, st, pol, run, maxit = 50L,
                          tol = 0.01) {
  control <- st$control
  map <- prob$map
  converged <- FALSE
  it <- 0L
  change <- Inf
  laml_old <- NA_real_
  repeat {
    pen <- prob$pen
    H <- .fsur_hessian(theta, prob, control$hessian_method)
    Hp <- -H + .fsur_pen_hess(prob)
    laml <- .fsur_objective(theta, prob) - 0.5 * .fsur_logpdet(Hp) +
      0.5 * sum(vapply(pen$blocks, function(b)
        .fsur_logpdet(.fsur_pen_block(b, pen$sp)), numeric(1)))
    if (st$verbose && it > 0L) {
      message(sprintf(paste0("Smoothing parameters, iteration %d: ",
                             "criterion %.6f, largest change in log(sp) ",
                             "%.3g"), it, laml, change))
    }
    if (change < tol || (is.finite(laml_old) &&
                         abs(laml - laml_old) < 1e-7 * (abs(laml) + 1))) {
      converged <- TRUE
      break
    }
    if (it >= maxit) break
    it <- it + 1L
    laml_old <- laml
    Vb <- .fsur_pinv_sym(Hp)
    Vf <- .fsur_full_cov(Vb, map)
    bf <- .fsur_beta_full(theta, map)
    sp <- pen$sp
    for (b in pen$blocks) {
      Sl_inv <- .fsur_pinv_sym(.fsur_pen_block(b, pen$sp))
      bb <- bf[b$idx]
      for (r in seq_along(b$S)) {
        j <- b$sp[r]
        Sr <- b$S[[r]]
        num <- sum(Sl_inv * Sr) - sum(Vf[b$idx, b$idx] * Sr)
        den <- sum(bb * drop(Sr %*% bb))
        sp[j] <- if (den <= 1e-12 * (sum(bb^2) + 1e-300)) {
          pen$sp[j] * 10
        } else if (num > 0) {
          pen$sp[j] * num / den
        } else {
          pen$sp[j] / 10
        }
      }
    }
    sp <- pmin(pmax(sp, 1e-8), 1e10)
    change <- max(abs(log(sp) - log(pmax(pen$sp, 1e-8))))
    prob$pen <- .fsur_pen_set(pen, sp)
    if (control$algorithm == "ecm") {
      run <- .fsur_ecm(theta, prob, control, control$em_maxit)
      if (run$status %in% c("degenerate", "error")) {
        stop("The refit with updated smoothing parameters ended ",
             run$status, ". Try fixed smoothing parameters (`sp`).",
             call. = FALSE)
      }
      theta <- run$theta
    }
    pol <- .fsur_polish(theta, prob, control)
    theta <- pol$theta
  }
  if (!converged) {
    warning("The smoothing parameters did not converge in ", maxit,
            " Fellner-Schall iterations.", call. = FALSE)
  }
  list(theta = theta, prob = prob, pol = pol, run = run, iterations = it,
       converged = converged)
}

# ---- Inference ---------------------------------------------------------------

# Effective degrees of freedom (diag(V H), V the Bayesian covariance) and
# the table of the smooth terms: per smooth its class, equation, basis
# dimension, EDF, smoothing parameter(s) and a Wald test of f = 0 (Wood
# 2013, integer-rank case): with f = X b the smooth at the data and
# R'R = X'X, T = (R b)' (R V_b R')^{r-} (R b), the rank-r pseudo-inverse
# keeping the r largest eigenvalues, r the EDF rounded, on r degrees of
# freedom.
.fsur_smooth_inference <- function(theta, prob, H, V_bayes, V_theta) {
  pen <- prob$pen
  map <- prob$map
  edf_theta <- diag(V_bayes %*% (-H))
  names(edf_theta) <- map$names
  Vf <- .fsur_full_cov(V_theta, map)
  bf <- .fsur_beta_full(theta, map)
  rows <- lapply(pen$blocks, function(b) {
    ti <- if (map$simple) map$reg_theta[b$idx] else
      map$reg_theta[colSums(abs(map$B[b$idx, , drop = FALSE])) > 0]
    edf <- sum(edf_theta[ti])
    Rx <- b$info$R
    bb <- drop(Rx %*% bf[b$idx])
    Vb <- Rx %*% Vf[b$idx, b$idx, drop = FALSE] %*% t(Rx)
    stat <- df_t <- p <- NA_real_
    if (all(is.finite(Vb))) {
      r <- max(1L, min(round(edf), b$k))
      ev <- eigen((Vb + t(Vb)) / 2, symmetric = TRUE)
      r <- min(r, sum(ev$values > 1e-12 * max(ev$values)))
      if (r >= 1L) {
        z <- drop(crossprod(ev$vectors[, seq_len(r), drop = FALSE], bb))
        stat <- sum(z^2 / ev$values[seq_len(r)])
        df_t <- r
        p <- stats::pchisq(stat, r, lower.tail = FALSE)
      }
    }
    data.frame(smooth = b$name, class = b$class, equation = b$equation,
               term = b$label, k = b$k, edf = edf,
               lambda = paste(signif(pen$sp[b$sp], 4), collapse = ", "),
               Chi.sq = stat, df = df_t, p.value = p,
               stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  rownames(table) <- NULL
  list(table = table, edf = edf_theta, edf_total = sum(edf_theta),
       sp = pen$sp)
}

#' Estimated smooth functions
#'
#' Evaluates the smooth terms (`s()`, `te()`, `ti()`, `t2()`) of a model
#' fitted by [lcsur()] or [mixsur()] on a grid of their variables, with
#' pointwise and simultaneous confidence bands.
#'
#' Each smooth is evaluated without the intercept of its equation (the
#' bases are centered), on `n` equally spaced values of its variable (a
#' grid of about `n` points for a smooth of several variables). A smooth
#' of an expression, as `s(log(x))`, is evaluated on a grid of the
#' expression's values, in a column named by it (`log(x)`). A smooth
#' with a factor `by` variable is evaluated for its level; with a numeric
#' `by` variable, at `by = 1`. The pointwise bands are
#' estimate \eqn{\pm z_{(1+level)/2}} SE; the simultaneous bands use the
#' critical value of the maximum absolute standardized deviation over the
#' grid, simulated from the normal approximation of the coefficients
#' \insertCite{ruppert2003}{flexSUR}. The covariance is that of the fit
#' (the Bayesian covariance with `stderr = "normal"`). Bootstrap standard
#' errors are not available with smooth terms, because the smoothing
#' parameters would have to be re-estimated in every replicate, so the
#' bands do not account for the uncertainty of the smoothing parameters.
#'
#' @param object a model fitted by [lcsur()] or [mixsur()] with smooth
#'   terms.
#' @param term `NULL` (all smooths) or the labels (as `"s(x1)"`) or full
#'   names (as `"Class1:y1:s(x1)"`, see `summary()`) of the smooths.
#' @param n number of grid points.
#' @param level confidence level of the bands.
#' @param nsim number of simulated draws for the simultaneous bands.
#' @param seed seed of those draws (`NULL`: one drawn from the current
#'   stream, which is left unchanged); recorded in the result.
#' @param ... not used.
#' @returns A tibble with one row per smooth and grid point: `smooth`,
#'   `class`, `equation`, `term`, a column per variable of the smooths
#'   (`NA` for the variables of other smooths), `estimate`, `std.error`,
#'   `conf.low`, `conf.high` (pointwise) and `conf.low.sim`,
#'   `conf.high.sim` (simultaneous). The seed is attribute `seed`.
#' @references
#' \insertAllCited{}
#' @seealso [lcsur()], [summary.fsur()]
#' @examples
#' \donttest{
#' if (requireNamespace("mgcv", quietly = TRUE)) {
#'   d <- nhts_travel[nhts_travel$household <= 300, ]
#'   fit <- lcsur(list(log_miles ~ worker + s(age, k = 5),
#'                     log_minutes ~ worker),
#'                d, classes = 1, group_var = "household")
#'   head(smoothest(fit, seed = 1))
#' }
#' }
#' @export
smoothest.fsur <- function(object, term = NULL, n = 100L, level = 0.95,
                           nsim = 10000L, seed = NULL, ...) {
  if (!inherits(object, "fsur")) {
    stop("`object` must be a model fitted by lcsur() or mixsur().",
         call. = FALSE)
  }
  sm <- object$smooth
  if (is.null(sm)) {
    stop("The model has no smooth terms.", call. = FALSE)
  }
  .fsur_need_mgcv()
  n <- .fsur_whole(n, "n", 2)
  nsim <- .fsur_whole(nsim, "nsim", 10)
  level <- .fsur_pos(level, "level", 1)
  blocks <- sm$blocks
  if (!is.null(term)) {
    keep <- vapply(blocks, function(b) b$label %in% term ||
                     b$name %in% term, logical(1))
    if (!any(keep)) {
      stop("`term` matches no smooth; the smooths are ",
           toString(unique(vapply(blocks, `[[`, character(1), "name"))),
           ".", call. = FALSE)
    }
    blocks <- blocks[keep]
  }
  pmap <- object$model$pmap
  theta <- object$model$theta
  bf <- .fsur_beta_full(theta, pmap)
  Vf <- .fsur_full_cov(object$model$vcov_theta, pmap)
  seed <- .fsur_master_seed(seed)
  seeds <- .fsur_child_seeds(seed, length(blocks))
  z <- stats::qnorm((1 + level) / 2)
  out <- lapply(seq_along(blocks), function(i) {
    b <- blocks[[i]]
    si <- b$info
    d <- length(si$vars)
    ng <- if (d == 1L) n else ceiling(n^(1 / d))
    grid <- lapply(si$vars, function(v) {
      r <- si$ranges[[v]]
      if (is.null(r)) {
        stop("Cannot build a grid for the non-numeric variable `", v,
             "` of ", si$label, ".", call. = FALSE)
      }
      seq(r[1L], r[2L], length.out = ng)
    })
    names(grid) <- si$vars
    nd <- expand.grid(grid, KEEP.OUT.ATTRS = FALSE)
    # A factor by variable: its level as a factor (mgcv::PredictMat()
    # takes numeric or factor variables only); a numeric one: 1
    if (!identical(si$by, "NA")) {
      nd[[si$by]] <- if (is.null(si$by_level)) 1 else
        factor(rep(si$by_level, nrow(nd)))
    }
    X <- mgcv::PredictMat(si$smooth, nd)
    beta <- bf[b$idx]
    Vb <- Vf[b$idx, b$idx, drop = FALSE]
    est <- drop(X %*% beta)
    se <- sqrt(pmax(rowSums((X %*% Vb) * X), 0))
    crit <- NA_real_
    if (all(is.finite(Vb))) {
      ev <- eigen((Vb + t(Vb)) / 2, symmetric = TRUE)
      R <- ev$vectors %*% (sqrt(pmax(ev$values, 0)) * t(ev$vectors))
      dev <- .fsur_with_seed(seeds[i], {
        Z <- matrix(stats::rnorm(ncol(R) * nsim), ncol(R), nsim)
        X %*% (R %*% Z)
      })
      mx <- apply(abs(dev) / pmax(se, 1e-300), 2L, max)
      crit <- stats::quantile(mx, level, names = FALSE)
    }
    res <- data.frame(smooth = b$name, class = b$class,
                      equation = b$equation, term = b$label,
                      stringsAsFactors = FALSE)[rep(1L, nrow(nd)), ]
    res <- cbind(res, nd[si$vars])
    res$estimate <- est
    res$std.error <- se
    res$conf.low <- est - z * se
    res$conf.high <- est + z * se
    res$conf.low.sim <- est - crit * se
    res$conf.high.sim <- est + crit * se
    res
  })
  vars <- unique(unlist(lapply(out, function(x)
    setdiff(names(x), c("smooth", "class", "equation", "term", "estimate",
                        "std.error", "conf.low", "conf.high",
                        "conf.low.sim", "conf.high.sim")))))
  out <- lapply(out, function(x) {
    for (v in setdiff(vars, names(x))) x[[v]] <- NA_real_
    x[c("smooth", "class", "equation", "term", vars, "estimate",
        "std.error", "conf.low", "conf.high", "conf.low.sim",
        "conf.high.sim")]
  })
  res <- tibble::as_tibble(do.call(rbind, out))
  attr(res, "seed") <- seed
  res
}
