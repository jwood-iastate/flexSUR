# S3 methods for fitted latent class SUR models (class "fsur").

.fsur_block_index <- function(object, block) {
  block <- match.arg(block, c("all", "regression", "membership",
                              "covariance", "rpar", "hetvar", "tail",
                              "cw", "ar", "skew"))
  tab <- object$model$natural_map
  if (block == "all") seq_len(nrow(tab)) else which(tab$block == block)
}

#' Coefficients, covariance matrices and fit measures of LC-SUR models
#'
#' Methods for fitted [lcsur()] and [mixsur()] models.
#'
#' `coef()` returns the regression coefficients, then the membership logit
#' coefficients, then the variances and covariances of the errors
#' (`Component<k>:Sigma:<eq_a>:<eq_b>`, or `Common:Sigma:...` when they are
#' equal across components), all on their natural scale, then the scales
#' of the random parameters (`Component<k>:SD:<eq>:<column>` or
#' `Component<k>:Chol:...`; see [lcsur()] and [rpar_summary()]), which are
#' their own natural scale, and the coefficients of the heterogeneity in
#' those scales (`Component<k>:HetVar:<column>`, with `het_var_formula`),
#' or the tail parameters of heavy-tailed classes (`Component<k>:alpha`
#' and `Component<k>:eta` with `family = "cn"`, `Component<k>:df` with
#' `family = "t"`), or the autocorrelations of the errors
#' (`Component<k>:rho:<eq>`, with `time_var`). `vcov()` matches
#' `coef()`; the covariance parameters are estimated on the log-Cholesky
#' scale, and their covariances come from the delta method (or directly
#' from the bootstrap replicates with `stderr = "boot"`).
#'
#' @param object a fitted model from [lcsur()] or [mixsur()].
#' @param block which parameters: `"all"` (default), `"regression"`,
#'   `"membership"`, `"covariance"`, `"rpar"` (random-parameter scales),
#'   `"hetvar"` (heterogeneity in those scales), `"tail"` (tail
#'   parameters, with `family = "cn"`, `"t"` or `"st"`), `"cw"`
#'   (cluster-weighted covariates), `"ar"` (autocorrelations, with
#'   `time_var`) or `"skew"` (skewness, with `family = "sn"` or `"st"`).
#' @param type for `vcov()`: `NULL` (default) gives the covariance chosen at
#'   fit time (`stderr`); `"normal"` (inverse observed information),
#'   `"robust"` and `"cluster"` recompute it from the stored scores without
#'   refitting. For `sigma()`: `"covariance"` (default) or `"correlation"`.
#' @param cluster for `type = "cluster"`: the clusters, as in [lcsur()]
#'   (by default those used in the fit).
#' @param ... not used.
#'
#' @returns `coef()`: a named numeric vector. `vcov()`: a matrix with the
#'   names of `coef()`. `logLik()`: a `logLik` object with attributes `df`
#'   and `nobs` (the sample size of `BIC()`: the number of units, or with
#'   frequency weights their total, or with sampling weights the number of
#'   units with a positive weight). `nobs()`: the number of independent
#'   units (rows, or panels with `group_var`) in the data used. `sigma()`: a
#'   list with one error covariance (or correlation) matrix per component.
#' @seealso [lcsur()], [estfun.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
#'              nhts_travel, classes = 1)
#' coef(fit, block = "covariance")
#' vcov(fit, type = "robust")
#' sigma(fit, type = "correlation")
#' logLik(fit)
#' AIC(fit)
#' @name fsur-methods
NULL

#' @rdname fsur-methods
#' @export
coef.fsur <- function(object, block = "all", ...) {
  object$coefficients[.fsur_block_index(object, block)]
}

#' @rdname fsur-methods
#' @export
vcov.fsur <- function(object, block = "all", type = NULL, cluster = NULL,
                      ...) {
  i <- .fsur_block_index(object, block)
  if (is.null(type)) return(object$vcov[i, i, drop = FALSE])
  if (identical(type, "clustered")) type <- "cluster"
  type <- match.arg(type, c("normal", "robust", "cluster"))
  m <- object$model
  cf <- m$cluster
  if (type == "cluster") {
    if (!is.null(cluster)) {
      cf <- .fsur_unit_clusters(
        .fsur_cluster_frame(cluster, m$data, m$rows),
        list(panel = isTRUE(m$panel), G = m$n_units, unit = m$unit))
    } else if (is.null(cf)) {
      stop("`type = \"cluster\"` needs `cluster` (the model was not fitted ",
           "with cluster-robust standard errors).", call. = FALSE)
    }
  }
  if (type != "normal" && anyNA(m$bread_theta)) {
    warning("The observed information is not positive definite; the ",
            "covariance is NA.", call. = FALSE)
  }
  Vt <- .fsur_vcov_theta(type, m$bread_theta, m$scores, cf, m$weights,
                         m$weight_type %||% "frequency")
  n_cl <- attr(Vt, "n_clusters")
  V <- .fsur_delta(Vt, m$jacobian)[i, i, drop = FALSE]
  attr(V, "n_clusters") <- n_cl
  V
}

#' @rdname fsur-methods
#' @export
logLik.fsur <- function(object, ...) {
  # The sample size of BIC(): the units the frequency weights stand for
  # (the units with a positive weight with sampling weights)
  structure(object$loglik, df = object$df,
            nobs = object$model$n_bic %||% object$nobs, class = "logLik")
}

#' @rdname fsur-methods
#' @export
nobs.fsur <- function(object, ...) object$nobs

#' @rdname fsur-methods
#' @importFrom stats sigma
#' @export
sigma.fsur <- function(object, type = c("covariance", "correlation"), ...) {
  type <- match.arg(type)
  S <- object$model$Sigma
  names(S) <- object$model$spec$labels
  if (type == "correlation") S <- lapply(S, stats::cov2cor)
  S
}

# The sample in words: "200 units", "150 units (600 rows)", with the
# weights if any.
.fsur_sample_text <- function(x) {
  m <- x$model
  out <- paste0(x$nobs, " units")
  if (isTRUE(m$panel)) out <- paste0(out, " (", m$n, " rows)")
  if (isTRUE(m$weighted)) out <- paste0(out, ", ", m$weight_type, " weights")
  if (isTRUE(m$n_missing > 0)) {
    out <- paste0(out, ", ", m$n_missing, " missing response",
                  if (m$n_missing > 1) "s", " (MAR)")
  }
  out
}

#' @export
print.fsur <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  sp <- x$model$spec
  noun <- if (sp$vocabulary == "class") "class" else "component"
  cat(if (sp$vocabulary == "class") "Latent class" else "Finite mixture",
      "seemingly unrelated regression\n")
  cat("Call: ", paste(deparse(x$call, width.cutoff = 70L),
                      collapse = "\n  "), "\n", sep = "")
  plural <- if (noun == "class") "classes" else "components"
  cat(sp$K, " ", if (sp$K > 1L) plural else noun, ", ", sp$M,
      " equation", if (sp$M > 1L) "s" else "", ", covariance \"",
      sp$covariance, "\", ", .fsur_sample_text(x), "\n", sep = "")
  cat("Log-likelihood: ", format(x$loglik, digits = digits + 3L),
      " (df = ", x$df, ")   AIC: ", format(x$AIC, digits = digits + 3L),
      "   BIC: ", format(x$BIC, digits = digits + 3L), "\n", sep = "")
  sig <- sigma(x)
  for (k in seq_len(sp$K)) {
    cat("\n", sp$labels[k], if (sp$K > 1L) paste0(" (share ",
        format(x$class_sizes$prior_mean[k], digits = 3L), ")"), "\n",
        sep = "")
    for (m in seq_len(sp$M)) {
      cat("  Equation ", sp$eq_names[m], ":\n", sep = "")
      b <- x$model$beta[[k]][[m]]
      print(round(b, digits), ...)
    }
    om <- x$model$rpar$Omega[[k]]
    if (!is.null(om)) {
      cat("  Random-parameter SDs:\n")
      print(round(sqrt(diag(om)), digits), ...)
    }
    cat("  Error covariance:\n")
    print(round(sig[[k]], digits), ...)
  }
  cat("\nStandard errors: ", x$vcov_type, "\n", sep = "")
  if (!isTRUE(x$converged)) {
    cat("Warning: the estimation did not converge (see",
        "model$numerical).\n")
  }
  invisible(x)
}

#' Unit scores and bread for the sandwich package
#'
#' `estfun()` and `bread()` methods so that `sandwich::sandwich()` and
#' `sandwich::vcovCL()` work with fitted [lcsur()] models. Both are on the
#' natural scale of [coef()]: the unit scores of the internal log-Cholesky
#' parameters are transformed by the inverse Jacobian of the natural
#' parameters, so the sandwich matches the delta-method `vcov(type =
#' "robust")`.
#'
#' @param x a fitted model from [lcsur()] or [mixsur()].
#' @param ... not used.
#' @returns `estfun()`: a matrix of unit scores (units by parameters).
#'   `bread()`: the bread matrix, `n` times the inverse observed
#'   information.
#' @seealso [vcov.fsur()]
#' @examples
#' fit <- lcsur(list(w_food ~ log_exp, w_housing ~ log_exp), ce_budget,
#'              classes = 1)
#' if (requireNamespace("sandwich", quietly = TRUE)) {
#'   sandwich::sandwich(fit)
#' }
#' @name estfun.fsur
#' @exportS3Method sandwich::estfun
estfun.fsur <- function(x, ...) {
  m <- x$model
  # Unit scores of the natural parameters: U (J'J)^{-1} J', so that the
  # sandwich of estfun() and bread() equals J V J' even when restrictions
  # make J non-square
  J <- m$jacobian
  U <- m$scores
  # Frequency weights: a unit stands for w copies, so the meat is
  # sum w s s' and the scores are sqrt(w) s (see .fsur_meat())
  w <- m$weights
  if (!identical(m$weight_type, "sampling") && !is.null(w) &&
      any(w != 1)) {
    U <- U * ifelse(w > 0, 1 / sqrt(pmax(w, .Machine$double.xmin)), 0)
  }
  S <- t(J %*% solve(crossprod(J), t(U)))
  dimnames(S) <- list(NULL, rownames(m$jacobian))
  S
}

#' @rdname estfun.fsur
#' @exportS3Method sandwich::bread
bread.fsur <- function(x, ...) {
  m <- x$model
  B <- nrow(m$scores) * .fsur_delta(m$bread_theta, m$jacobian)
  B
}

#' Summary of an LC-SUR model
#'
#' Coefficient tables with standard errors, z statistics and p-values, the
#' error covariance and correlation matrices of each class, the membership
#' logit, fit statistics and a summary of the starts.
#'
#' The printed summary has, for each class, its label, its share (the mean
#' prior probability and the posterior share), flags for a small class and
#' for an error covariance at an eigenvalue bound, one coefficient table per
#' equation, and the error covariance and correlation matrices. Then come
#' the membership logit (log-odds of each class against the reference
#' class), the fit statistics and the number of starts that reached the
#' best log-likelihood. Warnings are listed at the end: small classes, an
#' observed information that is not positive definite, a design that is
#' rank deficient within a class, a covariance at an
#' eigenvalue bound, a ridge in the membership step, and non-convergence.
#' Variances and covariances get standard errors but no z tests, since a
#' test of a variance against zero is not standard. With random
#' parameters, each class also gets a table of their means and SDs (from
#' [rpar_summary()]) and, when they are correlated, their correlation
#' matrix; SDs at the boundary are flagged and listed in the warnings.
#'
#' @param object a fitted model from [lcsur()] or [mixsur()].
#' @param x a `summary.fsur` object.
#' @param digits number of significant digits to print.
#' @param ... not used.
#' @returns `summary()`: an object of class `summary.fsur`, a list with
#'   `call`, `coefficients` (a data frame with one row per parameter:
#'   `term`, `block`, `component`, `equation`, `variable`, `estimate`,
#'   `std.error`, `statistic`, `p.value`, `shared`, `dependent`, `zero`
#'   (set to zero by `penalty`, with no standard error)), `rows`
#'   (the rows of each class's equation tables), `classes` (the class
#'   sizes and
#'   flags), `Sigma` and `correlation` (lists by class), `fit`
#'   (log-likelihood, df, AIC, BIC, ICL, entropy, relative entropy, number
#'   of units), `starts` (number of starts and how many reached the best
#'   log-likelihood), `rpar` (the [rpar_summary()] of a model with random
#'   parameters, else `NULL`) and `rpar_info`, `lasso` (with `penalty`: the
#'   penalty, `lambda`, how it was chosen, the penalized coefficients, those
#'   set to zero and the path), `warnings`, `vcov_type`,
#'   `converged`, `reference` and the specification (`spec`). `print()`
#'   returns `x` invisibly.
#' @seealso [lcsur()], [coef.fsur()], [vcov.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' summary(fit)
#' @export
summary.fsur <- function(object, ...) {
  m <- object$model
  sp <- m$spec
  tab <- m$natural_map
  est <- object$coefficients
  v <- diag(object$vcov)
  se <- sqrt(pmax(v, 0))
  z <- est / se
  coefs <- data.frame(
    term = names(est), block = tab$block, component = tab$component,
    equation = tab$equation, variable = tab$term, estimate = unname(est),
    std.error = unname(se), statistic = unname(z),
    p.value = unname(2 * stats::pnorm(-abs(z))), shared = tab$shared,
    dependent = tab$dependent, stringsAsFactors = FALSE)
  cv <- coefs$block %in% c("covariance", "rpar", "tail") |
    grepl(":CW:Psi:", coefs$term, fixed = TRUE)
  coefs$statistic[cv] <- NA_real_
  coefs$p.value[cv] <- NA_real_
  # Coefficients set to zero by `penalty`: no standard error
  coefs$zero <- coefs$term %in% object$lasso$zero
  coefs[coefs$zero, c("std.error", "statistic", "p.value")] <- NA_real_
  # Rows of each class's equation tables: its own coefficients and the
  # shared ones of the terms it has
  full <- m$pmap$full
  # The basis coefficients of smooth terms are summarized by the smooth
  # table instead
  sm_terms <- unique(vapply(object$smooth$blocks, `[[`, character(1),
                            "label"))
  rows_by <- lapply(seq_len(sp$K), function(k) lapply(seq_len(sp$M),
    function(mm) {
      f <- full[full$component == k & full$m == mm &
                  !full$term %in% sm_terms, , drop = FALSE]
      key <- ifelse(f$shared, paste0("Shared:", f$equation, ":", f$column),
                    f$name)
      match(key, coefs$term)
    }))
  classes <- object$class_sizes
  at <- m$numerical$eig_at_bound
  classes$eig_at_bound <- if (length(at) == sp$K) at else rep(any(at), sp$K)
  st <- m$starts
  warn <- character(0)
  small <- classes$label[classes$small]
  if (length(small)) {
    warn <- c(warn, paste0(
      "Small ", if (sp$vocabulary == "class") "class(es)" else
        "component(s)", " (share below ", m$control$small_class, "): ",
      toString(small), "."))
  }
  if (!isTRUE(m$numerical$information_pd)) {
    warn <- c(warn, paste0("The observed information is not positive ",
                           "definite (flat directions involving ",
                           toString(m$numerical$offending), ")."))
  }
  if (length(m$numerical$rank_deficient)) {
    warn <- c(warn, paste0("Rank-deficient posterior-weighted design: ",
                           paste(m$numerical$rank_deficient,
                                 collapse = "; "), "."))
  }
  if (any(classes$eig_at_bound)) {
    warn <- c(warn, paste0("An error covariance is at an eigenvalue bound ",
                           "(see eig_min_rel and eig_max_rel in ",
                           "lcsur_control()): a constrained maximum."))
  }
  if (isTRUE(m$numerical$membership_ridge)) {
    warn <- c(warn, paste0("A ridge was added to the membership Hessian: ",
                           "the membership logit may be close to ",
                           "separation."))
  }
  rps <- NULL
  if (!is.null(m$rpar)) {
    rps <- rpar_summary(object)
    b <- rps$terms[rps$terms$at_boundary, , drop = FALSE]
    if (nrow(b)) {
      warn <- c(warn, paste0(
        "Random parameter(s) at the boundary (SD near zero; their ",
        "standard errors are unreliable): ",
        toString(paste0(b$label, " ", b$equation, ":", b$term)), "."))
    }
  }
  if (identical(m$weight_type, "sampling") && isTRUE(m$weighted)) {
    warn <- c(warn, paste0("Sampling weights: the log-likelihood is a ",
                           "pseudo-likelihood, so AIC, BIC, ICL and ",
                           "likelihood-ratio tests are not valid."))
  }
  if (!isTRUE(object$converged)) {
    warn <- c(warn, paste0("The estimation did not converge (status ",
                           m$numerical$ecm_status, ", max |gradient| ",
                           signif(m$numerical$max_gradient, 3), ")."))
  }
  out <- list(
    rows = rows_by,
    call = object$call, spec = sp, coefficients = coefs,
    classes = classes, Sigma = sigma(object), cw = m$cw,
    correlation = sigma(object, type = "correlation"),
    fit = c(logLik = object$loglik, df = object$df, AIC = object$AIC,
            BIC = object$BIC, ICL = object$ICL, entropy = object$entropy,
            relative_entropy = object$relative_entropy,
            nobs = object$nobs),
    starts = c(n_starts = nrow(st), reached_best = sum(st$reached_best)),
    sample = .fsur_sample_text(object), rpar = rps,
    smooth = if (!is.null(object$smooth)) {
      object$smooth[c("table", "sp", "estimated", "fs", "pen_loglik")]
    },
    lasso = if (!is.null(object$lasso)) {
      object$lasso[c("penalty", "lambda", "chosen", "penalized", "zero",
                     "path")]
    },
    rpar_info = if (!is.null(m$rpar)) m$rpar[intersect(
      c("engine", "correlated", "copula", "shared", "R", "draw_type",
        "draw_seed"),
      names(m$rpar))],
    warnings = warn, vcov_type = object$vcov_type,
    converged = object$converged, reference = sp$reference)
  class(out) <- "summary.fsur"
  out
}

#' @rdname summary.fsur
#' @export
print.summary.fsur <- function(x, digits = max(3L, getOption("digits") - 3L),
                               ...) {
  sp <- x$spec
  noun <- if (sp$vocabulary == "class") "class" else "component"
  plural <- if (noun == "class") "classes" else "components"
  cf <- x$coefficients
  ctab <- function(rows) {
    mat <- as.matrix(cf[rows, c("estimate", "std.error", "statistic",
                                "p.value")])
    lab <- cf$variable[rows]
    lab <- paste0(lab, ifelse(cf$shared[rows], " (shared)", ""),
                  ifelse(cf$dependent[rows], " (restricted)", ""),
                  ifelse(cf$zero[rows] %in% TRUE, " (zero)", ""))
    dimnames(mat) <- list(lab,
                          c("Estimate", "Std. Error", "z value",
                            "Pr(>|z|)"))
    stats::printCoefmat(mat, digits = digits, has.Pvalue = TRUE,
                        P.values = TRUE, na.print = "NA",
                        signif.legend = FALSE)
  }
  cat(if (noun == "class") "Latent class" else "Finite mixture",
      "seemingly unrelated regression\n")
  cat("Call: ", paste(deparse(x$call, width.cutoff = 70L),
                      collapse = "\n  "), "\n", sep = "")
  cat(sp$K, " ", if (sp$K > 1L) plural else noun, ", ", sp$M, " equation",
      if (sp$M > 1L) "s" else "", ", covariance \"", sp$covariance,
      "\", ", switch(sp$family %||% "normal",
                    cn = "contaminated-normal errors, ",
                    t = "multivariate-t errors, ",
                    sn = "skew-normal errors, ",
                    st = "skew-t errors, ", ""),
      if (!is.null(sp$time_var)) paste0("AR(1) errors over `",
                                        sp$time_var, "`, "),
      x$sample, "\n", sep = "")
  cat("Standard errors: ", x$vcov_type,
      if (!is.null(x$smooth) && x$vcov_type %in% c("hessian", "robust",
                                                   "cluster"))
        " (Bayesian covariance of the penalized fit)", "\n", sep = "")
  if (!is.null(x$smooth)) {
    fs <- x$smooth$fs
    cat("Smoothing parameters: ",
        if (isTRUE(x$smooth$estimated)) paste0(
          "estimated (Fellner-Schall, ", fs$iterations, " iteration",
          if (!identical(fs$iterations, 1L)) "s",
          if (!isTRUE(fs$converged)) ", not converged", ")") else "fixed",
        "; penalized log-likelihood ",
        format(x$smooth$pen_loglik, digits = digits + 3L), "\n", sep = "")
  }
  if (!is.null(x$lasso)) {
    la <- x$lasso
    cat(if (la$penalty == "adaptive") "Adaptive lasso" else "Lasso",
        " penalty: lambda = ", format(la$lambda, digits = digits),
        if (la$chosen == "BIC") paste0(" (lowest BIC of ", nrow(la$path),
                                       " values)"),
        "; ", length(la$zero), " of ", length(la$penalized),
        " penalized coefficients set to zero (standard errors given ",
        "the selection)\n", sep = "")
  }
  if (!is.null(x$rpar_info)) {
    ri <- x$rpar_info
    dn <- unique(x$rpar$terms$distribution)
    eng <- if (identical(ri$engine, "simulation")) {
      paste0("simulation engine (", ri$R, " ",
             switch(ri$draw_type, halton_shifted = "shifted Halton",
                    halton_scrambled = "scrambled Halton",
                    pseudo = "pseudo-random"),
             " draws per unit; simulated likelihood)")
    } else {
      "analytic engine (exact likelihood)"
    }
    cat("Random parameters: ", paste(dn, collapse = ", "), ", ",
        switch(ri$correlated, none = "uncorrelated",
               within = "correlated within equations",
               full = "correlated"),
        if (isTRUE(ri$copula)) " (Gaussian copula)",
        if (isTRUE(ri$shared)) ", shared scales", "; ", eng, "\n",
        sep = "")
  }
  for (k in seq_len(sp$K)) {
    cl <- x$classes[k, ]
    cat("\n== ", cl$label, sep = "")
    if (sp$K > 1L) {
      cat(" (prior share ", format(cl$prior_mean, digits = 3L),
          ", posterior share ", format(cl$posterior_share, digits = 3L),
          ")", sep = "")
    }
    flags <- c(if (isTRUE(cl$small)) "small",
               if (isTRUE(cl$eig_at_bound)) "covariance at eigenvalue bound")
    if (length(flags)) cat(" [", paste(flags, collapse = "; "), "]", sep = "")
    cat(" ==\n")
    for (m in seq_len(sp$M)) {
      cat("Equation ", sp$eq_names[m], ":\n", sep = "")
      ctab(x$rows[[k]][[m]])
      st <- x$smooth$table
      if (!is.null(st)) {
        st <- st[st$equation == sp$eq_names[m] &
                   st$class %in% c(x$classes$label[k], "Shared"), ,
                 drop = FALSE]
      }
      if (NROW(st)) {
        cat("Smooth terms:\n")
        mat <- cbind(edf = st$edf, k = st$k, Chi.sq = st$Chi.sq,
                     df = st$df, `p-value` = st$p.value)
        rownames(mat) <- paste0(st$term, ifelse(st$class == "Shared",
                                                " (shared)", ""))
        stats::printCoefmat(mat, digits = digits, has.Pvalue = TRUE,
                            P.values = TRUE, na.print = "NA",
                            signif.legend = FALSE, cs.ind = integer(0),
                            tst.ind = 3L)
        cat("  lambda: ", paste0(st$term, " ", st$lambda, collapse = "; "),
            "\n", sep = "")
      }
    }
    rt <- if (!is.null(x$rpar)) x$rpar$terms
    if (!is.null(rt) && any(rt$component == k)) {
      r <- rt[rt$component == k, , drop = FALSE]
      cat("Random parameters:\n")
      mat <- cbind(Mean = r$mean, `Std. Error` = r$mean_se, SD = r$sd,
                   `Std. Error` = r$sd_se)
      rownames(mat) <- paste0(r$equation, ":", r$term,
                              ifelse(r$at_boundary, " (at boundary)", ""))
      print(signif(mat, digits))
      om <- x$rpar$Omega[[paste0("Component", k)]]
      if (x$rpar_info$correlated != "none" && nrow(om$cor) > 1L) {
        if (is.null(om$cor_coef)) {
          cat("Random-parameter correlation:\n")
          print(round(om$cor, 3L))
        } else {
          cat("Random-parameter correlation (latent normals of the ",
              "Gaussian copula):\n", sep = "")
          print(round(om$cor, 3L))
          cat("Correlation of the coefficients:\n")
          print(round(om$cor_coef, 3L))
        }
      }
    }
    hv <- which(cf$block == "hetvar" & cf$component %in% k)
    if (length(hv)) {
      cat("Heterogeneity in the random-parameter scales (log scale):\n")
      ctab(hv)
    }
    ar <- which(cf$block == "ar" & cf$component %in% k)
    sk <- which(cf$block == "skew" & cf$component %in% k)
    # With serial correlation, Sigma is the covariance of the innovations;
    # with skewed classes, the scale matrix of U1
    what <- if (length(ar)) "Innovation" else if (length(sk)) "Scale" else
      "Error"
    cat(what, if (length(sk)) " matrix" else " covariance", ":\n", sep = "")
    print(signif(x$Sigma[[k]], digits))
    if (sp$M > 1L) {
      cat(what, " correlation:\n", sep = "")
      print(round(x$correlation[[k]], 3L))
    }
    if (length(sk)) {
      cat("Skewness (delta, by equation):\n")
      ctab(sk)
    }
    if (length(ar)) {
      cat("Autocorrelation of the errors (AR(1), by equation):\n")
      ctab(ar)
    }
    tl <- which(cf$block == "tail" & cf$component %in% k)
    if (length(tl)) {
      cat(if (identical(sp$family, "cn")) paste0(
        "Contamination (alpha: proportion of bad rows, eta: their ",
        "variance inflation):\n") else if (identical(sp$family, "st"))
        "Degrees of freedom of the skew-t:\n" else
          "Degrees of freedom of the t:\n")
      ctab(tl)
    }
    cm <- which(cf$block == "cw" & cf$component %in% k &
                  grepl(":CW:mean:", cf$term, fixed = TRUE))
    if (length(cm)) {
      cat("Covariate means (cluster-weighted):\n")
      ctab(cm)
      cat("Covariate covariance:\n")
      print(signif(x$cw[[k]]$Psi, digits))
    }
  }
  hv <- which(cf$block == "hetvar" & is.na(cf$component))
  if (length(hv)) {
    cat("\n== Heterogeneity in the shared random-parameter scales (log ",
        "scale) ==\n", sep = "")
    ctab(hv)
  }
  mem <- which(cf$block == "membership")
  if (length(mem)) {
    lab <- sp$labels
    cat("\n== ", if (noun == "class") "Class membership" else
      "Mixing proportions", " (log-odds against ", lab[x$reference],
      ") ==\n", sep = "")
    for (k in unique(cf$component[mem])) {
      cat(lab[k], ":\n", sep = "")
      ctab(mem[cf$component[mem] == k])
    }
  }
  f <- x$fit
  cat("\nLog-likelihood: ", format(f[["logLik"]], digits = digits + 3L),
      " (df = ", f[["df"]], ")\n", sep = "")
  cat("AIC: ", format(f[["AIC"]], digits = digits + 3L),
      "   BIC: ", format(f[["BIC"]], digits = digits + 3L),
      "   ICL: ", format(f[["ICL"]], digits = digits + 3L), "\n", sep = "")
  if (sp$K > 1L) {
    cat("Entropy: ", format(f[["entropy"]], digits = digits),
        "   relative entropy: ",
        format(f[["relative_entropy"]], digits = digits), "\n", sep = "")
    cat("Best log-likelihood reached by ", x$starts[["reached_best"]],
        " of ", x$starts[["n_starts"]], " starts\n", sep = "")
  }
  if (isTRUE(getOption("show.signif.stars"))) {
    cat("---\nSignif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1",
        "' ' 1\n")
  }
  if (length(x$warnings)) {
    cat("\nWarnings:\n")
    for (w in x$warnings) cat("* ", w, "\n", sep = "")
  }
  invisible(x)
}

#' Summary of the random parameters of an LC-SUR model
#'
#' For each class and random term: the distribution, its parameters (the
#' location \eqn{\mu}, which is the term's coefficient in the equation, and
#' the scale \eqn{\sigma}), the mean, the standard deviation, the median,
#' the 5th and 95th percentiles and the share of units with a positive
#' coefficient, and, for each class, the scales and the correlation matrix
#' of the random parameters (\eqn{\Omega_k}), all with delta-method
#' standard errors.
#'
#' The distributions are parametrized as in flexCountReg's
#' `halton_dists()` \insertCite{wood2026flexcountreg}{flexSUR}, all in
#' closed form:
#' * normal (`"n"`): \eqn{\mu + \sigma Z}, with \eqn{\sigma} the square
#'   root of the diagonal element of \eqn{\Omega_k = L_k L_k'}; median
#'   \eqn{\mu}, percentiles \eqn{\mu + z_p \sigma}, share of positive
#'   coefficients \eqn{\Phi(\mu / \sigma)};
#' * lognormal (`"ln"`): \eqn{\exp(\mu + \sigma Z)}, always positive, with
#'   mean \eqn{\exp(\mu + \sigma^2 / 2)} and median \eqn{\exp(\mu)};
#' * triangular (`"t"`): symmetric on \eqn{[\mu - \sigma, \mu + \sigma]}
#'   with mode \eqn{\mu} (SD \eqn{\sigma / \sqrt{6}});
#' * uniform (`"u"`): on \eqn{[\mu - \sigma, \mu + \sigma]} (SD
#'   \eqn{\sigma / \sqrt{3}});
#' * gamma (`"g"`): mean \eqn{\mu > 0} and SD \eqn{\sigma}, so shape
#'   \eqn{\mu^2 / \sigma^2} and rate \eqn{\mu / \sigma^2}; always positive.
#'
#' Correlated non-normal terms are built with a Gaussian copula (see the
#' `correlated` argument of [lcsur()]): their marginal distributions are
#' those above, and the correlation of two coefficients is a
#' two-dimensional integral over their latent normals.
#'
#' With `het_var_formula` the scales differ between units
#' (\eqn{\sigma_u = \sigma \exp(s_u'\phi)}); the summaries are those of
#' a unit with \eqn{s_u = 0}.
#'
#' Standard errors use
#' the delta method with the numerical Jacobian of these quantities with
#' respect to the internal parameters and the covariance of the fit (so
#' they follow its `stderr` type). Standard errors of SDs near zero are
#' unreliable: zero is on the boundary of the parameter space
#' \insertCite{self1987}{flexSUR}.
#'
#' @param object a fitted model from [lcsur()] or [mixsur()] with random
#'   parameters.
#' @param ... not used.
#' @returns A list with `terms`, a data frame with one row per class and
#'   random term (`component`, `label`, `equation`, `term`, `distribution`,
#'   `location`, `scale`, `mean`, `sd`, `median`, `p05`, `p95`,
#'   `share_positive`, each with a standard error column `<name>_se`, and
#'   `at_boundary`), and `Omega`, a list by class of `sd` (the named
#'   scales; the SDs for normal terms), `cor` (correlation matrix) and
#'   `cor_se` (its standard errors). With correlated non-normal terms
#'   (Gaussian copula) `cor` holds the correlations of the latent normals,
#'   and `cor_coef` and `cor_coef_se` those of the coefficients, computed
#'   by Gauss-Hermite quadrature.
#' @references
#' \insertAllCited{}
#' @seealso [lcsur()], [summary.fsur()]
#' @examples
#' fit <- lcsur(list(w_food ~ log_exp + log_size,
#'                   w_housing ~ log_exp + log_size),
#'              ce_budget, classes = 1, group_var = "cu",
#'              rpar_formula = list(w_food = ~ log_exp), seed = 1)
#' rpar_summary(fit)$terms
#' @export
rpar_summary.fsur <- function(object, ...) {
  m <- object$model
  if (is.null(m$rpar)) {
    stop("The model has no random parameters (`rpar_formula`).",
         call. = FALSE)
  }
  map <- m$pmap
  K <- map$K
  rp <- m$rpar
  terms <- rp$terms
  zq <- stats::qnorm(c(0.05, 0.95))
  # All the reported quantities as a function of theta
  dists <- lapply(seq_len(K), function(k) {
    if (!nrow(terms[[k]])) return(character(0))
    terms[[k]]$dist
  })
  # Gaussian copula (correlated non-normal terms): the correlations of the
  # latent normals, and those of the coefficients themselves
  cop <- rp$correlated != "none" &&
    any(unlist(dists) != "n")
  qfun <- function(theta) {
    p <- .fsur_unpack(theta, map)
    out <- numeric(0)
    for (k in seq_len(K)) {
      tk <- terms[[k]]
      if (!nrow(tk)) next
      O <- tcrossprod(p$Lr[[k]])
      sc <- sqrt(pmax(diag(O), 0))
      mu <- vapply(seq_len(nrow(tk)), function(q)
        unname(p$beta[[k]][[tk$m[q]]][tk$column[q]]), numeric(1))
      st <- vapply(seq_len(nrow(tk)), function(q)
        .fsur_rpar_dist_stats(dists[[k]][q], mu[q], sc[q]), numeric(6))
      out <- c(out, mu, sc, t(st))
      cr <- O / outer(pmax(sc, 1e-300), pmax(sc, 1e-300))
      out <- c(out, cr[lower.tri(cr)])
      if (cop) {
        cm <- .fsur_copula_moments(dists[[k]], mu, sc, cr)$cov
        sd <- sqrt(pmax(diag(cm), 1e-300))
        cc <- cm / outer(sd, sd)
        out <- c(out, cc[lower.tri(cc)])
      }
    }
    out
  }
  th <- m$theta
  val <- qfun(th)
  J <- maxLik::numericGradient(qfun, th)
  J <- matrix(J, nrow = length(val))
  V <- J %*% m$vcov_theta %*% t(J)
  se <- sqrt(pmax(diag(V), 0))
  pos <- 0L
  take <- function(n) {
    i <- pos + seq_len(n)
    pos <<- pos + n
    i
  }
  rows <- list()
  Om <- list()
  bnd <- rp$boundary
  for (k in seq_len(K)) {
    tk <- terms[[k]]
    Q <- nrow(tk)
    if (!Q) next
    q6 <- lapply(1:8, function(j) take(Q))
    nm <- c("location", "scale", "mean", "sd", "median", "p05", "p95",
            "share_positive")
    df <- data.frame(component = k, label = m$spec$labels[k],
                     equation = tk$equation, term = tk$column,
                     distribution = unname(.fsur_dist_names[dists[[k]]]),
                     stringsAsFactors = FALSE)
    for (j in 1:8) {
      df[[nm[j]]] <- val[q6[[j]]]
      df[[paste0(nm[j], "_se")]] <- se[q6[[j]]]
    }
    df$at_boundary <- bnd$at_boundary[bnd$component == k]
    rows[[length(rows) + 1L]] <- df
    ic <- take(Q * (Q - 1L) / 2)
    cr <- crs <- diag(Q)
    crs[] <- 0
    cr[lower.tri(cr)] <- val[ic]
    crs[lower.tri(crs)] <- se[ic]
    cr <- cr + t(cr) - diag(Q)
    crs <- crs + t(crs)
    dimnames(cr) <- dimnames(crs) <- list(tk$label, tk$label)
    Om[[paste0("Component", k)]] <- list(
      sd = stats::setNames(val[q6[[2L]]], tk$label), cor = cr,
      cor_se = crs)
    if (cop) {
      ic <- take(Q * (Q - 1L) / 2)
      cc <- ccs <- diag(Q)
      ccs[] <- 0
      cc[lower.tri(cc)] <- val[ic]
      ccs[lower.tri(ccs)] <- se[ic]
      cc <- cc + t(cc) - diag(Q)
      ccs <- ccs + t(ccs)
      dimnames(cc) <- dimnames(ccs) <- list(tk$label, tk$label)
      Om[[paste0("Component", k)]]$cor_coef <- cc
      Om[[paste0("Component", k)]]$cor_coef_se <- ccs
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  list(terms = out, Omega = Om)
}

# Names of the random-parameter distributions (flexCountReg's codes).
.fsur_dist_names <- c(n = "normal", ln = "lognormal", t = "triangular",
                      u = "uniform", g = "gamma")

# Mean, SD, median, 5th and 95th percentiles and share of positive values
# of a random coefficient with distribution code `dist`, location or mean
# `mu` and scale `s` (the parametrization of flexCountReg's
# halton_dists()): normal N(mu, s^2); lognormal exp(mu + s Z); symmetric
# triangular with mode mu and half-width s; uniform on [mu - s, mu + s];
# gamma with mean mu and SD s.
.fsur_rpar_dist_stats <- function(dist, mu, s) {
  s <- abs(s)
  sp <- max(s, 1e-300)
  zq <- stats::qnorm(c(0.05, 0.95))
  switch(dist,
    n = c(mu, s, mu, mu + zq * s,
          if (s > 0) stats::pnorm(mu / sp) else as.numeric(mu > 0)),
    ln = {
      m <- exp(mu + s^2 / 2)
      c(m, m * sqrt(expm1(s^2)), exp(mu), exp(mu + zq * s), 1)
    },
    t = {
      w <- -mu / sp
      Fw <- if (w <= -1) 0 else if (w <= 0) (w + 1)^2 / 2 else
        if (w < 1) 1 - (1 - w)^2 / 2 else 1
      c(mu, s / sqrt(6), mu, mu + s * (sqrt(0.1) - 1),
        mu + s * (1 - sqrt(0.1)), if (s > 0) 1 - Fw else
          as.numeric(mu > 0))
    },
    u = c(mu, s / sqrt(3), mu, mu - 0.9 * s, mu + 0.9 * s,
          if (s > 0) min(max((mu + s) / (2 * s), 0), 1) else
            as.numeric(mu > 0)),
    g = {
      if (s > 0 && mu > 0) {
        a <- mu^2 / s^2
        r <- mu / s^2
        c(mu, s, stats::qgamma(c(0.5, 0.05, 0.95), shape = a, rate = r), 1)
      } else {
        c(mu, s, mu, mu, mu, as.numeric(mu > 0))
      }
    })
}

#' Update, formulas, terms, data and confidence intervals of LC-SUR models
#'
#' `update()` refits a model with changed arguments, as
#' [stats::update()]; models fitted through tidymodels ([lcsur_reg()]) are
#' refitted with their stored training data. `formula()` returns the
#' equations, `terms()` the terms of each equation by class, and
#' `model.frame()` the rows of the stored data used in the fit.
#' `confint()` gives Wald intervals from [coef()] and [vcov()].
#'
#' @param object,formula,x a fitted model from [lcsur()] or [mixsur()].
#' @param formula. new equations: a formula for a model with one equation
#'   (updated with [stats::update.formula()]), otherwise the new list of
#'   equations.
#' @param evaluate if `FALSE`, return the call instead of the model.
#' @param parm the parameters (names or positions; default all of
#'   `block`).
#' @param level the confidence level.
#' @param block the block of parameters, as in [coef.fsur()].
#' @param ... `update()`: arguments to change; otherwise not used.
#' @returns `update()`: the refitted model (or the call). `formula()`: a
#'   named list of formulas. `terms()`: a list by class (`Component<k>`)
#'   of lists of terms by equation. `model.frame()`: a data frame.
#'   `confint()`: a matrix with columns for the lower and upper limits.
#' @seealso [lcsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
#'              nhts_travel, classes = 1, group_var = "household")
#' formula(fit)
#' confint(fit, block = "regression")
#' fit2 <- update(fit, covariance = "diagonal")
#' logLik(fit2)
#' @name fsur-update
NULL

#' @rdname fsur-update
#' @importFrom stats update
#' @export
update.fsur <- function(object, formula., ..., evaluate = TRUE) {
  # As update.default(), with its own match.call() (forwarding `...` would
  # store the arguments as ..1, ..2 in the call)
  call <- object$call
  if (is.null(call)) {
    stop("The model has no stored call, so it cannot be updated.",
         call. = FALSE)
  }
  extras <- match.call(expand.dots = FALSE)$...
  if (!missing(formula.)) {
    old <- object$formula
    call$formula <- if (length(old) == 1L && inherits(formula., "formula")) {
      stats::update(old[[1L]], formula.)
    } else {
      formula.
    }
  }
  for (nm in names(extras)) call[[nm]] <- extras[[nm]]
  if (!evaluate) return(call)
  if (!is.null(object$parsnip) && !"data" %in% names(extras)) {
    if (is.null(object$model$data)) {
      stop("The model was fit with keep_data = FALSE; give `data` to ",
           "update().", call. = FALSE)
    }
    env <- list2env(list(data = object$model$data,
                         weights = object$parsnip$weights),
                    parent = parent.frame())
    out <- eval(call, env)
    out$parsnip <- object$parsnip
    return(out)
  }
  eval(call, parent.frame())
}

#' @rdname fsur-update
#' @export
formula.fsur <- function(x, ...) x$formula

#' @rdname fsur-update
#' @export
terms.fsur <- function(x, ...) {
  out <- lapply(x$model$design_info, function(ik) {
    tt <- lapply(ik, `[[`, "terms")
    names(tt) <- x$model$spec$eq_names
    tt
  })
  names(out) <- paste0("Component", seq_along(out))
  out
}

#' @rdname fsur-update
#' @export
model.frame.fsur <- function(formula, ...) {
  d <- formula$model$data
  if (is.null(d)) {
    stop("The model was fit with keep_data = FALSE, so its data are not ",
         "stored.", call. = FALSE)
  }
  d[formula$model$rows, , drop = FALSE]
}

#' @rdname fsur-update
#' @export
confint.fsur <- function(object, parm, level = 0.95, block = "all", ...) {
  b <- stats::coef(object, block)
  se <- sqrt(pmax(diag(stats::vcov(object, block)), 0))
  if (!missing(parm)) {
    b <- b[parm]
    se <- se[names(b)]
  }
  a <- (1 - level) / 2
  z <- stats::qnorm(1 - a)
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE,
                      digits = 3), "%")
  ci <- cbind(b - z * se, b + z * se)
  dimnames(ci) <- list(names(b), pct)
  ci
}
