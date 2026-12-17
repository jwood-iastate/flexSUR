# Marginal effects on the mixture means (SPEC 6.4).

# The formulas of the equations and membership models of a fit.
.fsur_me_formulas <- function(object) {
  m <- object$model
  c(unlist(lapply(m$design_info, function(ik)
    lapply(ik, `[[`, "formula")), recursive = FALSE),
    lapply(Filter(Negate(is.null), m$spec$mem_info), `[[`, "formula"))
}

# The numeric variables of the equations and membership formulas (not the
# responses, panel identifiers, weights or the time variables of tv()
# terms, whose period effects are step functions of time).
.fsur_me_variables <- function(object, data) {
  m <- object$model
  forms <- .fsur_me_formulas(object)
  v <- unique(unlist(lapply(forms, function(f) {
    all.vars(if (length(f) == 3L) f[[3L]] else f[[2L]])
  })))
  w <- m$settings$weights
  v <- setdiff(v, c(.fsur_response_vars(object), m$settings$group_var,
                    if (is.character(w)) w, .fsur_tv_time_vars(forms)))
  v[vapply(v, function(x) x %in% names(data) && is.numeric(data[[x]]),
           logical(1))]
}

#' Marginal effects on the mixture means
#'
#' Average (or row-level) derivatives of the mixture mean of each equation
#' with respect to numeric variables, including the effect through the
#' class probabilities when a variable also enters the membership model.
#'
#' The derivative of sum_k pi_ik mu_ik with respect to a variable is
#' computed by central differences: the variable is moved by `-h / 2` and
#' `+h / 2` in every row (h = `eps` times its SD, at least `eps`), and the
#' designs, the membership probabilities and the means are rebuilt, so
#' transformations and interactions in the formulas are respected. With
#' `conditioning = "prior"` (default) the class probabilities follow the
#' membership model and so respond to its variables. With `"posterior"`
#' the posterior class probabilities of the data are held fixed, which
#' gives the effects within the classes weighted by where the units belong;
#' the same holds for the posterior random parameters with
#' `random = "conditional"`. Standard errors of the average effects use the
#' delta method with the covariance of the fit.
#'
#' This is flexSUR's method of the suite generic [flexCore::eff()]. It gives
#' average marginal effects on the marginal mean (`type = "ame"`,
#' `target = "marginal_mean"`); other types and targets are refused.
#'
#' @inheritParams predict.fsur
#' @param variables the names of numeric variables (default: all numeric
#'   variables of the equations and membership formulas, except the time
#'   variables of [tv()] terms, whose effects change in steps between
#'   periods: see [temporal_effects()] for those).
#' @param newdata the data at which to compute the effects (default: the
#'   data of the fit).
#' @param average logical; average the effects over the rows (default), or
#'   return the effect of every row.
#' @param eps the relative step of the central differences.
#' @param type the effect: only `"ame"` (derivatives of the mean).
#' @param target the prediction target: only `"marginal_mean"`.
#' @param indicator not used (indicator variables are differentiated like
#'   other numeric variables).
#' @param uncertainty `"delta"` (default) for delta-method standard errors,
#'   or `"none"`.
#' @param level not used (no intervals are returned).
#' @param by not supported; must be `NULL`.
#' @param ... not used.
#' @returns With `average = TRUE`, a data frame with one row per variable
#'   and equation: `variable`, `equation`, `estimate`, `std.error`,
#'   `statistic` and `p.value`. With `average = FALSE`, a list with one
#'   n x M matrix of row effects per variable.
#' @seealso [predict.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' eff(fit)
#' @export
eff.fsur <- function(object, newdata = NULL, variables = NULL, type = "ame",
                     target = "marginal_mean", indicator = NULL,
                     conditioning = c("prior", "posterior"),
                     uncertainty = c("delta", "none"), level = 0.95,
                     by = NULL, random = c("marginal", "conditional"),
                     average = TRUE, eps = 1e-4, ...) {
  if (!identical(type, "ame")) {
    stop("eff() for flexSUR models gives average marginal effects ",
         "(type = \"ame\") only.", call. = FALSE)
  }
  if (!identical(target, "marginal_mean")) {
    flexCore::abort_unsupported_target(object, target = target)
  }
  if (!is.null(by)) {
    stop("eff() for flexSUR models does not support `by`.", call. = FALSE)
  }
  uncertainty <- match.arg(uncertainty)
  conditioning <- match.arg(conditioning)
  random <- match.arg(random)
  .fsur_flag(average, "average")
  if (!is.numeric(eps) || length(eps) != 1L || !(eps > 0)) {
    stop("`eps` must be a single positive number.", call. = FALSE)
  }
  m <- object$model
  d <- as.data.frame(newdata %||% m$data %||% stop(
    "eff() needs the data: give `newdata`, or fit with ",
    "keep_data = TRUE.", call. = FALSE))
  avail <- .fsur_me_variables(object, d)
  if (is.null(variables)) variables <- avail
  tvt <- intersect(variables, .fsur_tv_time_vars(.fsur_me_formulas(object)))
  if (length(tvt)) {
    stop("`variables` includes the time variable(s) ", toString(tvt),
         " of tv() terms, whose effects change in steps between periods, ",
         "so they have no derivative. Use temporal_effects() for the ",
         "effect in each period.", call. = FALSE)
  }
  bad <- setdiff(variables, avail)
  if (length(bad)) {
    stop("`variables` must be numeric variables of the model's formulas; ",
         "not: ", toString(bad), ".", call. = FALSE)
  }
  if (!length(variables)) {
    stop("The model has no numeric variables for marginal effects.",
         call. = FALSE)
  }
  theta <- m$theta
  eq <- m$spec$eq_names
  # The conditioning source: the unperturbed data
  base <- .fsur_pred_setup(object, d, conditioning, random)
  own_y <- conditioning == "posterior" ||
    (random == "conditional" && !is.null(m$rpar))
  res <- lapply(variables, function(v) {
    h <- eps * max(stats::sd(d[[v]], na.rm = TRUE), 1, na.rm = TRUE)
    dm <- dp <- d
    dm[[v]] <- d[[v]] - h / 2
    dp[[v]] <- d[[v]] + h / 2
    pm <- .fsur_new_problem(object, dm, responses = own_y)
    pq <- .fsur_new_problem(object, dp, responses = own_y)
    if (!identical(pm$rows, base$rows) || !identical(pq$rows, base$rows)) {
      stop("Moving `", v, "` changes which rows are complete (a ",
           "transformation such as log() of a value near its limit).",
           call. = FALSE)
    }
    src <- base$src
    eff <- function(th) {
      mp <- .fsur_mix_mean(.fsur_pred_parts(th, pq$prob, src, conditioning,
                                            random))
      mm <- .fsur_mix_mean(.fsur_pred_parts(th, pm$prob, src, conditioning,
                                            random))
      (mp - mm) / h
    }
    E <- eff(theta)
    colnames(E) <- eq
    if (!average) return(.fsur_place(E, base$rows, base$n_data))
    se <- if (uncertainty == "none") rep(NA_real_, length(eq)) else {
      J <- .fsur_num_jac(function(th) colMeans(eff(th)), theta)
      sqrt(pmax(rowSums((J %*% m$vcov_theta) * J), 0))
    }
    est <- unname(colMeans(E))
    # No test for an effect that is zero by construction (the variable is
    # not in the equation or the membership model): NA, not 0 / 0
    stat <- ifelse(se > 0, est / se, NA_real_)
    data.frame(variable = v, equation = eq, estimate = est,
               std.error = se, statistic = stat,
               p.value = 2 * stats::pnorm(-abs(stat)),
               stringsAsFactors = FALSE)
  })
  if (!average) return(stats::setNames(res, variables))
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  out
}
