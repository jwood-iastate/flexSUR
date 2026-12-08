# broom-style tidiers (SPEC 6.3), following flexCountReg's tidiers.R.

#' Tidy, glance and augment LC-SUR models
#'
#' broom-style summaries of fitted [lcsur()] and [mixsur()] models.
#'
#' `tidy()` gives one row per parameter of [coef()], with its block
#' (`"regression"`, `"membership"`, `"covariance"`, `"rpar"`, `"hetvar"`,
#' `"tail"`, `"cw"`, `"ar"` or `"skew"`), class (the class label; `"Common"` for covariance parameters shared by all
#' classes and `"Shared"` for shared coefficients or scales) and equation.
#' The scales of random parameters and the tail parameters of heavy-tailed
#' classes have no test statistic (their null values are on the boundary
#' of the parameter space).
#'
#' `augment()` adds to the data, for each equation, the fitted mixture mean
#' (`.fitted_<eq>`) and the residual (`.resid_<eq>`, when the responses are
#' present), the class probabilities of each row's unit (`.prob_<class>`:
#' posterior when the responses are present, otherwise prior) and the
#' modal class (`.class`); with `family = "cn"` and the responses, also
#' the posterior probability that the row is contaminated (`.outlier`).
#' Rows not used in the fit (missing values) get
#' `NA`.
#'
#' @param x a fitted model from [lcsur()] or [mixsur()].
#' @param conf.int logical; add confidence intervals.
#' @param conf.level their level.
#' @param data the data of the fit (by default the stored data).
#' @param newdata new data; then predictions use the prior class
#'   probabilities, as for units whose responses are unknown.
#' @param ... not used.
#' @returns A tibble. `tidy()`: columns `term`, `block`, `class`,
#'   `equation`, `estimate`, `std.error`, `statistic`, `p.value` (and
#'   `conf.low`, `conf.high`). `glance()`: one row with `classes`,
#'   `equations`, `logLik`, `AIC`, `BIC`, `ICL`, `df`, `nobs` (rows),
#'   `n_units`, `entropy`, `relative_entropy`, `converged`, `n_starts`,
#'   `starts_reached_best` and `vcov_type`. `augment()`: the data with the
#'   columns described above.
#' @references
#' \insertRef{wood2026flexcountreg}{flexSUR}
#' @seealso [summary.fsur()], [predict.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver + rural,
#'                   log_minutes ~ worker + rail),
#'              nhts_travel, classes = 2, membership = ~ hh_vehicles,
#'              group_var = "household", n_starts = 2, seed = 1)
#' tidy(fit, conf.int = TRUE)
#' glance(fit)
#' head(augment(fit))
#' @name fsur-tidiers
NULL

#' @rdname fsur-tidiers
#' @importFrom generics tidy
#' @export
tidy.fsur <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  tab <- x$model$natural_map
  est <- x$coefficients
  se <- sqrt(pmax(diag(x$vcov), 0))
  se[is.na(diag(x$vcov))] <- NA_real_
  labels <- x$model$spec$labels
  cls <- ifelse(is.na(tab$component),
                ifelse(tab$block == "covariance", "Common", "Shared"),
                labels[pmax(tab$component, 1L)])
  cls[grepl("^Shared:", tab$name)] <- "Shared"
  stat <- est / se
  stat[tab$block %in% c("rpar", "tail") |
         grepl(":CW:Psi:", tab$name, fixed = TRUE)] <- NA_real_
  # Coefficients set to zero by `penalty` have no standard error
  zero <- tab$name %in% x$lasso$zero
  se[zero] <- NA_real_
  stat[zero] <- NA_real_
  out <- tibble::tibble(
    term = tab$name, block = tab$block, class = cls,
    equation = ifelse(tab$block == "membership", NA_character_,
                      tab$equation),
    estimate = unname(est), std.error = unname(se),
    statistic = unname(stat), p.value = 2 * stats::pnorm(-abs(unname(stat))))
  if (conf.int) {
    z <- stats::qnorm(1 - (1 - conf.level) / 2)
    out$conf.low <- out$estimate - z * out$std.error
    out$conf.high <- out$estimate + z * out$std.error
  }
  out
}

#' @rdname fsur-tidiers
#' @importFrom generics glance
#' @export
glance.fsur <- function(x, ...) {
  st <- x$model$starts
  tibble::tibble(
    classes = x$model$spec$K, equations = x$model$spec$M,
    logLik = x$loglik, AIC = x$AIC, BIC = x$BIC, ICL = x$ICL, df = x$df,
    nobs = x$model$n, n_units = x$nobs, entropy = x$entropy,
    relative_entropy = x$relative_entropy, converged = x$converged,
    n_starts = nrow(st),
    starts_reached_best = sum(st$reached_best, na.rm = TRUE),
    vcov_type = x$vcov_type)
}

#' @rdname fsur-tidiers
#' @importFrom generics augment
#' @export
augment.fsur <- function(x, data = NULL, newdata = NULL, ...) {
  new <- !is.null(newdata)
  d <- if (new) newdata else data %||% x$model$data
  if (is.null(d)) {
    stop("augment() needs the data: give `data`, or fit with ",
         "keep_data = TRUE.", call. = FALSE)
  }
  d <- as.data.frame(d)
  resp <- .fsur_has_responses(x, d)
  cond <- if (resp && !new) "posterior" else "prior"
  ps <- .fsur_pred_setup(x, d, cond, "marginal")
  pp <- ps$prob
  parts <- .fsur_pred_parts(x$model$theta, pp, ps$src, cond, "marginal")
  place <- function(A) .fsur_place(A, ps$rows, ps$n_data)
  mu <- .fsur_mix_mean(parts)
  eq <- x$model$spec$eq_names
  labs <- gsub("[^A-Za-z0-9]", "", x$model$spec$labels)
  out <- d
  for (j in seq_along(eq)) out[[paste0(".fitted_", eq[j])]] <- place(mu[, j])
  if (resp) {
    pr <- .fsur_new_problem(x, d, responses = TRUE)
    Yf <- .fsur_place(.fsur_observed_Y(pr$prob), pr$rows, pr$n_data)
    for (j in seq_along(eq)) {
      out[[paste0(".resid_", eq[j])]] <- Yf[, j] - out[[paste0(".fitted_",
                                                              eq[j])]]
    }
  }
  W <- place(parts$W)
  for (k in seq_along(labs)) out[[paste0(".prob_", labs[k])]] <- W[, k]
  modal <- max.col(parts$W, ties.method = "first")
  out$.class <- factor(x$model$spec$labels[place(modal)],
                       levels = x$model$spec$labels)
  # Contaminated-normal classes: the posterior probability of a bad row
  if (resp && identical(x$model$family, "cn")) {
    out$.outlier <- .fsur_predict_outlier(x, d)
  }
  tibble::as_tibble(out)
}

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' @importFrom generics augment
#' @export
generics::augment
