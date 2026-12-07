# tidymodels: the parsnip model specification lcsur_reg() and its engine
# "flexSUR" (decision 8; the pattern of flexCountReg's parsnip-count_reg.R,
# MIT).

#' LC-SUR model specification for tidymodels
#'
#' `lcsur_reg()` defines a latent class SUR model for the \pkg{parsnip}
#' package, so it can be used in workflows, resampling and tuning. The
#' number of classes is the main argument; every other argument of
#' [lcsur()] is an engine argument, set with `parsnip::set_engine()`, for
#' example `set_engine("flexSUR", membership = ~ z, group_var = "id")`.
#'
#' @section Outcomes and equations:
#' Several outcomes are given as `cbind(y1, y2) ~ x1 + x2`: one equation
#' per outcome (named by it), all with the same right-hand side. In `y ~ .`
#' the dot leaves out the outcomes and the columns named in `group_var`,
#' `cluster`, `weights` and the membership formula. Equation-specific
#' regressors are given by the engine argument `equations` (a named list
#' of formulas, as the `formula` of [lcsur()]), which then replaces the
#' model formula; the model formula still names the outcomes and the
#' columns the model receives. In a workflow the model receives only the
#' columns that the preprocessor declares as outcomes or predictors, so
#' panel identifiers and membership covariates must be predictors: use
#' `workflows::add_variables(outcomes = c(y1, y2), predictors = ...)`,
#' with the model formula given by `workflows::add_model(spec, formula =
#' cbind(y1, y2) ~ x1 + x2)` or left out (all predictors but the columns
#' with a role of their own then enter every equation).
#' `workflows::add_formula()` does not take several outcomes.
#'
#' @section Predictions:
#' `type = "numeric"` gives the mixture means with the prior class
#' probabilities (one column `.pred_<outcome>` per outcome; `.pred` with
#' one), and `"conf_int"` and `"pred_int"` the intervals of
#' [predict.fsur()] (`.pred_lower_<outcome>`, `.pred_upper_<outcome>`).
#' The engine argument `predict_args` (a list) holds further arguments of
#' [predict.fsur()]; `type = "raw"` passes `opts` to it. Predictions that
#' use the outcomes (posterior class probabilities, conditional random
#' parameters) need them in `new_data`, which a workflow removes, so use
#' the model itself: `predict(hardhat::extract_fit_engine(wf), newdata =
#' ...)`. The resampling functions of \pkg{tune} compute metrics for one
#' outcome; with several, compute the metrics of each outcome from the
#' predictions.
#'
#' @section Case weights:
#' Case weights are passed to the `weights` of [lcsur()] as frequency
#' weights (for sampling weights set the engine argument
#' `weight_type = "sampling"`). With `group_var` they must be constant
#' within units.
#'
#' @section Tuning:
#' `classes` can be tuned with an explicit grid (as
#' `tibble::tibble(classes = 1:3)`); its \pkg{dials} parameter is
#' `dials::num_comp()`, whose range must be set.
#'
#' @section Loading:
#' Requires the \pkg{parsnip} package. The engine is registered when
#' flexSUR is loaded (or parsnip after it); load flexSUR before using a
#' saved model or workflow.
#'
#' @param mode the model mode; only `"regression"`.
#' @param classes the number of classes (`NULL`: the default of
#'   [lcsur()]).
#' @param engine the fitting engine; only `"flexSUR"`.
#' @param object a `lcsur_reg()` specification.
#' @param parameters a one-row tibble or named list of main arguments to
#'   update.
#' @param fresh logical; replace the arguments (`TRUE`) or modify them?
#' @param ... engine arguments to update.
#' @returns A `lcsur_reg` model specification.
#' @references
#' \insertRef{wood2026flexcountreg}{flexSUR}
#' @seealso [lcsur()], [predict.fsur()]
#' @examples
#' \donttest{
#' if (requireNamespace("parsnip", quietly = TRUE)) {
#'   spec <- lcsur_reg(classes = 2) |>
#'     parsnip::set_engine("flexSUR", group_var = "household",
#'                         n_starts = 2, seed = 1)
#'   pf <- parsnip::fit(
#'     spec, cbind(log_miles, log_minutes) ~ worker + driver + household,
#'     data = nhts_travel
#'   )
#'   predict(pf, new_data = nhts_travel[1:3, ])
#' }
#' }
#' @export
lcsur_reg <- function(mode = "regression", classes = NULL,
                      engine = "flexSUR") {
  if (!requireNamespace("parsnip", quietly = TRUE)) {
    stop("lcsur_reg() needs the parsnip package.", call. = FALSE)
  }
  .fsur_register_parsnip()
  args <- list(classes = rlang::enquo(classes))
  parsnip::new_model_spec("lcsur_reg", args = args, eng_args = NULL,
                          mode = mode, user_specified_mode = !missing(mode),
                          method = NULL, engine = engine,
                          user_specified_engine = !missing(engine))
}

#' @rdname lcsur_reg
#' @method update lcsur_reg
#' @export
update.lcsur_reg <- function(object, parameters = NULL, classes = NULL,
                             fresh = FALSE, ...) {
  args <- list(classes = rlang::enquo(classes))
  parsnip::update_spec(object = object, parameters = parameters,
                       args_enquo_list = args, fresh = fresh,
                       cls = "lcsur_reg", ...)
}

#' Fit and predict wrappers of the parsnip engine
#'
#' Internal functions called by \pkg{parsnip}; use [lcsur_reg()] or
#' [lcsur()] instead.
#'
#' @param formula,data,classes,weights,... passed to [lcsur()].
#' @param equations a named list of equation formulas, used instead of
#'   `formula`.
#' @param predict_args a list of arguments of [predict.fsur()].
#' @param object a fitted model.
#' @param new_data data to predict.
#' @param format `"numeric"`, `"interval"` or `"raw"`.
#' @returns `lcsur_reg_fit()`: the fitted model. `lcsur_reg_predict()`: its
#'   predictions.
#' @keywords internal
#' @export
lcsur_reg_fit <- function(formula, data, classes = NULL, weights = NULL,
                          ..., equations = NULL, predict_args = NULL) {
  dots <- list(...)
  bad <- setdiff(names(dots), names(formals(lcsur)))
  if (length(bad) || any(c("formula", "data") %in% names(dots))) {
    stop("Engine argument(s) not used by lcsur(): ",
         toString(c(bad, intersect(names(dots), c("formula", "data")))),
         ".", call. = FALSE)
  }
  if (!is.null(predict_args) && !is.list(predict_args)) {
    stop("`predict_args` must be a list.", call. = FALSE)
  }
  eqs <- equations %||% .fsur_parsnip_equations(formula, data, dots)
  if (!is.null(weights)) weights <- as.numeric(weights)
  # The call holds the values of the arguments, so it can be evaluated
  # again with the stored data (update(), refits)
  fit_call <- as.call(c(
    list(quote(flexSUR::lcsur), formula = eqs, data = quote(data)),
    if (!is.null(classes)) list(classes = classes),
    if (!is.null(weights)) list(weights = quote(weights)), dots))
  out <- eval(fit_call)
  out$parsnip <- list(predict_args = predict_args, weights = weights,
                      outcomes = names(eqs))
  out
}

# Equations from a parsnip formula: one per outcome of cbind(...) (or the
# single outcome), named by it, with the right-hand side of the formula;
# `.` is replaced by the columns of `data` other than the outcomes and the
# columns with a role of their own.
.fsur_parsnip_equations <- function(formula, data, args) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("The model formula must be two-sided, as cbind(y1, y2) ~ x.",
         call. = FALSE)
  }
  lhs <- formula[[2L]]
  outs <- if (is.call(lhs) && identical(lhs[[1L]], as.name("cbind"))) {
    as.list(lhs)[-1L]
  } else {
    list(lhs)
  }
  nms <- vapply(outs, function(o) paste(deparse(o), collapse = ""),
                character(1))
  rhs <- formula[[3L]]
  if ("." %in% all.vars(rhs)) {
    role <- function(x) {
      if (inherits(x, "formula")) all.vars(x) else
        if (is.character(x)) x else character(0)
    }
    drop <- unlist(lapply(args[intersect(names(args), c(
      "group_var", "cluster", "weights", "membership",
      "mixing_formula"))], role))
    keep <- setdiff(names(data), c(all.vars(lhs), drop))
    dot <- if (!length(keep)) 1 else
      Reduce(function(a, b) call("+", a, b), lapply(keep, as.name))
    if (length(keep) > 1L && !identical(rhs, quote(.))) dot <- call("(", dot)
    rhs <- do.call(substitute, list(rhs, list(. = dot)))
  }
  env <- environment(formula)
  eqs <- lapply(outs, function(o) stats::as.formula(call("~", o, rhs),
                                                    env = env))
  names(eqs) <- nms
  eqs
}

#' @rdname lcsur_reg_fit
#' @export
lcsur_reg_predict <- function(object, new_data, ...,
                              format = c("numeric", "interval", "raw")) {
  format <- match.arg(format)
  args <- list(...)
  extra <- object$parsnip$predict_args
  if (format != "raw") {
    args <- c(args, extra[setdiff(names(extra), names(args))])
  }
  nm <- object$parsnip$outcomes %||% object$model$spec$eq_names
  one <- length(nm) == 1L
  if (format != "raw" && !nrow(new_data)) {
    cols <- if (format == "interval") {
      if (one) c(".pred_lower", ".pred_upper") else
        paste0(c(".pred_lower_", ".pred_upper_"), rep(nm, each = 2L))
    } else if (one) {
      return(numeric(0))
    } else {
      paste0(".pred_", nm)
    }
    return(tibble::as_tibble(stats::setNames(
      rep(list(numeric()), length(cols)), cols)))
  }
  p <- do.call(stats::predict,
               c(list(object, newdata = as.data.frame(new_data)), args))
  if (format == "raw") return(p)
  if (format == "interval") {
    if (one) {
      return(tibble::tibble(.pred_lower = p[[1L]]$lwr,
                            .pred_upper = p[[1L]]$upr))
    }
    cols <- unlist(lapply(seq_along(p), function(j) stats::setNames(
      list(p[[j]]$lwr, p[[j]]$upr),
      paste0(c(".pred_lower_", ".pred_upper_"), nm[j]))),
      recursive = FALSE)
    return(tibble::as_tibble(cols))
  }
  if (one) return(unname(p[, 1L]))
  out <- tibble::as_tibble(as.data.frame(p), .name_repair = "minimal")
  names(out) <- paste0(".pred_", nm)
  out
}

# parsnip's augment() for several outcomes (its own method expects one
# column of predictions); from flexCountReg's .fcr_augment_multi() (MIT).
.fsur_augment_parsnip <- function(x, new_data, ...) {
  nd <- tibble::as_tibble(new_data)
  p <- stats::predict(x, new_data = new_data)
  if (!any(grepl("^\\.pred_", names(p)))) {
    return(NextMethod())
  }
  res <- lapply(sub("^\\.pred_", "", names(p)), function(v) {
    if (v %in% names(nd)) nd[[v]] - p[[paste0(".pred_", v)]]
  })
  names(res) <- sub("^\\.pred_", ".resid_", names(p))
  tibble::as_tibble(c(as.list(p), Filter(Negate(is.null), res),
                      as.list(nd)), .name_repair = "unique_quiet")
}

# Register the lcsur_reg model and its engine with parsnip (idempotent).
.fsur_register_parsnip <- function() {
  if (!requireNamespace("parsnip", quietly = TRUE)) return(invisible(FALSE))
  current <- parsnip::get_model_env()
  if (!"lcsur_reg" %in% current$models) {
    parsnip::set_new_model("lcsur_reg")
    parsnip::set_model_mode("lcsur_reg", "regression")
  }
  done <- tryCatch(parsnip::get_from_env("lcsur_reg")$engine,
                   error = function(e) NULL)
  if (!"flexSUR" %in% done) {
    parsnip::set_model_engine("lcsur_reg", "regression", "flexSUR")
    parsnip::set_dependency("lcsur_reg", "flexSUR", "flexSUR",
                            mode = "regression")
    parsnip::set_model_arg(
      model = "lcsur_reg", eng = "flexSUR", parsnip = "classes",
      original = "classes", func = list(pkg = "dials", fun = "num_comp"),
      has_submodel = FALSE)
    parsnip::set_fit(
      model = "lcsur_reg", eng = "flexSUR", mode = "regression",
      value = list(interface = "formula",
                   protect = c("formula", "data", "weights"),
                   func = c(pkg = "flexSUR", fun = "lcsur_reg_fit"),
                   defaults = list()))
    parsnip::set_encoding(
      model = "lcsur_reg", eng = "flexSUR", mode = "regression",
      options = list(predictor_indicators = "none",
                     compute_intercept = FALSE, remove_intercept = FALSE,
                     allow_sparse_x = FALSE))
    pred <- function(type, args) {
      parsnip::set_pred(
        model = "lcsur_reg", eng = "flexSUR", mode = "regression",
        type = type,
        value = list(pre = NULL, post = NULL,
                     func = c(pkg = "flexSUR", fun = "lcsur_reg_predict"),
                     args = c(list(object = quote(object$fit),
                                   new_data = quote(new_data)), args)))
    }
    pred("numeric", list(format = "numeric"))
    pred("raw", list(format = "raw"))
    pred("conf_int", list(format = "interval", interval = "confidence",
                          level = quote(level)))
    pred("pred_int", list(format = "interval", interval = "prediction",
                          level = quote(level)))
  }
  if (requireNamespace("generics", quietly = TRUE)) {
    registerS3method("augment", "_lcsur", .fsur_augment_parsnip,
                     envir = asNamespace("generics"))
  }
  invisible(TRUE)
}
