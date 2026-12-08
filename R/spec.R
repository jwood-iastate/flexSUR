# Argument normalization (one engine behind the lcsur() and mixsur()
# vocabularies) and the free-parameter map.

# Equation formulas: a named list of two-sided formulas (names, or the
# deparsed responses, are the equation labels). A bare two-sided formula is a
# system with one equation.
.fsur_equations <- function(formula) {
  if (inherits(formula, "formula")) formula <- list(formula)
  if (!is.list(formula) || !length(formula)) {
    stop("`formula` must be a two-sided formula or a list of two-sided ",
         "formulas, one per equation, such as ",
         "list(y1 = y1 ~ x1, y2 = y2 ~ x2).", call. = FALSE)
  }
  nms <- names(formula) %||% rep("", length(formula))
  labs <- character(length(formula))
  for (m in seq_along(formula)) {
    f <- formula[[m]]
    if (!inherits(f, "formula") || length(f) != 3L) {
      stop("Element ", m, " of `formula` must be a two-sided formula such ",
           "as y ~ x.", call. = FALSE)
    }
    labs[m] <- if (!is.na(nms[m]) && nzchar(nms[m])) nms[m] else
      paste(deparse(f[[2L]], width.cutoff = 500L), collapse = "")
  }
  bad <- grepl("[:|]", labs)
  if (any(bad)) {
    stop("Equation labels cannot contain ':' or '|' (they separate the ",
         "parts of parameter names): ", toString(labs[bad]), ". Name the ",
         "equations, as in list(y1 = ...).", call. = FALSE)
  }
  if (anyDuplicated(labs)) {
    stop("Equation labels must be unique; duplicated: ",
         toString(unique(labs[duplicated(labs)])), ". Name the equations, ",
         "as in list(a = y ~ x1, b = y ~ x2).", call. = FALSE)
  }
  names(formula) <- labs
  formula
}

# Is `x` "not given" for an argument whose feature is not available yet?
.fsur_unused <- function(x, default = NULL) {
  is.null(x) || identical(x, default)
}

.fsur_not_yet <- function(arg, what) {
  stop("`", arg, "` (", what, ") is not implemented yet in this ",
       "development version of flexSUR. Leave it at its default.",
       call. = FALSE)
}

# Validate the arguments of a fit into its settings (everything needed to
# rebuild the training problem from data, e.g. in bootstrap refits).
.fsur_settings <- function(a) {
  # a[["..."]], never a$...: `$` partially matches (shared -> shared_rpar)
  vocab <- if (a[["entry"]] == "mixsur") "component" else "class"
  K <- .fsur_whole(a[["classes"]], if (vocab == "class") "classes" else
    "components", 1)
  eqs <- .fsur_equations(a[["formula"]])
  if (!is.data.frame(a[["data"]])) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  mem_arg <- if (vocab == "class") "membership" else "mixing_formula"
  reference <- a[["reference"]] %||% K
  if (!is.numeric(reference) || length(reference) != 1L ||
      !reference %in% seq_len(K)) {
    stop("`reference` must be NULL (the last ", vocab, ") or one of 1..", K,
         ".", call. = FALSE)
  }
  reference <- as.integer(reference)
  mem <- .fsur_membership_spec(a[["membership"]], K, reference, mem_arg,
                               vocab)
  class_forms <- .fsur_class_formula_spec(a[["class_formula"]], K,
                                          names(eqs), vocab)
  shared <- .fsur_shared_spec(a[["shared"]], K, names(eqs))
  restrictions <- a[["restrictions"]]
  if (!is.null(restrictions) && !is.character(restrictions) &&
      !(is.list(restrictions) && !is.null(restrictions[["R"]]))) {
    stop("`restrictions` must be a character vector of equations in the ",
         "coefficient names, as c(\"Class1:y1:x1 = Class2:y1:x1\"), or ",
         "list(R = matrix, q = vector).", call. = FALSE)
  }
  weights <- .fsur_weights_spec(a[["weights"]], a[["data"]])
  group_var <- .fsur_group_spec(a[["group_var"]], a[["data"]])
  weight_type <- a[["weight_type"]] %||% "frequency"
  if (!is.character(weight_type) || length(weight_type) < 1L ||
      anyNA(weight_type) ||
      !weight_type[1L] %in% c("frequency", "sampling")) {
    stop("`weight_type` must be \"frequency\" or \"sampling\".",
         call. = FALSE)
  }
  weight_type <- if (is.null(weights)) "frequency" else weight_type[1L]
  missing <- a[["missing"]] %||% "drop"
  if (!is.character(missing) || length(missing) < 1L || anyNA(missing) ||
      !missing[1L] %in% c("drop", "mar")) {
    stop("`missing` must be \"drop\" (drop rows with a missing response) ",
         "or \"mar\" (keep their observed responses).", call. = FALSE)
  }
  missing <- missing[1L]
  rpar <- .fsur_rpar_spec(a, K, names(eqs), vocab)
  family <- a[["family"]] %||% "normal"
  if (!is.character(family) || length(family) < 1L || anyNA(family) ||
      !family[1L] %in% c("normal", "cn", "t", "sn", "st")) {
    stop("`family` must be \"normal\", \"cn\" (contaminated normal), ",
         "\"t\" (multivariate t), \"sn\" (skew-normal) or \"st\" ",
         "(skew-t).", call. = FALSE)
  }
  family <- family[1L]
  if (family != "normal" && !is.null(rpar)) {
    stop("Random parameters (`rpar_formula`) need family = \"normal\"; ",
         "classes with family = \"", family, "\" are not available with ",
         "random parameters.", call. = FALSE)
  }
  if (.fsur_is_skew(family) && missing == "mar") {
    stop("Skewed classes (family = \"", family, "\") are not available ",
         "with missing = \"mar\"; use missing = \"drop\".", call. = FALSE)
  }
  covariance <- .fsur_check_covariance(a[["covariance"]])
  # Cluster-weighted covariates (Phase 10, P3)
  cw_formula <- a[["cw_formula"]]
  if (!is.null(cw_formula)) {
    if (is.character(cw_formula)) {
      cw_formula <- stats::reformulate(cw_formula)
    }
    if (!inherits(cw_formula, "formula") || length(cw_formula) != 2L) {
      stop("`cw_formula` must be a one-sided formula of continuous ",
           "covariates (as ~ x1 + x2) or their names.", call. = FALSE)
    }
  }
  cw_covariance <- match.arg(a[["cw_covariance"]] %||% "unrestricted",
                             c("unrestricted", "equal", "diagonal",
                               "diagonal_equal"))
  rpar_engine <- match.arg(a[["rpar_engine"]], c("auto", "analytic",
                                            "simulation"))
  rpar_draws <- .fsur_whole(a[["rpar_draws"]], "rpar_draws", 1)

  # Standard errors: a `cluster` given without `stderr` selects them, as in
  # flexCountReg; "clustered" is an alias of "cluster".
  se_opts <- c("normal", "robust", "cluster", "boot", "none")
  stderr <- a[["stderr"]]
  if (a[["stderr_missing"]]) {
    stderr <- if (!is.null(a[["cluster"]])) "cluster" else "normal"
  }
  if (!is.character(stderr) || length(stderr) != 1L || is.na(stderr)) {
    stop("`stderr` must be one of ", paste0("\"", se_opts, "\"",
                                            collapse = ", "), ".",
         call. = FALSE)
  }
  if (identical(stderr, "clustered")) stderr <- "cluster"
  stderr <- match.arg(stderr, se_opts)
  if (stderr == "cluster" && is.null(a[["cluster"]])) {
    stop("`stderr = \"cluster\"` needs `cluster`: a one-sided formula of ",
         "the clustering variable(s) in `data` (as ~ site, or ~ site + year ",
         "for two-way clustering), their names, or a vector with one ",
         "cluster id per row of `data`.", call. = FALSE)
  }
  if (stderr != "cluster" && !is.null(a[["cluster"]])) {
    warning("`cluster` is used only with stderr = \"cluster\"; it was ",
            "ignored.", call. = FALSE)
  }
  bootstraps <- .fsur_whole(a[["bootstraps"]], "bootstraps", 2)
  # Sampling weights give a pseudo-likelihood (as in flexCountReg): the
  # observed information is not a valid covariance, and the bootstrap
  # resamples frequencies
  if (weight_type == "sampling") {
    if (stderr == "boot") {
      stop("Bootstrap standard errors resample frequency weights; with ",
           "weight_type = \"sampling\" use stderr = \"robust\" (or ",
           "\"cluster\").", call. = FALSE)
    }
    if (stderr == "normal") {
      if (a[["stderr_missing"]]) {
        stderr <- "robust"
      } else {
        warning("With weight_type = \"sampling\", standard errors from the ",
                "observed information are not valid; use stderr = ",
                "\"robust\".", call. = FALSE)
      }
    }
  }

  st <- list(
    entry = a[["entry"]], vocab = vocab, K = K,
    labels = paste(if (vocab == "class") "Class" else "Component",
                   seq_len(K)),
    equations = eqs, M = length(eqs), eq_names = names(eqs),
    membership = mem$membership, mem_forms = mem$forms,
    # Classes are exchangeable unless a class-specific specification
    # (membership formulas, equations; restrictions are checked when they
    # are parsed) tells them apart
    symmetric = mem$symmetric && is.null(class_forms),
    class_forms = class_forms, shared = shared,
    restrictions = restrictions, mem_arg = mem_arg,
    covariance = covariance, reference = reference,
    weights = weights, weight_type = weight_type, group_var = group_var,
    missing = missing, family = family, cw_formula = cw_formula,
    cw_covariance = cw_covariance, rpar = rpar, rpar_engine = rpar_engine,
    rpar_draws = rpar_draws,
    n_starts = .fsur_whole(a[["n_starts"]], "n_starts", 1),
    start = a[["start"]], seed = a[["seed"]],
    stderr = stderr, bootstraps = bootstraps,
    cluster = if (stderr == "cluster") a[["cluster"]],
    control = .fsur_check_control(a[["control"]]),
    keep_data = .fsur_flag(a[["keep_data"]], "keep_data"),
    verbose = .fsur_flag(a[["verbose"]], "verbose")
  )
  # Time-varying effects (Phase 11): tv() terms, before the smooth checks
  # (tv(basis = "smooth") becomes a smooth term)
  st <- .fsur_tv_settings(st, a[["data"]])
  # Smooth terms (Phase 11): where they may appear, and `sp`
  st$smooth <- .fsur_smooth_check_settings(a, st)
  st$sp <- if (st$smooth) a[["sp"]]
  # L1 penalty (Phase 11): `penalty` and `lambda`
  las <- .fsur_lasso_check_settings(a, st)
  st$penalty <- las$penalty
  st$lambda <- las$lambda
  # Serial correlation (Phase 11): `time_var`
  st$time_var <- .fsur_ar_check_settings(a, st)
  st
}

# Class numbers from names Class<k> or Component<k> (either vocabulary),
# distinct and in 1..K; NULL when the names are not of that form.
.fsur_class_numbers <- function(nms, K) {
  if (is.null(nms) || !all(grepl("^(Class|Component)[0-9]+$", nms))) {
    return(NULL)
  }
  num <- as.integer(sub("^(Class|Component)", "", nms))
  if (anyDuplicated(num) || !all(num %in% seq_len(K))) return(NULL)
  num
}

# Weights: NULL, one column name of `data`, or a numeric vector with one
# value per row of `data` (as in flexCountReg). Values are checked on the
# rows used (.fsur_unit_weights()).
.fsur_weights_spec <- function(weights, data) {
  if (is.null(weights)) return(NULL)
  if (is.character(weights)) {
    if (length(weights) != 1L || is.na(weights) ||
        !weights %in% names(data)) {
      stop("`weights` must be the name of one column of `data` or a ",
           "numeric vector with one value per row of `data`.",
           call. = FALSE)
    }
    if (!is.numeric(data[[weights]])) {
      stop("The `weights` column `", weights, "` must be numeric.",
           call. = FALSE)
    }
    return(weights)
  }
  if (!is.numeric(weights) || !is.null(dim(weights)) ||
      length(weights) != nrow(data)) {
    stop("`weights` must be the name of one column of `data` or a numeric ",
         "vector with one value per row of `data` (", nrow(data), ").",
         call. = FALSE)
  }
  as.numeric(weights)
}

# Panel identifiers: NULL or column name(s) of `data` (several columns
# identify a unit by their combination).
.fsur_group_spec <- function(group_var, data) {
  if (is.null(group_var)) return(NULL)
  if (!is.character(group_var) || !length(group_var) || anyNA(group_var) ||
      anyDuplicated(group_var)) {
    stop("`group_var` must be the name(s) of the column(s) of `data` that ",
         "identify the units (panels), as group_var = \"id\".",
         call. = FALSE)
  }
  miss <- setdiff(group_var, names(data))
  if (length(miss)) {
    stop("`group_var` column(s) not found in `data`: ", toString(miss), ".",
         call. = FALSE)
  }
  group_var
}

# Class-specific equations: list(Class2 = list(y2 = ~ x1 + x2)) replaces
# the right-hand side of equation y2 in class 2. Returns NULL (no
# overrides) or a list of K lists of one-sided formulas by equation (NULL
# where the equation keeps its formula).
.fsur_class_formula_spec <- function(cf, K, eq_names, vocab) {
  if (is.null(cf)) return(NULL)
  num <- if (is.list(cf)) .fsur_class_numbers(names(cf), K)
  if (is.null(num)) {
    stop("`class_formula` must be a list named Class<k> (or Component<k>) ",
         "with distinct k in 1..", K, ", each a list of one-sided formulas ",
         "named by equation, as list(Class2 = list(y2 = ~ x1)).",
         call. = FALSE)
  }
  if (K == 1L) {
    stop("`class_formula` needs more than one ", vocab, ".", call. = FALSE)
  }
  out <- rep(list(stats::setNames(vector("list", length(eq_names)),
                                  eq_names)), K)
  for (j in seq_along(cf)) {
    ov <- cf[[j]]
    if (!is.list(ov) || is.null(names(ov)) || !all(names(ov) %in% eq_names) ||
        anyDuplicated(names(ov))) {
      stop("Element `", names(cf)[j], "` of `class_formula` must be a list ",
           "of one-sided formulas named by equation (",
           toString(eq_names), ").", call. = FALSE)
    }
    for (e in names(ov)) {
      f <- tryCatch(stats::as.formula(ov[[e]]), error = function(err) NULL)
      if (is.null(f) || length(f) != 2L) {
        stop("`class_formula$", names(cf)[j], "$", e, "` must be a ",
             "one-sided formula such as ~ x1 + x2.", call. = FALSE)
      }
      out[[num[j]]][[e]] <- f
    }
  }
  out
}

# Shared coefficients: list(y1 = c("x1", "(Intercept)")), terms of an
# equation whose coefficients are equal in every class that has them.
.fsur_shared_spec <- function(shared, K, eq_names) {
  if (is.null(shared)) return(NULL)
  ok <- is.list(shared) && !is.null(names(shared)) &&
    all(names(shared) %in% eq_names) && !anyDuplicated(names(shared)) &&
    all(vapply(shared, function(s) is.character(s) && length(s) &&
                 !anyNA(s), logical(1)))
  if (!ok) {
    stop("`shared` must be a list named by equation (", toString(eq_names),
         ") of term labels, as list(y1 = c(\"x1\", \"(Intercept)\")).",
         call. = FALSE)
  }
  if (K == 1L) {
    stop("`shared` needs more than one class: with one class every ",
         "coefficient is trivially shared.", call. = FALSE)
  }
  lapply(shared, unique)
}

# The membership specification: one formula for every logit, or a named
# list with one formula per non-reference class (names Class<k> or
# Component<k>, in either vocabulary). Returns the formula(s) as given,
# `forms` (a list of K formulas, NULL for the reference) and whether the
# specification is symmetric (the same formula in every logit), so that
# the classes are exchangeable.
.fsur_membership_spec <- function(membership, K, ref, mem_arg, vocab) {
  one_sided <- function(f, what) {
    f <- tryCatch(stats::as.formula(f), error = function(e) NULL)
    if (is.null(f) || length(f) != 2L) {
      stop(what, " must be a one-sided formula such as ~ z (or ~ 1 for ",
           "constant proportions).", call. = FALSE)
    }
    tt <- stats::terms(f)
    if (!is.null(attr(tt, "offset"))) {
      stop(what, " cannot contain offset() terms.", call. = FALSE)
    }
    f
  }
  forms <- vector("list", K)
  if (is.list(membership) && !inherits(membership, "formula")) {
    if (K == 1L) {
      stop("Class-specific `", mem_arg, "` formulas need more than one ",
           vocab, ".", call. = FALSE)
    }
    nms <- names(membership)
    num <- .fsur_class_numbers(nms, K)
    if (is.null(num)) {
      stop("A list `", mem_arg, "` must be named Class<k> (or Component<k>) ",
           "with distinct k in 1..", K, ", one formula per non-reference ",
           vocab, ", as in list(Class1 = ~ z1, Class2 = ~ z1 + z2).",
           call. = FALSE)
    }
    if (ref %in% num) {
      stop("`", mem_arg, "` gives a formula for the reference ", vocab, " (",
           ref, "), whose logit coefficients are zero. Remove it, or choose ",
           "another `reference`.", call. = FALSE)
    }
    miss <- setdiff(setdiff(seq_len(K), ref), num)
    if (length(miss)) {
      stop("`", mem_arg, "` has no formula for ",
           if (vocab == "class") "class(es) " else "component(s) ",
           toString(miss), ". Give one for every non-reference ", vocab,
           " (~ 1 for a constant).", call. = FALSE)
    }
    for (j in seq_along(membership)) {
      forms[[num[j]]] <- one_sided(membership[[j]],
                                   paste0("Element `", nms[j], "` of `",
                                          mem_arg, "`"))
    }
    return(list(membership = forms, forms = forms, symmetric = FALSE))
  }
  membership <- one_sided(membership, paste0("`", mem_arg, "`"))
  for (k in setdiff(seq_len(K), ref)) forms[k] <- list(membership)
  list(membership = membership, forms = forms, symmetric = TRUE)
}

# ---- Parameter map -----------------------------------------------------------

# Three layers of regression coefficients (SPEC 3.4, 5.7):
#   the full coefficients of every (component, equation, design column),
#     beta_full, used by the likelihood and the GLS step;
#   the coefficients g reported by coef(): one per full coefficient, except
#     that a shared term has one coefficient (Shared:<eq>:<column>) for all
#     the components that have it, so beta_full = g[g_index];
#   the free coefficients in theta: g itself, or, with restrictions
#     R g = q, the coefficients left after one coefficient per restriction
#     is eliminated, g = Tm theta_reg + c_g (an explicit null-space
#     parametrization whose coordinates keep the names of coefficients).
# Hence beta_full = B theta_reg + c_full, with B = Tm[g_index, ].
#
# theta holds, in order: the free regression coefficients; the membership
# logit coefficients of every non-reference component k on the columns of
# its membership design (Membership:Component<k>:<term>; none for one
# component); the covariance parameters, the log-Cholesky factor of each
# Sigma_k (Component<k>:L:<eq_row>:<eq_col> below the diagonal,
# Component<k>:logL:<eq>:<eq> on it), or log standard deviations for the
# diagonal structures (Component<k>:logSD:<eq>), with "Common" in place of
# Component<k> when Sigma is equal across components.
# The natural-scale vector of coef() holds g (all regression coefficients,
# restricted ones included), the membership coefficients and the variances
# and covariances Component<k>:Sigma:<eq_a>:<eq_b> (a <= b, packed by
# column).
.fsur_map <- function(st, design) {
  K <- st$K
  ref <- st$reference %||% K
  M <- st$M
  eq <- st$eq_names
  mem_cols <- design$mem_cols %||% rep(list("(Intercept)"), K)

  # Full coefficients and their reported coefficient g
  full <- do.call(rbind, lapply(seq_len(K), function(k) {
    do.call(rbind, lapply(seq_len(M), function(m) {
      inf <- design$info[[k]][[m]]
      cols <- colnames(design$X[[k]][[m]])
      terms <- inf$column_terms %||% cols
      data.frame(component = k, m = m, equation = eq[m], column = cols,
                 term = terms, name = paste0("Component", k, ":", eq[m],
                                             ":", cols),
                 stringsAsFactors = FALSE)
    }))
  }))
  full$shared <- FALSE
  for (e in names(st$shared)) {
    for (tm in st$shared[[e]]) {
      hit <- full$equation == e & full$term == tm
      if (!any(hit)) {
        stop("`shared`: equation `", e, "` has no term `", tm, "` in any ",
             "class. Use the term labels of the formula (as \"x1\", ",
             "\"(Intercept)\" or a factor's name).", call. = FALSE)
      }
      if (length(unique(full$component[hit])) < 2L) {
        warning("`shared`: term `", tm, "` of equation `", e, "` is in ",
                "only one class, so sharing it has no effect.",
                call. = FALSE)
      }
      full$shared[hit] <- TRUE
    }
  }
  key <- ifelse(full$shared, paste0("Shared:", full$equation, ":",
                                    full$column), full$name)
  g_names <- unique(key)
  g_index <- match(key, g_names)
  n_g <- length(g_names)
  first <- match(seq_len(n_g), g_index)
  g_tab <- data.frame(
    name = g_names, block = "regression",
    component = ifelse(full$shared[first], NA_integer_,
                       full$component[first]),
    equation = full$equation[first], term = full$column[first],
    shared = full$shared[first], stringsAsFactors = FALSE)

  # Restrictions R g = q, solved for one coefficient per restriction
  res <- .fsur_restrictions(st$restrictions, g_names)
  if (is.null(res)) {
    free <- seq_len(n_g)
    Tm <- diag(n_g)
    c_g <- numeric(n_g)
    involved <- logical(n_g)
  } else {
    R <- res$R
    rk <- nrow(R)
    # Eliminate the last coefficients that can be: QR with (limited)
    # pivoting on the reversed columns keeps independent columns first
    rev_i <- rev(seq_len(n_g))
    dep <- sort(rev_i[qr(R[, rev_i, drop = FALSE])$pivot[seq_len(rk)]])
    free <- setdiff(seq_len(n_g), dep)
    Rd <- R[, dep, drop = FALSE]
    Tm <- matrix(0, n_g, length(free))
    Tm[cbind(free, seq_along(free))] <- 1
    Tm[dep, ] <- -solve(Rd, R[, free, drop = FALSE])
    c_g <- numeric(n_g)
    c_g[dep] <- solve(Rd, res$q)
    involved <- colSums(R != 0) > 0
    if (any(involved & !g_tab$shared)) st$symmetric <- FALSE
  }
  g_tab$restricted <- involved
  g_tab$dependent <- !seq_len(n_g) %in% free
  dimnames(Tm) <- list(g_names, g_names[free])

  rows <- list()
  add <- function(name, block, component, equation, term, nat_name,
                  row = NA_integer_, col = NA_integer_,
                  transform = "identity", shared = FALSE,
                  restricted = FALSE) {
    rows[[length(rows) + 1L]] <<- data.frame(
      name = name, block = block, component = component,
      equation = equation, term = term, shared = shared,
      restricted = restricted, row = row, col = col, transform = transform,
      natural = nat_name, stringsAsFactors = FALSE)
  }
  for (j in free) {
    add(g_names[j], "regression", g_tab$component[j], g_tab$equation[j],
        g_tab$term[j], g_names[j], shared = g_tab$shared[j],
        restricted = g_tab$restricted[j])
  }
  if (K > 1L) {
    for (k in setdiff(seq_len(K), ref)) {
      for (tm in mem_cols[[k]]) {
        nm <- paste0("Membership:Component", k, ":", tm)
        add(nm, "membership", k, NA_character_, tm, nm)
      }
    }
  }
  equal <- st$covariance %in% c("equal", "diagonal_equal")
  diag_only <- st$covariance %in% c("diagonal", "diagonal_equal")
  eig <- .fsur_is_eig(st$covariance)
  # Eigen-decomposition families (Phase 10, P4): their own parameters
  if (eig) .fsur_eig_map_rows(st$covariance, K, eq, add)
  for (k in if (eig) integer(0) else if (equal) 1L else seq_len(K)) {
    pre <- if (equal) "Common" else paste0("Component", k)
    comp <- if (equal) NA_integer_ else k
    if (diag_only) {
      for (m in seq_len(M)) {
        add(paste0(pre, ":logSD:", eq[m]), "covariance", comp, eq[m],
            paste0(eq[m], ":", eq[m]),
            paste0(pre, ":Sigma:", eq[m], ":", eq[m]), m, m, "log")
      }
    } else {
      vi <- .fsur_vech_index(M)
      for (j in seq_len(nrow(vi))) {
        r <- vi[j, "row"]
        cc <- vi[j, "col"]
        dg <- r == cc
        add(paste0(pre, if (dg) ":logL:" else ":L:", eq[r], ":", eq[cc]),
            "covariance", comp, NA_character_,
            paste0(eq[cc], ":", eq[r]),
            paste0(pre, ":Sigma:", eq[cc], ":", eq[r]), r, cc,
            if (dg) "log" else "identity")
      }
    }
  }
  # Serial correlation (Phase 11): one autocorrelation per class and
  # equation, rho = tanh(atanhRho)
  if (!is.null(st$time_var)) {
    for (k in seq_len(K)) {
      for (m in seq_len(M)) {
        add(paste0("Component", k, ":atanhRho:", eq[m]), "ar", k, eq[m],
            eq[m], paste0("Component", k, ":rho:", eq[m]),
            transform = "rho")
      }
    }
  }
  # Heavy-tailed classes (Phase 10, P2): per class, the contamination
  # proportion and variance inflation (contaminated normal) or the degrees
  # of freedom (t), on unconstrained scales
  family <- st$family %||% "normal"
  if (family != "normal") {
    for (k in seq_len(K)) {
      pre <- paste0("Component", k)
      if (family == "cn") {
        add(paste0(pre, ":logitAlpha"), "tail", k, NA_character_, "alpha",
            paste0(pre, ":alpha"), transform = "alpha")
        add(paste0(pre, ":logEtaM1"), "tail", k, NA_character_, "eta",
            paste0(pre, ":eta"), transform = "eta")
      } else if (family %in% c("t", "st")) {
        add(paste0(pre, ":logDF"), "tail", k, NA_character_, "df",
            paste0(pre, ":df"), transform = "df")
      }
    }
  }
  # Skewed classes (Phase 11, group 3): the skewness vector delta of each
  # class, one element per equation
  if (.fsur_is_skew(family)) {
    for (k in seq_len(K)) {
      for (m in seq_len(M)) {
        add(paste0("Component", k, ":delta:", eq[m]), "skew", k, eq[m],
            eq[m], paste0("Component", k, ":delta:", eq[m]))
      }
    }
  }
  # Cluster-weighted covariates: their means and covariances by class
  cw_cols <- design$cw$info$columns
  if (!is.null(cw_cols)) {
    .fsur_cw_map_rows(cw_cols, K, st$cw_covariance, add)
  }
  # Random-parameter scales (SPEC 4.4), after the covariance parameters
  rp <- design$rp
  .fsur_rpar_map_rows(rp, add)
  map <- do.call(rbind, rows)
  rownames(map) <- NULL
  reg_theta <- which(map$block == "regression")
  mem_idx <- lapply(seq_len(K), function(k)
    which(map$block == "membership" & map$component == k))
  cov_idx <- lapply(seq_len(K), function(k) {
    if (equal) which(map$block == "covariance") else
      which(map$block == "covariance" & map$component %in% k)
  })
  rp_idx <- lapply(seq_len(K), function(k) {
    if (is.null(rp) || !rp$Q[k]) return(integer(0))
    if (rp$shared) which(map$block == "rpar") else
      which(map$block == "rpar" & map$component %in% k)
  })
  het_idx <- lapply(seq_len(K), function(k) {
    if (is.null(rp) || !rp$Q[k] || is.null(rp$Sh)) return(integer(0))
    if (rp$shared) which(map$block == "hetvar") else
      which(map$block == "hetvar" & map$component %in% k)
  })
  tail_idx <- lapply(seq_len(K), function(k)
    which(map$block == "tail" & map$component %in% k))
  full_idx <- lapply(seq_len(K), function(k) lapply(seq_len(M), function(m)
    which(full$component == k & full$m == m)))
  # The natural-scale parameters: g, then the membership and covariance
  # entries of theta (one natural parameter each), offset by the number of
  # eliminated coefficients
  # (eigen families: the implied variances and covariances replace their
  # parameters); nat_pos is the natural position of each theta element
  other <- map[map$block != "regression", ]
  oth_tab <- data.frame(name = other$natural, block = other$block,
                        component = other$component,
                        equation = other$equation, term = other$term,
                        shared = FALSE, restricted = FALSE,
                        dependent = FALSE, stringsAsFactors = FALSE)
  is_eig <- other$transform %in% c("eig_vol", "eig_shape", "eig_rot")
  nat_pos <- rep(NA_integer_, nrow(map))
  eig_nat <- NULL
  if (any(is_eig)) {
    first <- which(is_eig)[1L]
    common <- st$covariance == "EII"
    vi <- .fsur_vech_index(M)
    sig <- do.call(rbind, lapply(if (common) 1L else seq_len(K),
                                 function(k) {
      pre <- if (common) "Common" else paste0("Component", k)
      data.frame(name = paste0(pre, ":Sigma:", eq[vi[, "col"]], ":",
                               eq[vi[, "row"]]), block = "covariance",
                 component = if (common) NA_integer_ else k,
                 equation = NA_character_,
                 term = paste0(eq[vi[, "col"]], ":", eq[vi[, "row"]]),
                 shared = FALSE, restricted = FALSE, dependent = FALSE,
                 stringsAsFactors = FALSE)
    }))
    before <- seq_len(first - 1L)
    after <- setdiff(which(!is_eig), before)
    oth_tab <- rbind(oth_tab[before, , drop = FALSE], sig,
                     oth_tab[after, , drop = FALSE])
    pos <- integer(nrow(other))
    pos[before] <- n_g + seq_along(before)
    pos[after] <- n_g + length(before) + nrow(sig) + seq_along(after)
    pos[is_eig] <- NA_integer_
    nat_pos[map$block != "regression"] <- pos
    np <- nrow(vi)
    eig_nat <- lapply(if (common) 1L else seq_len(K), function(j)
      list(k = j, pos = n_g + length(before) + (j - 1L) * np + seq_len(np),
           row = vi[, "row"], col = vi[, "col"]))
  } else {
    nat_pos[map$block != "regression"] <- n_g + seq_len(nrow(other))
  }
  nat_tab <- rbind(
    data.frame(name = g_names, block = "regression",
               component = g_tab$component, equation = g_tab$equation,
               term = g_tab$term, shared = g_tab$shared,
               restricted = g_tab$restricted, dependent = g_tab$dependent,
               stringsAsFactors = FALSE),
    oth_tab)
  rownames(nat_tab) <- NULL
  B <- Tm[g_index, , drop = FALSE]
  cwi <- .fsur_cw_index(map, K, st$cw_covariance, cw_cols)
  if (!is.null(cw_cols)) {
    cwi$cw_default <- .fsur_cw_moments(design$cw$X,
                                       design$w_unit[design$unit],
                                       cwi$cw_diag)
  }
  c(cwi, list(table = map, names = map$name, natural = nat_tab$name,
       natural_table = nat_tab, reg_theta = reg_theta, mem_idx = mem_idx,
       cov_idx = cov_idx, full = full, full_idx = full_idx,
       g_names = g_names, g_index = g_index, free = free, Tm = Tm,
       c_g = c_g, B = B, c_full = c_g[g_index],
       simple = is.null(res) && !any(full$shared),
       restrictions = res, nat_offset = n_g - length(free),
       equal = equal, diag_only = diag_only, K = K, M = M, eq_names = eq,
       ref = ref, mem_cols = mem_cols,
       rp_idx = rp_idx, rp_all = which(map$block == "rpar"),
       het_idx = het_idx, het_all = which(map$block == "hetvar"),
       tail_idx = tail_idx, tail_all = which(map$block == "tail"),
       ar_idx = lapply(seq_len(K), function(k)
         which(map$block == "ar" & map$component %in% k)),
       ar_all = which(map$block == "ar"),
       skew_idx = lapply(seq_len(K), function(k)
         which(map$block == "skew" & map$component %in% k)),
       skew_all = which(map$block == "skew"),
       family = family, nat_pos = nat_pos,
       eig = if (eig) st$covariance, eig_nat = eig_nat,
       eig_idx = if (eig) .fsur_eig_index(st$covariance, K, eq, map$name),
       rp_Q = if (is.null(rp)) integer(K) else rp$Q,
       rp_correlated = rp$correlated,
       symmetric = isTRUE(st$symmetric %||% TRUE)))
}

# Linear restrictions R g = q on the coefficients g (names `g_names`):
# a character vector of linear equations in the coefficient names
# ("Class1:y1:x1 = Class2:y1:x1", "2 * Component1:y2:x3 + Shared:y1:x1 =
# 1"; Class<k> and Component<k> are interchangeable), or list(R = matrix,
# q = vector) with one column per coefficient (in coef() order, or matched
# by column names). Redundant restrictions are dropped with a warning;
# inconsistent ones are an error. Returns NULL or list(R, q, labels).
.fsur_restrictions <- function(restrictions, g_names) {
  if (is.null(restrictions) || !length(restrictions)) return(NULL)
  n_g <- length(g_names)
  if (is.character(restrictions)) {
    rows <- lapply(restrictions, .fsur_parse_restriction, g_names = g_names)
    R <- do.call(rbind, lapply(rows, `[[`, "a"))
    q <- vapply(rows, `[[`, numeric(1), "q")
    labels <- restrictions
  } else {
    R <- restrictions[["R"]]
    if (is.null(dim(R))) R <- matrix(R, nrow = 1L)
    if (!is.numeric(R) || anyNA(R)) {
      stop("`restrictions$R` must be a numeric matrix.", call. = FALSE)
    }
    if (!is.null(colnames(R))) {
      cn <- gsub("(^|[^A-Za-z0-9_.:])Class([0-9]+):", "\\1Component\\2:",
                 colnames(R))
      bad <- setdiff(cn, g_names)
      if (length(bad)) {
        stop("Unknown coefficient name(s) in the columns of ",
             "`restrictions$R`: ", toString(bad), ".", call. = FALSE)
      }
      R2 <- matrix(0, nrow(R), n_g)
      R2[, match(cn, g_names)] <- R
      R <- R2
    }
    if (ncol(R) != n_g) {
      stop("`restrictions$R` must have one column per regression ",
           "coefficient (", n_g, ", in the order of coef()), or column ",
           "names.", call. = FALSE)
    }
    q <- restrictions[["q"]] %||% numeric(nrow(R))
    if (!is.numeric(q) || length(q) != nrow(R) || anyNA(q)) {
      stop("`restrictions$q` must be a numeric vector with one value per ",
           "row of `restrictions$R`.", call. = FALSE)
    }
    labels <- paste0("row ", seq_len(nrow(R)))
  }
  dimnames(R) <- list(NULL, g_names)
  rk <- qr(R)$rank
  if (rk == 0L) {
    stop("The restrictions involve no coefficient.", call. = FALSE)
  }
  if (qr(cbind(R, q))$rank > rk) {
    stop("The restrictions are inconsistent: no coefficients satisfy all ",
         "of them.", call. = FALSE)
  }
  if (rk < nrow(R)) {
    keep <- sort(qr(t(R))$pivot[seq_len(rk)])
    warning("The restrictions are linearly dependent; ", nrow(R) - rk,
            " redundant restriction(s) were dropped: ",
            toString(labels[-keep]), ".", call. = FALSE)
    R <- R[keep, , drop = FALSE]
    q <- q[keep]
    labels <- labels[keep]
  }
  if (rk >= n_g) {
    stop("The restrictions fix every regression coefficient; leave at ",
         "least one free.", call. = FALSE)
  }
  list(R = R, q = q, labels = labels)
}

# One restriction "lhs = rhs": the coefficient names are replaced by
# placeholders (longest first), the expression is evaluated, and its
# linearity is checked at a random point.
.fsur_parse_restriction <- function(txt, g_names) {
  sides <- strsplit(txt, "=", fixed = TRUE)[[1L]]
  if (length(sides) != 2L || grepl("==", txt, fixed = TRUE)) {
    stop("Restriction \"", txt, "\" must be one equation with a single ",
         "'=', as \"Class1:y1:x1 = Class2:y1:x1\".", call. = FALSE)
  }
  s <- paste0("(", sides[1L], ") - (", sides[2L], ")")
  s <- gsub("(^|[^A-Za-z0-9_.:])Class([0-9]+):", "\\1Component\\2:", s)
  ph <- paste0(".fsurB", seq_along(g_names), ".")
  for (j in order(-nchar(g_names))) {
    s <- gsub(g_names[j], ph[j], s, fixed = TRUE)
  }
  expr <- tryCatch(str2lang(s), error = function(e) NULL)
  f <- function(v) {
    env <- list2env(stats::setNames(as.list(v), ph), parent = baseenv())
    eval(expr, env)
  }
  c0 <- if (!is.null(expr)) tryCatch(f(numeric(length(ph))),
                                     error = function(e) NULL)
  if (is.null(c0) || !is.numeric(c0) || length(c0) != 1L) {
    stop("Could not read restriction \"", txt, "\": use coefficient names ",
         "as in coef(), numbers, +, - and *, as \"Class1:y1:x1 = ",
         "Class2:y1:x1\".", call. = FALSE)
  }
  a <- vapply(seq_along(ph), function(j) {
    e <- numeric(length(ph))
    e[j] <- 1
    f(e) - c0
  }, numeric(1))
  v <- .fsur_probe_point(length(ph))
  if (abs(f(v) - (c0 + sum(a * v))) > 1e-8 * (1 + abs(c0) + sum(abs(a)))) {
    stop("Restriction \"", txt, "\" is not linear in the coefficients.",
         call. = FALSE)
  }
  if (all(a == 0)) {
    stop("Restriction \"", txt, "\" involves no coefficient.",
         call. = FALSE)
  }
  list(a = a, q = -c0)
}

# A fixed, RNG-free point for the linearity check (the caller's random
# numbers are never used).
.fsur_probe_point <- function(n) {
  (seq_len(n) * 0.6180339887) %% 1 + 0.25
}

# Full regression coefficients (vector in the order of map$full) from
# theta.
.fsur_beta_full <- function(theta, map) {
  if (map$simple) return(unname(theta[map$reg_theta]))
  drop(map$B %*% theta[map$reg_theta]) + map$c_full
}

# Parameters of theta as lists: beta[[k]][[m]] (named vectors), gamma[[k]]
# (membership coefficients; zeros for the reference), L[[k]]
# (lower-triangular Cholesky factor of Sigma_k) and Sigma[[k]].
.fsur_unpack <- function(theta, map) {
  K <- map$K
  M <- map$M
  tab <- map$table
  bf <- .fsur_beta_full(theta, map)
  beta <- lapply(seq_len(K), function(k) lapply(seq_len(M), function(m) {
    i <- map$full_idx[[k]][[m]]
    stats::setNames(bf[i], map$full$column[i])
  }))
  L <- lapply(seq_len(K), function(k) {
    if (!is.null(map$eig)) {
      S <- .fsur_eig_build(theta, map, k)$Sigma
      Lk <- tryCatch(t(chol(S)), error = function(e)
        matrix(NA_real_, M, M))
      return(Lk)
    }
    i <- map$cov_idx[[k]]
    Lk <- matrix(0, M, M)
    v <- theta[i]
    lg <- tab$transform[i] == "log"
    v[lg] <- exp(v[lg])
    Lk[cbind(tab$row[i], tab$col[i])] <- v
    Lk
  })
  Sigma <- lapply(L, function(Lk) {
    S <- tcrossprod(Lk)
    dimnames(S) <- list(map$eq_names, map$eq_names)
    S
  })
  gamma <- lapply(seq_len(K), function(k) {
    g <- stats::setNames(numeric(length(map$mem_cols[[k]])),
                         map$mem_cols[[k]])
    i <- map$mem_idx[[k]]
    if (length(i)) g[] <- theta[i]
    g
  })
  # Cholesky factors of the random-parameter covariances (NULL for a class
  # without random terms)
  Lr <- lapply(seq_len(K), function(k) {
    i <- map$rp_idx[[k]]
    Q <- map$rp_Q[k]
    if (!Q) return(NULL)
    Lk <- matrix(0, Q, Q)
    Lk[cbind(tab$row[i], tab$col[i])] <- theta[i]
    Lk
  })
  # Coefficients of the heterogeneity in the scales (NULL without)
  phi <- lapply(seq_len(K), function(k) {
    i <- map$het_idx[[k]]
    if (length(i)) unname(theta[i])
  })
  # Autocorrelations of the errors (zero without serial correlation)
  rho <- lapply(seq_len(K), function(k) {
    i <- map$ar_idx[[k]]
    if (length(i)) tanh(unname(theta[i])) else numeric(M)
  })
  list(beta = beta, gamma = gamma, L = L, Sigma = Sigma, Lr = Lr,
       phi = phi, rho = rho, tail = .fsur_tail_unpack(theta, map),
       skew = .fsur_skew_unpack(theta, map),
       cw = .fsur_cw_unpack(theta, map),
       theta = if (!is.null(map$eig)) theta)
}

# The free regression coefficients of full coefficients (vector in the
# order of map$full): each reported coefficient is the mean of its full
# coefficients (a shared coefficient of components that disagree, as in
# starting values, is averaged), and the free coefficients are taken from
# them (eliminated coefficients follow from the restrictions).
.fsur_theta_reg <- function(bf, map) {
  if (map$simple) return(bf)
  g <- as.vector(tapply(bf, factor(map$g_index,
                                   levels = seq_along(map$g_names)), mean))
  g[map$free]
}

# theta from regression coefficients (list by component and equation),
# covariance matrices (list by component) and membership coefficients
# (list by component; NULL gives equal proportions). With a symmetric
# membership specification the coefficients are taken relative to the
# reference's (so that a relabelling re-expresses them against the fixed
# reference position); otherwise the reference's are ignored.
.fsur_pack <- function(beta, Sigma, map, gamma = NULL, Lr = NULL,
                       phi = NULL, tail = NULL, cw = NULL, rho = NULL,
                       skew = NULL) {
  theta <- numeric(length(map$names))
  names(theta) <- map$names
  tab <- map$table
  bf <- numeric(nrow(map$full))
  for (k in seq_len(map$K)) {
    for (m in seq_len(map$M)) {
      bf[map$full_idx[[k]][[m]]] <- beta[[k]][[m]]
    }
  }
  theta[map$reg_theta] <- .fsur_theta_reg(bf, map)
  if (!is.null(gamma)) {
    for (k in seq_len(map$K)) {
      i <- map$mem_idx[[k]]
      g_ref <- gamma[[map$ref]]
      if (length(i)) {
        theta[i] <- gamma[[k]] - if (length(g_ref)) g_ref else 0
      }
    }
  }
  if (!is.null(map$eig)) theta <- .fsur_eig_pack(theta, map, Sigma)
  for (k in if (!is.null(map$eig)) integer(0) else if (map$equal) 1L else
         seq_len(map$K)) {
    i <- map$cov_idx[[k]]
    S <- Sigma[[k]]
    Lk <- if (map$diag_only) diag(sqrt(diag(S)), map$M) else
      t(chol(S))
    v <- Lk[cbind(tab$row[i], tab$col[i])]
    lg <- tab$transform[i] == "log"
    v[lg] <- log(v[lg])
    theta[i] <- v
  }
  # Random-parameter scales: the free elements of each L_k (zero when
  # `Lr` is NULL)
  if (!is.null(Lr)) {
    for (k in seq_len(map$K)) {
      i <- map$rp_idx[[k]]
      if (length(i)) theta[i] <- Lr[[k]][cbind(tab$row[i], tab$col[i])]
    }
  }
  # Heterogeneity in the scales (zero when `phi` is NULL)
  if (!is.null(phi)) {
    for (k in seq_len(map$K)) {
      i <- map$het_idx[[k]]
      if (length(i) && !is.null(phi[[k]])) theta[i] <- phi[[k]]
    }
  }
  # Autocorrelations (zero when `rho` is NULL)
  if (!is.null(rho) && length(map$ar_all)) {
    for (k in seq_len(map$K)) {
      theta[map$ar_idx[[k]]] <- atanh(rho[[k]])
    }
  }
  # Heavy-tailed classes (the default starting values when `tail` is NULL)
  if (length(map$tail_all)) theta <- .fsur_tail_pack(theta, map, tail)
  # Skewed classes (zero skewness when `skew` is NULL)
  theta <- .fsur_skew_pack(theta, map, skew)
  # Cluster-weighted covariates (the overall moments when `cw` is NULL)
  if (!is.null(map$cw_cols)) theta <- .fsur_cw_pack(theta, map, cw)
  theta
}

# Natural-scale parameters (coef() order and names) from theta: the
# regression coefficients g, then one natural parameter per other element
# of theta at its position `nat_pos` (the eigen families' variances and
# covariances at `eig_nat`).
.fsur_natural <- function(theta, map) {
  tab <- map$table
  g <- drop(map$Tm %*% theta[map$reg_theta]) + map$c_g
  out <- numeric(length(map$natural))
  out[seq_along(g)] <- g
  oth <- setdiff(seq_along(theta), map$reg_theta)
  oth <- oth[!is.na(map$nat_pos[oth])]
  out[map$nat_pos[oth]] <- theta[oth]
  cv <- which(tab$block == "covariance")
  if (length(cv)) {
    S <- .fsur_unpack(theta, map)$Sigma
    if (!is.null(map$eig)) {
      for (en in map$eig_nat) {
        out[en$pos] <- S[[en$k]][cbind(en$row, en$col)]
      }
    } else {
      for (k in if (map$equal) 1L else seq_len(map$K)) {
        i <- map$cov_idx[[k]]
        out[map$nat_pos[i]] <- S[[k]][cbind(tab$row[i], tab$col[i])]
      }
    }
  }
  if (length(map$tail_all)) {
    i <- map$tail_all
    out[map$nat_pos[i]] <- .fsur_tail_natural(theta[i], tab$transform[i])
  }
  if (length(map$ar_all)) {
    i <- map$ar_all
    out[map$nat_pos[i]] <- tanh(theta[i])
  }
  if (!is.null(map$cw_cols)) {
    cw <- .fsur_cw_unpack(theta, map)
    for (k in if (map$cw_equal) 1L else seq_len(map$K)) {
      i <- map$cw_cov_idx[[k]]
      out[map$nat_pos[i]] <- cw[[k]]$Psi[cbind(tab$row[i], tab$col[i])]
    }
  }
  names(out) <- map$natural
  out
}

# d vech(L L') / d theta' for the map rows `rows` of a (log-)Cholesky
# factor L: rows and columns follow the rows of the map (natural entry
# [r, c] of L L', theta element L[s, t], on the log scale for "log").
.fsur_chol_jacobian <- function(Lk, rows) {
  na <- nrow(rows)
  J <- matrix(0, na, na)
  for (a in seq_len(na)) {
    r <- rows$row[a]
    cc <- rows$col[a]
    for (b in seq_len(na)) {
      s <- rows$row[b]
      t <- rows$col[b]
      # d (sum_u L[r,u] L[c,u]) / d L[s,t]
      d <- (if (r == s) Lk[cc, t] else 0) + (if (cc == s) Lk[r, t] else 0)
      if (rows$transform[b] == "log") d <- d * Lk[s, t]
      J[a, b] <- d
    }
  }
  J
}

# Jacobian d natural / d theta': the restriction matrix Tm for the
# regression coefficients, the identity for the membership coefficients,
# and, for Sigma = L L' with log-scale diagonal elements of L, the
# derivatives of the variances and covariances (the analytic d Sigma /
# d theta of the eigen families). Square unless restrictions eliminate
# coefficients or an eigen family has fewer parameters than variances and
# covariances.
.fsur_natural_jacobian <- function(theta, map) {
  p <- length(theta)
  J <- matrix(0, length(map$natural), p)
  J[seq_len(nrow(map$Tm)), map$reg_theta] <- map$Tm
  oth <- setdiff(seq_len(p), map$reg_theta)
  oth <- oth[!is.na(map$nat_pos[oth])]
  J[cbind(map$nat_pos[oth], oth)] <- 1
  tab <- map$table
  if (!is.null(map$eig)) {
    for (en in map$eig_nat) {
      k <- en$k
      ds <- .fsur_eig_dsigma(.fsur_eig_build(theta, map, k), map, k)
      idx <- unlist(map$eig_idx[[k]])
      for (t in seq_along(idx)) {
        J[en$pos, idx[t]] <- ds[[t]][cbind(en$row, en$col)]
      }
    }
  } else {
    L <- .fsur_unpack(theta, map)$L
    for (k in if (map$equal) 1L else seq_len(map$K)) {
      i <- map$cov_idx[[k]]
      J[map$nat_pos[i], i] <- .fsur_chol_jacobian(L[[k]], tab[i, ])
    }
  }
  for (i in map$tail_all) {
    J[map$nat_pos[i], i] <- .fsur_tail_natural(theta[i], tab$transform[i],
                                               deriv = TRUE)
  }
  for (i in map$ar_all) J[map$nat_pos[i], i] <- 1 - tanh(theta[i])^2
  if (!is.null(map$cw_cols)) {
    cw <- .fsur_cw_unpack(theta, map)
    for (k in if (map$cw_equal) 1L else seq_len(map$K)) {
      i <- map$cw_cov_idx[[k]]
      J[map$nat_pos[i], i] <- .fsur_chol_jacobian(cw[[k]]$L, tab[i, ])
    }
  }
  dimnames(J) <- list(map$natural, map$names)
  J
}
