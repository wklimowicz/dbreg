# S3 methods for dbglm objects

#' Print method for dbglm objects
#'
#' @param x A `dbglm` object.
#' @param fe Ignored (fixed effects are always absorbed in `dbglm`).
#' @param ... Additional arguments (currently unused).
#' @md
#' @export
print.dbglm = function(x, fe = FALSE, ...) {
  ct = x[["coeftable"]]
  fam = x[["family"]]
  fam_name = if (!is.null(fam)) fam[["family"]] else "glm"
  link_name = if (!is.null(fam)) fam[["link"]] else "canonical"
  is_gaussian = identical(tolower(fam_name), "gaussian")
  stat_col = if (is_gaussian) "t value" else "z value"
  p_col = if (is_gaussian) "Pr(>|t|)" else "Pr(>|z|)"
  colnames(ct) = c("Estimate", "Std. Error", stat_col, p_col)

  se_type = attr(x[["vcov"]], "type")
  n_clusters = attr(x[["vcov"]], "n_clusters")
  se_type = format_vcov_label(se_type, n_clusters)

  strat_label = switch(
    as.character(x[["strategy"]]),
    "compress" = "Compressed",
    "demean" = "Demeaned",
    "moments" = "Moments-based",
    "Database"
  )
  cat(sprintf(
    "%s GLM estimation, family = %s (%s), Dep. Var.: %s\n",
    strat_label, fam_name, link_name, x[["yvar"]]
  ))
  if (identical(x[["strategy"]], "compress")) {
    cat(
      "Observations.:",
      prettyNum(x[["nobs_orig"]], big.mark = ","),
      "(original) |",
      prettyNum(x[["nobs"]], big.mark = ","),
      "(compressed)\n"
    )
  } else {
    cat("Observations.:", prettyNum(x[["nobs_orig"]], big.mark = ","), "\n")
  }
  if (length(x[["fe"]]) > 0L) {
    fe_lbls = if (!is.null(x[["n_fe_levels"]])) {
      paste0(x[["fe"]], " (", prettyNum(x[["n_fe_levels"]], big.mark = ","), ")")
    } else {
      x[["fe"]]
    }
    cat("Fixed-effects:", paste(fe_lbls, collapse = ", "), "\n")
  }
  cat("Standard Errors:", se_type, "\n")

  print_coeftable(ct, gof_vals = NULL, has_fes = !is.null(x[["fe"]]))

  dev = x[["deviance"]]
  null_dev = x[["null.deviance"]]
  iters = x[["iterations"]]
  if (is.finite(dev)) {
    conv_tag = if (isFALSE(x[["converged"]])) "  [NOT CONVERGED]" else ""
    if (is.finite(null_dev)) {
      cat(sprintf(
        "Deviance: %s   Null deviance: %s   Iterations: %d%s\n",
        format(round(dev, 4), big.mark = ","),
        format(round(null_dev, 4), big.mark = ","),
        iters, conv_tag
      ))
    } else {
      cat(sprintf(
        "Deviance: %s   Iterations: %d%s\n",
        format(round(dev, 4), big.mark = ","),
        iters, conv_tag
      ))
    }
  }

  collin_vars = x[["collin.var"]]
  if (length(collin_vars) > 0L) {
    n_collin = length(collin_vars)
    vars_str = paste(collin_vars, collapse = ", ")
    if (n_collin == 1L) {
      cat(sprintf("1 variable was removed because of collinearity (%s)\n", vars_str))
    } else {
      cat(sprintf("%d variables were removed because of collinearity (%s)\n", n_collin, vars_str))
    }
  }
  invisible(ct)
}

#' Summary method for dbglm objects
#'
#' @param object A `dbglm` object.
#' @param ... Additional arguments (currently unused).
#' @return The `dbglm` object (for consistent printing of the regression table).
#' @md
#' @export
summary.dbglm = function(object, ...) {
  object
}

#' Log-likelihood method for dbglm objects
#'
#' @param object A `dbglm` object.
#' @param ... Additional arguments (currently unused).
#' @return An object of class `"logLik"` with attributes `df` and `nobs`.
#' @importFrom stats logLik
#' @md
#' @export
logLik.dbglm = function(object, ...) {
  fam_name = if (!is.null(object[["family"]])) tolower(object[["family"]][["family"]]) else ""
  ll = object[["loglik"]]
  if (is.null(ll) || !is.finite(ll)) {
    ll = if (identical(fam_name, "binomial")) {
      -0.5 * as.numeric(object[["deviance"]])
    } else {
      NA_real_
    }
  }
  p_kept = nrow(object[["coeftable"]])
  n_fe_levels = object[["n_fe_levels"]]
  df_fe = if (length(n_fe_levels) > 0L) (sum(n_fe_levels) - (length(n_fe_levels) - 1L)) else 0
  extra_df = if (identical(fam_name, "gaussian")) 1L else 0L
  val = as.numeric(ll)
  attr(val, "df") = as.numeric(p_kept + df_fe + extra_df)
  attr(val, "nobs") = as.numeric(object[["nobs_orig"]])
  class(val) = "logLik"
  val
}

#' Predict method for dbglm objects
#'
#' @param object A `dbglm` object.
#' @param newdata Data frame for predictions (required).
#' @param type Scale of predictions: `"link"` (linear predictor) or
#'   `"response"` (fitted mean via `family$linkinv`). Default is `"link"`,
#'   matching [stats::predict.glm()].
#' @param ... Additional arguments (currently unused).
#' @return A numeric vector of predictions.
#' @importFrom stats model.matrix model.frame na.pass reformulate terms formula coef
#' @md
#' @export
predict.dbglm = function(object, newdata = NULL, type = c("link", "response"), ...) {
  type = match.arg(type)
  if (is.null(newdata)) {
    stop("newdata is required for dbglm predictions.", call. = FALSE)
  }
  betas = coef(object)
  fml = object[["fml"]]
  intercept = "(Intercept)" %in% names(betas)
  terms_rhs = attr(terms(formula(fml, lhs = 0, rhs = 1)), "term.labels")

  # Restore stored factor levels so single-row or subsetted newdata builds valid contrasts
  fl = object[["factor_levels"]]
  if (length(fl)) {
    for (nm in intersect(names(fl), names(newdata))) {
      lvls = as.character(fl[[nm]])
      if (length(lvls) >= 2L) {
        newdata[[nm]] = factor(as.character(newdata[[nm]]), levels = lvls)
      }
    }
  }

  i_cols = object[["i_columns"]]
  if (NROW(i_cols)) {
    terms_rhs = terms_rhs[vapply(terms_rhs, function(t) is.null(parse_i_term(t)), logical(1))]
    for (k in seq_len(nrow(i_cols))) {
      col = as.numeric(as.character(newdata[[i_cols[["var"]][k]]]) == i_cols[["level"]][k])
      if (!is.na(i_cols[["by"]][k])) col = col * newdata[[i_cols[["by"]][k]]]
      newdata[[i_cols[["name"]][k]]] = col
    }
    terms_rhs = c(terms_rhs, paste0("`", i_cols[["name"]], "`"))
  }
  if (!length(terms_rhs)) terms_rhs = "1"
  fml_mm = reformulate(terms_rhs, intercept = intercept)
  mf = stats::model.frame(fml_mm, data = newdata, na.action = stats::na.pass)
  mm = model.matrix(fml_mm, data = mf)
  if (NROW(i_cols)) {
    is_i = colnames(mm) %in% paste0("`", i_cols[["name"]], "`")
    colnames(mm)[is_i] = gsub("`", "", colnames(mm)[is_i], fixed = TRUE)
  }
  missing_cols = setdiff(names(betas), colnames(mm))
  if (length(missing_cols)) {
    stop(
      "predict.dbglm() could not rebuild the design for coefficient(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  mm = mm[, names(betas), drop = FALSE]
  eta = as.vector(mm %*% betas)
  off_var = object[["offset"]]
  if (!is.null(off_var)) {
    if (!off_var %in% names(newdata)) {
      stop("Offset column '", off_var, "' not found in `newdata`.", call. = FALSE)
    }
    eta = eta + as.numeric(newdata[[off_var]])
  }
  if (length(object[["fe"]]) > 0L) {
    message("Fixed effects were absorbed during estimation; returning covariate index without FE intercepts.")
  }
  if (identical(type, "response")) {
    return(object[["family"]][["linkinv"]](eta))
  }
  eta
}

#' Confidence intervals for dbglm objects
#'
#' Uses normal (`qnorm`) quantiles for non-Gaussian GLMs (Poisson, Binomial)
#' and Student-t (`qt`) quantiles for Gaussian models.
#'
#' @param object A `dbglm` object.
#' @param parm Parameter specification (names or indices).
#' @param level Confidence level strictly between 0 and 1 (default `0.95`).
#' @param ... Additional arguments (currently unused).
#' @return A matrix with lower and upper confidence bounds.
#' @importFrom stats qnorm qt
#' @md
#' @export
confint.dbglm = function(object, parm, level = 0.95, ...) {
  validate_confidence_level(level)
  ct = object[["coeftable"]]
  cf = ct[, "estimate"]
  ses = ct[, "std.error"]
  fam_name = if (!is.null(object[["family"]])) tolower(object[["family"]][["family"]]) else ""
  a = (1 - level) / 2
  crit = if (identical(fam_name, "gaussian")) {
    stats::qt(1 - a, max(object[["df_residual"]], 1))
  } else {
    stats::qnorm(1 - a)
  }
  ci = cbind(cf - crit * ses, cf + crit * ses)
  rownames(ci) = rownames(ct)
  colnames(ci) = sprintf("%.1f %%", 100 * c(a, 1 - a))
  if (!missing(parm)) {
    ci = ci[parm, , drop = FALSE]
  }
  ci
}

#' Glance tidier for dbglm objects
#'
#' @param x A `dbglm` object.
#' @param ... Additional arguments (currently unused).
#' @return A one-row `data.frame` of model-level GLM summaries.
#' @importFrom generics glance
#' @importFrom stats AIC BIC logLik
#' @md
#' @export
glance.dbglm = function(x, ...) {
  ll = logLik(x)
  data.frame(
    null.deviance = as.numeric(x[["null.deviance"]]),
    deviance = as.numeric(x[["deviance"]]),
    logLik = as.numeric(ll),
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    nobs = as.numeric(x[["nobs_orig"]]),
    df.residual = as.numeric(x[["df_residual"]]),
    converged = isTRUE(x[["converged"]]),
    iterations = as.integer(x[["iterations"]]),
    row.names = NULL
  )
}
