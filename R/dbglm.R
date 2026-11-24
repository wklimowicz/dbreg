# Generalized Linear Models on Database Backends (dbglm)
#
# Provides an idiomatic dbglm() estimator supporting:
# 1. strategy = "compress": 1-query SQL sufficient-statistic grouping for
#    discrete or cell-constant 0-FE and HDFE models (Poisson, Binomial, Gaussian)
#    solved via compiled C++17 / OpenMP HDFE-IRLS.
# 2. strategy = "demean": C++17 / OpenMP HDFE-IRLS on DuckDB (with compressed-cell
#    fast path on both DuckDB and Spark/remote backends).
# 3. strategy = "moments": 0-FE SQL sufficient-statistic IRLS (1 ungrouped SQL
#    aggregation pass per Newton/Fisher step on any DBI backend).

#' Control parameters for dbglm()
#'
#' @param glm_tol Relative deviance convergence tolerance (default `1e-8`).
#' @param score_tol Score convergence tolerance (default `1e-8`).
#' @param glm_max_iter Maximum number of outer IRLS iterations (default `100L`).
#' @param step_max_halvings Maximum number of step-halvings per IRLS step (default `25L`).
#' @param collin_tol Collinearity pivoted-Cholesky/QR tolerance (default `1e-10`).
#' @param fe_tol Inner fixed-effect demeaning tolerance (default `getOption("dbreg.ap_tol", 1e-10)`).
#' @param fe_max_iter Maximum inner fixed-effect solver iterations (default `1000L`).
#' @param ... Additional control parameters (accepted for compatibility).
#' @return A list of validated control parameters.
#' @md
#' @export
dbglm_control = function(
  glm_tol = 1e-8,
  score_tol = 1e-8,
  glm_max_iter = 100L,
  step_max_halvings = 25L,
  collin_tol = 1e-10,
  fe_tol = getOption("dbreg.ap_tol", 1e-10),
  fe_max_iter = 1000L,
  ...
) {
  list(
    glm_tol = as.numeric(glm_tol),
    score_tol = as.numeric(score_tol),
    glm_max_iter = as.integer(glm_max_iter),
    step_max_halvings = as.integer(step_max_halvings),
    collin_tol = as.numeric(collin_tol),
    fe_tol = as.numeric(fe_tol),
    fe_max_iter = as.integer(fe_max_iter)
  )
}

#' Normalize a GLM family specification
#' @keywords internal
resolve_dbglm_family = function(family) {
  if (is.character(family)) {
    fam_str = tolower(family[1L])
    family = switch(
      fam_str,
      "poisson" = stats::poisson(),
      "binomial" = stats::binomial(),
      "logit" = stats::binomial(link = "logit"),
      "probit" = stats::binomial(link = "probit"),
      "cloglog" = stats::binomial(link = "cloglog"),
      "gaussian" = stats::gaussian(),
      "normal" = stats::gaussian(),
      stop("Unsupported family: ", family[1L], call. = FALSE)
    )
  } else if (is.function(family)) {
    family = family()
  }
  if (!inherits(family, "family")) {
    stop("`family` must be a stats::family object, family function, or character string.", call. = FALSE)
  }
  fam_name = tolower(family[["family"]])
  link_name = tolower(family[["link"]])
  family_code = if (fam_name == "poisson" && link_name == "log") {
    1L
  } else if (fam_name == "binomial" && link_name == "logit") {
    2L
  } else if (fam_name == "gaussian" && link_name == "identity") {
    3L
  } else if (fam_name == "binomial" && link_name == "probit") {
    4L
  } else if (fam_name == "binomial" && link_name == "cloglog") {
    5L
  } else {
    stop(
      sprintf("Unsupported family/link combination in dbglm(): %s(%s).", family[["family"]], family[["link"]]),
      call. = FALSE
    )
  }
  list(
    family_obj = family,
    family = fam_name,
    link = link_name,
    code = family_code
  )
}

#' Parse ssc argument for dbglm (supports character or fixest::ssc list)
#' @keywords internal
parse_dbglm_ssc = function(ssc, vcov_type, has_fe = FALSE) {
  if (is.list(ssc)) {
    k_adj = isTRUE(ssc[["K.adj"]])
    k_fixef = if (is.null(ssc[["K.fixef"]])) "nested" else as.character(ssc[["K.fixef"]][1L])
    if (identical(k_fixef, "nonnested")) k_fixef = "nested"
    g_adj = if (is.null(ssc[["G.adj"]])) TRUE else isTRUE(ssc[["G.adj"]])
    return(list(k_adj = k_adj, k_fixef = k_fixef, g_adj = g_adj))
  }
  if (is.character(ssc)) {
    ssc_val = tolower(ssc[1L])
    if (identical(ssc_val, "nonnested")) ssc_val = "nested"
    ssc_val = match.arg(ssc_val, c("nested", "full", "none"))
    if (ssc_val == "none") {
      return(list(k_adj = FALSE, k_fixef = "none", g_adj = FALSE))
    }
    return(list(
      k_adj = (isTRUE(has_fe) || vcov_type != "iid"),
      k_fixef = ssc_val,
      g_adj = TRUE
    ))
  }
  stop("`ssc` must be 'nested', 'full', 'none', or a list.", call. = FALSE)
}

#' Build coefficient table for dbglm fits
#' @keywords internal
gen_coeftable_glm = function(betahat, vcov_mat, df_residual, family_code) {
  coefs = as.numeric(betahat)
  names(coefs) = standardize_coef_names(rownames(betahat))
  ses = sqrt(pmax(Matrix::diag(vcov_mat), 0))
  stats_val = coefs / ses
  pvals = if (family_code == 3L) {
    2 * stats::pt(-abs(stats_val), max(df_residual, 1))
  } else {
    2 * stats::pnorm(-abs(stats_val))
  }
  cbind(estimate = coefs, std.error = ses, statistic = stats_val, p.value = pvals)
}

#' Compute GLM variance-covariance matrix from bread and optional score meat
#' @keywords internal
compute_glm_vcov = function(
  vcov_type,
  bread,
  meat,
  family_code,
  deviance,
  df_res,
  n_total,
  n_params,
  n_clusters,
  ssc_parsed
) {
  if (vcov_type == "iid") {
    if (family_code == 3L) {
      disp = deviance / max(df_res, 1)
      scale_k = 1.0
    } else {
      disp = 1.0
      scale_k = if (isTRUE(ssc_parsed[["k_adj"]])) ((n_total - 1) / max(n_total - n_params, 1)) else 1.0
    }
    vcov_mat = (disp * scale_k) * bread
    attr(vcov_mat, "type") = "iid"
  } else if (vcov_type == "hc1") {
    scale_k = if (isTRUE(ssc_parsed[["k_adj"]])) (n_total / max(n_total - n_params, 1)) else 1.0
    vcov_mat = as.matrix(scale_k * (bread %*% meat %*% bread))
    attr(vcov_mat, "type") = "hc1"
  } else if (vcov_type == "cluster") {
    g_scale = if (isTRUE(ssc_parsed[["g_adj"]]) && n_clusters > 1) (n_clusters / (n_clusters - 1)) else 1.0
    k_scale = if (isTRUE(ssc_parsed[["k_adj"]])) ((n_total - 1) / max(n_total - n_params, 1)) else 1.0
    vcov_mat = as.matrix((g_scale * k_scale) * (bread %*% meat %*% bread))
    attr(vcov_mat, "type") = "cluster"
    attr(vcov_mat, "n_clusters") = n_clusters
  } else {
    stop("Unsupported vcov_type: ", vcov_type, call. = FALSE)
  }
  dimnames(vcov_mat) = dimnames(bread)
  vcov_mat
}

#' Fit a Generalized Linear Model on a Database Backend
#'
#' Estimates Poisson (log-link / PPML), Binomial (logit, probit, or cloglog link),
#' or Gaussian (identity-link) generalized linear models with optional
#' high-dimensional fixed effects on a database connection (DuckDB, Apache Spark /
#' Databricks, Postgres, etc.) or in-memory data frame.
#'
#' @inheritParams dbreg
#' @param family A [stats::family] object (`poisson()`, `binomial()`,
#'   `binomial("probit")`, `binomial("cloglog")`, `gaussian()`),
#'   family function, or character string (`"poisson"`, `"binomial"`, `"logit"`,
#'   `"probit"`, `"cloglog"`, `"gaussian"`).
#' @param offset Optional character column name or one-sided formula (`~offset_col`)
#'   specifying an offset with coefficient fixed to 1.
#' @param vcov Character string (`"iid"`, `"hc1"`, `"hetero"`) or one-sided
#'   cluster formula (`~cluster_var`). Note that `strategy = "compress"` requires
#'   `vcov = "iid"`.
#' @param ssc Small-sample correction: `"nested"` (default), `"full"`, `"none"`,
#'   or a `fixest::ssc()` list.
#' @param fixef_rm Fixed-effect separation policy: `"none"` (default) or
#'   `"perfect_fit"` (drops separated FE groups with zero outcome sum in Poisson
#'   or all-0/all-1 outcome in Binomial, plus iteratively separated observations).
#' @param strategy Execution strategy: `"auto"` (default), `"compress"`
#'   (1-query SQL sufficient-statistic cell grouping + C++ HDFE-IRLS), `"demean"`
#'   (C++17 / OpenMP HDFE-IRLS), or `"moments"` (0-FE SQL sufficient-statistic IRLS).
#' @param compress_ratio Maximum compressed-cell ratio (cells / original rows)
#'   under `strategy = "auto"` (default `0.85` when `NULL`).
#' @param compress_nmax Maximum number of compressed cells before falling back
#'   from `strategy = "compress"` (default `250000L`; capped at `300000L` on
#'   DuckDB and `50000L` on remote backends).
#' @param tol Outer IRLS convergence tolerance (default `1e-8`).
#' @param max_iter Maximum outer IRLS iterations (default `100L`).
#' @param control Optional control list from [dbglm_control()]. Explicit `tol`
#'   and `max_iter` arguments override the corresponding fields in `control`.
#' @return An object of class `c("dbglm", "dbreg")`.
#' @md
#' @export
dbglm = function(
  fml,
  conn = NULL,
  table = NULL,
  data = NULL,
  path = NULL,
  family = stats::poisson(),
  weights = NULL,
  offset = NULL,
  vcov = "iid",
  cluster = NULL,
  ssc = c("nested", "full", "none"),
  fixef_rm = c("none", "perfect_fit"),
  strategy = c("auto", "compress", "moments", "demean"),
  compress_ratio = NULL,
  compress_nmax = 250000L,
  tol = 1e-8,
  max_iter = 100L,
  control = NULL,
  sql_only = FALSE,
  data_only = FALSE,
  drop_missings = TRUE,
  verbose = getOption("dbreg.verbose", FALSE),
  ...
) {
  strategy = match.arg(strategy)
  fixef_rm = match.arg(fixef_rm)
  fam_info = resolve_dbglm_family(family)

  if (!is.null(control)) {
    ctrl = do.call(dbglm_control, control)
    if (!missing(tol)) ctrl[["glm_tol"]] = as.numeric(tol)
    if (!missing(max_iter)) ctrl[["glm_max_iter"]] = as.integer(max_iter)
  } else {
    ctrl = dbglm_control(glm_tol = tol, glm_max_iter = max_iter)
  }
  tol = ctrl[["glm_tol"]]
  max_iter = ctrl[["glm_max_iter"]]
  control = ctrl
  if (inherits(weights, "formula")) weights = all.vars(weights)[1L]
  if (inherits(offset, "formula")) offset = all.vars(offset)[1L]

  vcov_parsed = parse_vcov_args(vcov, cluster, valid_types = c("iid", "hc1", "hetero"))
  vcov_type_req = if (identical(vcov_parsed[["vcov_type"]], "hetero")) "hc1" else vcov_parsed[["vcov_type"]]
  cluster_var = vcov_parsed[["cluster_var"]]
  ssc_parsed = NULL

  inputs = new.env(parent = emptyenv())
  env2env(
    environment(),
    inputs,
    c(
      "fml", "conn", "table", "data", "path", "weights", "offset",
      "vcov_type_req", "cluster_var", "ssc", "ssc_parsed", "fixef_rm",
      "strategy", "sql_only", "data_only", "compress_ratio", "compress_nmax",
      "drop_missings", "verbose", "fam_info", "tol", "max_iter", "control"
    )
  )
  inputs[["caller"]] = "dbglm"
  on.exit(release_db_setup(inputs[["conn"]], inputs[["own_conn"]], inputs[["registered_table"]]), add = TRUE)

  process_dbglm_inputs(inputs)
  inputs[["ssc_parsed"]] = parse_dbglm_ssc(ssc, vcov_type_req, has_fe = length(inputs[["fe"]]) > 0L)

  table_ref = sub("^FROM\\s+", "", inputs[["from_statement"]], ignore.case = TRUE)
  sql_design = sql_model_matrix(
    inputs[["fml"]],
    inputs[["conn"]],
    table_ref,
    expand = "all",
    fe_vars = inputs[["fe"]],
    intercept = inputs[["intercept"]],
    schema_cache = inputs[["schema_zero"]]
  )
  xvars_sql = sql_design[["select_exprs"]]
  xvar_names = sql_design[["aliases"]]
  register_factor_display(inputs, sql_design[["factor_levels"]], sql_design[["level_aliases"]], sql_design[["i_columns"]])

  result = execute_dbglm_fit(inputs, xvars_sql, xvar_names)
  chosen_strat = if (is.list(result)) result[["strategy"]] else NULL
  finalize_dbreg_result(result, inputs, chosen_strat, class = c("dbglm", "dbreg"))
}

#' Process and validate dbglm inputs
#' @keywords internal
process_dbglm_inputs = function(inputs) {
  env2env(
    inputs,
    environment(),
    c("fml", "conn", "table", "data", "path", "weights", "offset", "cluster_var", "drop_missings")
  )
  db_setup = setup_db_connection(conn, table, data, path, caller = "dbglm")
  conn = db_setup[["conn"]]
  own_conn = db_setup[["own_conn"]]
  registered_table = db_setup[["registered_table"]]
  env2env(environment(), inputs, c("conn", "own_conn", "registered_table"))
  from_statement = db_setup[["from_statement"]]

  fml_parsed = parse_regression_formula(fml)
  weights_display = weights

  src = safe_source(conn, from_statement, c(model_vars(fml_parsed[["fml"]]), weights, offset, cluster_var))
  from_statement = src[["from_statement"]]
  name_map = src[["map"]]
  source_map = name_map
  fml_parsed = parse_regression_formula(src[["to_safe"]](fml))
  weights = src[["to_safe"]](weights)
  offset = src[["to_safe"]](offset)
  cluster_var = src[["to_safe"]](cluster_var)
  fml = fml_parsed[["fml"]]
  yvar = fml_parsed[["yvar"]]
  xvars = fml_parsed[["xvars"]]
  term_labels = fml_parsed[["term_labels"]]
  has_interactions = fml_parsed[["has_interactions"]]
  fe = fml_parsed[["fe"]]
  intercept = fml_parsed[["has_intercept"]] && length(fe) == 0L

  validate_weights(if (is.null(data)) weights else weights_display, data, conn, from_statement)

  from_statement = filter_estimation_sample(
    from_statement,
    vars = c(yvar, xvars, fe, offset, cluster_var),
    weights = weights,
    drop_missings = drop_missings
  )

  all_model_vars = unique(c(yvar, xvars, fe, offset, cluster_var, weights))
  all_model_vars = all_model_vars[!is.na(all_model_vars) & nzchar(all_model_vars)]
  backend_name = detect_backend(conn)[["name"]]
  sample_df = tryCatch(
    dbGetQuery(conn, sql_limit(paste("SELECT", paste(all_model_vars, collapse = ", "), from_statement), 256L, backend_name)),
    error = function(e) NULL
  )
  schema_zero = if (!is.null(sample_df)) sample_df[0L, , drop = FALSE] else NULL

  env2env(
    environment(),
    inputs,
    c(
      "fml", "yvar", "xvars", "term_labels", "has_interactions", "intercept", "fe",
      "from_statement", "weights", "offset", "cluster_var", "name_map", "source_map",
      "sample_df", "schema_zero"
    )
  )
  invisible(inputs)
}

#' Execute dbglm estimation via compress, C++ HDFE-IRLS, or 0-FE SQL moments IRLS
#' @keywords internal
execute_dbglm_fit = function(inputs, xvars_sql, xvar_names) {
  conn = inputs[["conn"]]
  backend = detect_backend(conn)[["name"]]
  fe = inputs[["fe"]]
  yvar = inputs[["yvar"]]
  weights = inputs[["weights"]]
  offset = inputs[["offset"]]
  vcov_type_req = inputs[["vcov_type_req"]]
  cluster_var = if (identical(vcov_type_req, "cluster")) inputs[["cluster_var"]] else NULL
  fam_info = inputs[["fam_info"]]
  family_code = fam_info[["code"]]
  strategy = inputs[["strategy"]]
  from_statement = inputs[["from_statement"]]
  intercept = isTRUE(inputs[["intercept"]])
  tol = inputs[["tol"]]
  max_iter = inputs[["max_iter"]]
  fixef_rm = inputs[["fixef_rm"]]
  ssc_parsed = inputs[["ssc_parsed"]]
  threads = as.integer(getOption("dbreg.threads", 2L))
  if (!is.finite(threads) || threads < 1L) threads = 2L
  ctrl = inputs[["control"]]
  ctrl_vec = as.numeric(c(
    ctrl[["score_tol"]],
    ctrl[["step_max_halvings"]],
    ctrl[["collin_tol"]],
    ctrl[["fe_tol"]],
    ctrl[["fe_max_iter"]],
    as.numeric(intercept || length(fe) > 0L)
  ))
  verbose = isTRUE(inputs[["verbose"]])

  # Validate impossible explicit strategy overrides before running
  if (identical(strategy, "moments") && length(fe) > 0L) {
    stop(
      "[dbglm] strategy = 'moments' does not support fixed effects; use 'auto', 'compress', or 'demean'.",
      call. = FALSE
    )
  }
  if (identical(strategy, "compress") &&
      (family_code == 3L || !is.null(offset) || vcov_type_req != "iid")) {
    stop(
      "[dbglm] strategy = 'compress' requires an IID non-Gaussian GLM without offsets.",
      call. = FALSE
    )
  }
  if (identical(strategy, "demean") && length(fe) == 0L) {
    warning("[dbglm] strategy = 'demean' requires at least 1 FE; fitting 0-FE GLM.", call. = FALSE)
  }

  # 1. Try 1-query SQL sufficient-statistic cell compression ("compress")
  # Exact for IID non-Gaussian (Poisson / Binomial) models without offsets;
  # HC1/cluster and Gaussian need row-level residuals or within-cell y^2.
  try_compress = strategy %in% c("auto", "compress") &&
                 family_code != 3L &&
                 is.null(offset) &&
                 vcov_type_req == "iid" &&
                 (length(xvar_names) > 0L || length(fe) > 0L)
  if (try_compress) {
    comp_res = execute_dbglm_compress(inputs, xvars_sql, xvar_names, threads)
    if (!is.null(comp_res)) {
      return(comp_res)
    }
    if (identical(strategy, "compress")) {
      stop("[dbglm] strategy = 'compress' exceeded compress_nmax or could not group cells.", call. = FALSE)
    }
  }

  # 2. If 0-FE and strategy == "moments" (or remote backend where cells don't compress):
  # run 1-pass-per-iteration SQL sufficient-statistic IRLS!
  if (length(fe) == 0L && (identical(strategy, "moments") || !identical(backend, "duckdb"))) {
    if (verbose) message("[dbglm] Using strategy: moments (SQL IRLS)")
    return(execute_dbglm_sql_moments(inputs, xvars_sql, xvar_names))
  }

  # Guard against unbounded full-table pulls for client-side C++ IRLS
  if (!isTRUE(inputs[["sql_only"]]) && !isTRUE(inputs[["data_only"]])) {
    cnt_df = tryCatch(dbGetQuery(conn, paste("SELECT CAST(COUNT(*) AS BIGINT) AS n", from_statement)), error = function(e) NULL)
    if (!identical(backend, "duckdb")) {
      if (is.null(cnt_df) || nrow(cnt_df) != 1L || !is.finite(as.numeric(cnt_df[["n"]]))) {
        stop(
          sprintf("[dbglm] Could not verify row count on remote backend '%s' before client-side C++ IRLS.", backend),
          call. = FALSE
        )
      }
      if (as.numeric(cnt_df[["n"]]) > 1000000) {
        stop(
          sprintf(
            "[dbglm] Non-compressible HDFE GLM on remote backend '%s' has %s rows (> 1,000,000 limit for client-side C++ IRLS).",
            backend, format(as.numeric(cnt_df[["n"]]), big.mark = ",")
          ),
          call. = FALSE
        )
      }
    } else if (!is.null(cnt_df) && nrow(cnt_df) == 1L && is.finite(as.numeric(cnt_df[["n"]]))) {
      n_est = as.numeric(cnt_df[["n"]])
      ncols_fetch = 1L + length(xvar_names) + length(fe) + (!is.null(weights)) + (!is.null(offset)) + (!is.null(cluster_var))
      mem_budget = getOption("dbreg.local_solver_max_bytes", 2.5e9)
      if (n_est * ncols_fetch * 8 > mem_budget) {
        stop(
          sprintf(
            "[dbglm] Estimated in-memory data size (%.1f MB) exceeds dbreg.local_solver_max_bytes (%.1f MB).",
            n_est * ncols_fetch * 8 / 1e6, mem_budget / 1e6
          ),
          call. = FALSE
        )
      }
    }
  }

  # 3. Row-level C++17 / OpenMP HDFE-IRLS solver
  x_cols = if (length(xvar_names)) paste0("__x", seq_along(xvar_names)) else character(0)
  fe_cols = if (length(fe)) paste0("__fe", seq_along(fe)) else character(0)
  cast_dbl = function(x) sql_cast_double(x, conn)
  sel = c(
    paste0(cast_dbl(yvar), " AS __y"),
    if (length(x_cols)) sprintf("%s AS %s", vapply(xvars_sql, cast_dbl, character(1)), x_cols),
    if (length(fe_cols)) sprintf("%s AS %s", fe, fe_cols),
    if (!is.null(weights)) paste0(cast_dbl(weights), " AS __w"),
    if (!is.null(offset)) paste0(cast_dbl(offset), " AS __off"),
    if (!is.null(cluster_var)) paste0(cluster_var, " AS __cl")
  )
  sql = paste0("SELECT ", paste(sel, collapse = ", "), " ", from_statement)
  if (isTRUE(inputs[["sql_only"]])) {
    return(sql)
  }
  df = dbGetQuery(conn, sql)
  if (isTRUE(inputs[["data_only"]])) {
    return(df)
  }
  n_total = as.numeric(nrow(df))
  if (n_total < 1) {
    stop("[dbglm] No observations in estimation sample.", call. = FALSE)
  }

  x_list = if (length(x_cols)) unname(as.list(df[x_cols])) else list()
  all_x_names = xvar_names
  if (intercept && length(fe) == 0L) {
    x_list = c(list(rep(1.0, nrow(df))), x_list)
    all_x_names = c("(Intercept)", xvar_names)
  }
  fe_list = if (length(fe)) unname(as.list(df[fe_cols])) else list()
  vcov_code = switch(vcov_type_req, "iid" = 0L, "hc1" = 1L, "cluster" = 2L, 0L)

  if (verbose) {
    message(sprintf("[dbglm] Using strategy: %s (C++ IRLS, %s rows)", if (length(fe) > 0L) "demean" else "moments", format(n_total, big.mark = ",")))
  }
  res = .Call(
    "dbreg_glm_hdfe_irls_cpp",
    df[["__y"]],
    x_list,
    fe_list,
    if (!is.null(weights)) df[["__w"]] else NULL,
    if (!is.null(offset)) df[["__off"]] else NULL,
    if (!is.null(cluster_var)) df[["__cl"]] else NULL,
    as.integer(family_code),
    as.integer(vcov_code),
    as.numeric(tol),
    as.integer(max_iter),
    as.integer(threads),
    identical(fixef_rm, "perfect_fit"),
    ctrl_vec,
    PACKAGE = "dbreg"
  )

  keep_mask = res[["keep_row"]]
  n_active = if (!is.null(keep_mask)) sum(as.logical(keep_mask)) else n_total

  finalize_cpp_glm_output(
    res = res,
    inputs = inputs,
    all_x_names = all_x_names,
    n_total = as.numeric(n_active),
    n_rows_sql = n_active,
    sql = sql,
    chosen_strategy = if (length(fe) > 0L) "demean" else "moments"
  )
}

#' Execute 1-query SQL sufficient-statistic compressed dbglm
#' @keywords internal
execute_dbglm_compress = function(inputs, xvars_sql, xvar_names, threads = 2L) {
  conn = inputs[["conn"]]
  backend = detect_backend(conn)[["name"]]
  fe = inputs[["fe"]]
  yvar = inputs[["yvar"]]
  weights = inputs[["weights"]]
  from_statement = inputs[["from_statement"]]
  strategy = inputs[["strategy"]]
  max_cap = if (identical(backend, "duckdb")) 300000L else 50000L
  c_max = as.integer(min(inputs[["compress_nmax"]], max_cap))
  comp_ratio_max = if (!is.null(inputs[["compress_ratio"]]) && is.finite(inputs[["compress_ratio"]])) {
    as.numeric(inputs[["compress_ratio"]])
  } else {
    0.85
  }
  ctrl = inputs[["control"]]
  ctrl_vec = as.numeric(c(
    ctrl[["score_tol"]],
    ctrl[["step_max_halvings"]],
    ctrl[["collin_tol"]],
    ctrl[["fe_tol"]],
    ctrl[["fe_max_iter"]],
    as.numeric(isTRUE(inputs[["intercept"]]) || length(fe) > 0L)
  ))

  x_cols = if (length(xvar_names)) paste0("__x", seq_along(xvar_names)) else character(0)
  fe_cols = if (length(fe)) paste0("__fe", seq_along(fe)) else character(0)
  cast_dbl = function(x) sql_cast_double(x, conn)

  base_select = c(
    paste0(cast_dbl(yvar), " AS __y_in"),
    if (length(x_cols)) sprintf("%s AS %s", vapply(xvars_sql, cast_dbl, character(1)), x_cols),
    if (length(fe_cols)) sprintf("%s AS %s", fe, fe_cols),
    if (!is.null(weights)) paste0(cast_dbl(weights), " AS __w_in")
  )
  group_cols = c(x_cols, fe_cols)
  group_expr = paste(group_cols, collapse = ", ")
  base_subq = paste0("SELECT ", paste(base_select, collapse = ", "), " ", from_statement)

  # When strategy != "compress", check a fast 4096-row prefix probe first
  if (!identical(strategy, "compress") && !isTRUE(inputs[["sql_only"]])) {
    sample_df = inputs[["sample_df"]]
    if (is.null(sample_df) || nrow(sample_df) >= 256L) {
      probe_sql = paste0(
        "SELECT CAST(COUNT(*) AS BIGINT) AS g FROM (SELECT DISTINCT ", group_expr,
        " FROM (", sql_limit(base_subq, 4096L, backend), ") s) t"
      )
      g_probe = tryCatch(as.numeric(dbGetQuery(conn, probe_sql)[["g"]]), error = function(e) NA_real_)
      probe_lim = if (identical(backend, "duckdb")) 3500L else 2048L
      if (!is.finite(g_probe) || g_probe > probe_lim) {
        return(NULL)
      }
      # On remote warehouses, verify total distinct cell count <= c_max with a
      # 1-integer COUNT(*) before transferring wide compressed cells over wire.
      if (!identical(backend, "duckdb")) {
        cnt_sql = paste0(
          "WITH base AS (\n  ", base_subq, "\n)\n",
          "SELECT CAST(COUNT(*) AS BIGINT) AS g FROM (",
          sql_limit(paste("SELECT 1 AS __one FROM base GROUP BY", group_expr), c_max + 1L, backend),
          ") _cg"
        )
        g_tot = tryCatch(as.numeric(dbGetQuery(conn, cnt_sql)[["g"]]), error = function(e) NA_real_)
        if (!is.finite(g_tot) || g_tot < 1 || g_tot > c_max) {
          return(NULL)
        }
      }
    }
  }

  fam_code = inputs[["fam_info"]][["code"]]
  log_fn = if (identical(backend, "sqlserver")) "LOG" else "LN"
  want_pois_ylny = (fam_code == 1L)
  build_cell_sql = function(include_lgamma) {
    agg_terms = if (is.null(weights)) {
      c(
        "CAST(COUNT(*) AS BIGINT) AS __n",
        paste0(cast_dbl("COUNT(*)"), " AS __w"),
        "AVG(__y_in) AS __y",
        if (include_lgamma) "SUM(LGAMMA(__y_in + 1.0)) AS __lgamma_y",
        if (want_pois_ylny) sprintf("SUM(CASE WHEN __y_in > 0 THEN __y_in * %s(__y_in) ELSE 0.0 END) AS __ylny", log_fn)
      )
    } else {
      c(
        "CAST(COUNT(*) AS BIGINT) AS __n",
        "SUM(__w_in) AS __w",
        "SUM(__w_in * __y_in) / SUM(__w_in) AS __y",
        if (include_lgamma) "SUM(__w_in * LGAMMA(__y_in + 1.0)) AS __lgamma_y",
        if (want_pois_ylny) sprintf("SUM(__w_in * CASE WHEN __y_in > 0 THEN __y_in * %s(__y_in) ELSE 0.0 END) AS __ylny", log_fn)
      )
    }
    paste0(
      "SELECT ", group_expr, ", ", paste(agg_terms, collapse = ", "),
      "\nFROM (\n  ", base_subq, "\n) base\nGROUP BY ", group_expr
    )
  }

  want_lgamma = (fam_code == 1L && backend %in% c("duckdb", "postgres", "spark", "bigquery"))
  raw_cell_sql = build_cell_sql(want_lgamma)
  if (isTRUE(inputs[["sql_only"]])) {
    return(raw_cell_sql)
  }
  cell_sql = sql_limit(raw_cell_sql, c_max + 1L, backend)
  cells = tryCatch(dbGetQuery(conn, cell_sql), error = function(e) NULL)
  if (is.null(cells) && want_lgamma) {
    # Retry without LGAMMA on backends that lack it (deviance remains exact via __ylny)
    raw_cell_sql = build_cell_sql(FALSE)
    cell_sql = sql_limit(raw_cell_sql, c_max + 1L, backend)
    cells = tryCatch(dbGetQuery(conn, cell_sql), error = function(e) NULL)
  }
  if (is.null(cells) || !nrow(cells) || nrow(cells) > c_max) {
    return(NULL)
  }
  if (isTRUE(inputs[["data_only"]])) {
    return(cells)
  }

  n_total = sum(as.numeric(cells[["__n"]]))
  if (!identical(strategy, "compress") && nrow(cells) > comp_ratio_max * n_total && n_total >= 1000) {
    return(NULL)
  }
  if (isTRUE(inputs[["verbose"]])) {
    message(sprintf("[dbglm] Using strategy: compress (%s cells from %s rows)", format(nrow(cells), big.mark = ","), format(n_total, big.mark = ",")))
  }

  intercept = isTRUE(inputs[["intercept"]])
  x_list = lapply(x_cols, function(col) as.numeric(cells[[col]]))
  all_x_names = xvar_names
  if (intercept && length(fe) == 0L) {
    x_list = c(list(rep(1.0, nrow(cells))), x_list)
    all_x_names = c("(Intercept)", xvar_names)
  }
  fe_list = if (length(fe)) unname(as.list(cells[fe_cols])) else list()
  vcov_type_req = inputs[["vcov_type_req"]]
  vcov_code = switch(vcov_type_req, "iid" = 0L, "hc1" = 1L, "cluster" = 2L, 0L)

  res = .Call(
    "dbreg_glm_hdfe_irls_cpp",
    as.numeric(cells[["__y"]]),
    x_list,
    fe_list,
    as.numeric(cells[["__w"]]),
    NULL,
    NULL,
    as.integer(inputs[["fam_info"]][["code"]]),
    as.integer(vcov_code),
    as.numeric(inputs[["tol"]]),
    as.integer(inputs[["max_iter"]]),
    as.integer(threads),
    identical(inputs[["fixef_rm"]], "perfect_fit"),
    ctrl_vec,
    PACKAGE = "dbreg"
  )

  keep_mask = res[["keep_row"]]
  keep_idx = if (!is.null(keep_mask)) which(as.logical(keep_mask)) else seq_len(nrow(cells))
  n_active = sum(as.numeric(cells[["__n"]])[keep_idx])

  # Reconcile cell-grouped deviance/logLik to exact row-level values
  if (fam_code %in% c(2L, 4L, 5L)) {
    # Row-level Bernoulli deviance = -2 * logLik; null deviance from global p0 (or linkinv(0) if 0+ no-FE)
    res[["deviance"]] = -2.0 * as.numeric(res[["loglik"]])
    sw = sum(as.numeric(cells[["__w"]])[keep_idx])
    swy = sum(as.numeric(cells[["__w"]])[keep_idx] * as.numeric(cells[["__y"]])[keep_idx])
    p0 = if (isTRUE(inputs[["intercept"]]) || length(fe) > 0L) {
      min(max(swy / max(sw, 1e-30), 1e-15), 1 - 1e-15)
    } else {
      min(max(inputs[["fam_info"]][["family_obj"]][["linkinv"]](0.0), 1e-15), 1 - 1e-15)
    }
    res[["null_deviance"]] = -2.0 * (swy * log(p0) + (sw - swy) * log(1 - p0))
  } else if (fam_code == 1L) {
    wc = as.numeric(cells[["__w"]])[keep_idx]
    yc = as.numeric(cells[["__y"]])[keep_idx]
    if ("__ylny" %in% names(cells)) {
      cell_ylny = sum(wc * ifelse(yc > 0, yc * log(pmax(yc, 1e-30)), 0.0))
      row_ylny = sum(as.numeric(cells[["__ylny"]])[keep_idx])
      res[["deviance"]] = as.numeric(res[["deviance"]]) + 2.0 * (row_ylny - cell_ylny)
      res[["null_deviance"]] = as.numeric(res[["null_deviance"]]) + 2.0 * (row_ylny - cell_ylny)
    }
    if ("__lgamma_y" %in% names(cells)) {
      cell_lgamma = sum(wc * lgamma(yc + 1.0))
      row_lgamma = sum(as.numeric(cells[["__lgamma_y"]])[keep_idx])
      res[["loglik"]] = as.numeric(res[["loglik"]]) + cell_lgamma - row_lgamma
    } else {
      res[["loglik"]] = NA_real_
    }
  }

  finalize_cpp_glm_output(
    res = res,
    inputs = inputs,
    all_x_names = all_x_names,
    n_total = n_active,
    n_rows_sql = nrow(cells),
    sql = raw_cell_sql,
    chosen_strategy = "compress"
  )
}

#' Execute 0-FE SQL sufficient-statistic IRLS ("moments" strategy)
#' @keywords internal
execute_dbglm_sql_moments = function(inputs, xvars_sql, xvar_names) {
  conn = inputs[["conn"]]
  yvar = inputs[["yvar"]]
  weights = inputs[["weights"]]
  offset = inputs[["offset"]]
  from_statement = inputs[["from_statement"]]
  intercept = isTRUE(inputs[["intercept"]])
  fam_info = inputs[["fam_info"]]
  family_code = fam_info[["code"]]
  tol = inputs[["tol"]]
  max_iter = inputs[["max_iter"]]
  vcov_type_req = inputs[["vcov_type_req"]]
  cluster_var = if (identical(vcov_type_req, "cluster")) inputs[["cluster_var"]] else NULL
  ssc_parsed = inputs[["ssc_parsed"]]

  cast_dbl = function(x) sql_cast_double(x, conn)
  x_cols = if (length(xvar_names)) paste0("__x", seq_along(xvar_names)) else character(0)
  x_sel_prefix = if (length(x_cols)) paste0(paste(x_cols, collapse = ", "), ", ") else ""
  base_cols = c(
    paste0(cast_dbl(yvar), " AS __y"),
    if (length(x_cols)) sprintf("%s AS %s", vapply(xvars_sql, cast_dbl, character(1)), x_cols),
    if (!is.null(weights)) paste0(cast_dbl(weights), " AS __w") else "1.0 AS __w",
    if (!is.null(offset)) paste0(cast_dbl(offset), " AS __off") else "0.0 AS __off",
    if (!is.null(cluster_var)) paste0(cluster_var, " AS __cl")
  )
  base_cte = paste0("WITH base AS (\n  SELECT ", paste(base_cols, collapse = ", "), " ", from_statement, "\n)")

  all_x_sql = c(if (intercept) "1.0", x_cols)
  all_x_names = c(if (intercept) "(Intercept)", xvar_names)
  p = length(all_x_names)

  if (isTRUE(inputs[["sql_only"]])) {
    return(paste0(base_cte, "\nSELECT COUNT(*) AS n_total, SUM(__w * __y) AS sum_wy FROM base"))
  }
  if (isTRUE(inputs[["data_only"]])) {
    stop("[dbglm] data_only = TRUE is not supported with strategy = 'moments'.", call. = FALSE)
  }

  ctrl = inputs[["control"]]
  score_tol = ctrl[["score_tol"]]
  step_max_halvings = ctrl[["step_max_halvings"]]
  collin_tol = ctrl[["collin_tol"]]
  verbose = isTRUE(inputs[["verbose"]])
  backend = detect_backend(conn)[["name"]]
  log_fn = if (identical(backend, "sqlserver")) "LOG" else "LN"

  init_extra = if (family_code == 1L) {
    sprintf(", SUM(__w * CASE WHEN __y > 0 THEN __y * %s(__y) ELSE 0.0 END) AS sum_wylny", log_fn)
  } else if (family_code == 3L) {
    sprintf(", SUM(__w * __y * __y) AS sum_wy2, SUM(%s(__w)) AS sum_log_w", log_fn)
  } else {
    ""
  }
  init_df = dbGetQuery(
    conn,
    paste0(base_cte, "\nSELECT CAST(COUNT(*) AS BIGINT) AS n_total, SUM(__w) AS sum_w, SUM(__w * __y) AS sum_wy", init_extra, " FROM base")
  )
  n_total = as.numeric(init_df[["n_total"]])
  if (!is.finite(n_total) || n_total < 1) {
    stop("[dbglm] No observations in estimation sample.", call. = FALSE)
  }
  sum_w = as.numeric(init_df[["sum_w"]])
  sum_wy = as.numeric(init_df[["sum_wy"]])
  sum_log_w = if (family_code == 3L) as.numeric(init_df[["sum_log_w"]]) else 0.0
  y_mean = sum_wy / max(sum_w, 1e-30)
  null_dev_sql = if (!is.null(offset) || !intercept) {
    NA_real_
  } else if (family_code %in% c(2L, 4L, 5L)) {
    p0 = min(max(y_mean, 1e-15), 1 - 1e-15)
    -2.0 * (sum_wy * log(p0) + (sum_w - sum_wy) * log(1 - p0))
  } else if (family_code == 3L) {
    max(0.0, as.numeric(init_df[["sum_wy2"]]) - (sum_wy * sum_wy) / max(sum_w, 1e-30))
  } else if (family_code == 1L) {
    mu0 = max(y_mean, 1e-30)
    max(0.0, 2.0 * (as.numeric(init_df[["sum_wylny"]]) - sum_wy * log(mu0)))
  } else {
    NA_real_
  }

  beta = rep(0.0, p)
  if (intercept) {
    beta[1L] = if (family_code == 1L) {
      log(max(y_mean, 1e-3))
    } else if (family_code == 2L) {
      p0 = min(max(y_mean, 1e-4), 1 - 1e-4)
      log(p0 / (1 - p0))
    } else if (family_code == 4L) {
      p0 = min(max(y_mean, 1e-4), 1 - 1e-4)
      stats::qnorm(p0)
    } else if (family_code == 5L) {
      p0 = min(max(y_mean, 1e-4), 1 - 1e-4)
      log(-log(1 - p0))
    } else {
      y_mean
    }
  }

  build_eta_clamped = function(b) {
    lin_t = sprintf("(%.17e * %s)", b, all_x_sql)
    eta_s = paste0("(__off + ", paste(lin_t, collapse = " + "), ")")
    if (family_code == 1L) {
      paste0("LEAST(GREATEST(", eta_s, ", -35.0), 35.0)")
    } else if (family_code == 2L) {
      paste0("LEAST(GREATEST(", eta_s, ", -30.0), 30.0)")
    } else if (family_code == 4L) {
      paste0("LEAST(GREATEST(", eta_s, ", -8.0), 8.0)")
    } else if (family_code == 5L) {
      paste0("LEAST(GREATEST(", eta_s, ", -30.0), 3.5)")
    } else {
      eta_s
    }
  }

  if (family_code == 1L) {
    mu_sql = "EXP(__eta)"
    w_irls_sql = "(__w * __mu)"
    s_sql = "(__w * (__y - __mu))"
    dev_sql = sprintf("SUM(2.0 * __w * (CASE WHEN __y > 0 THEN __y * %s(__y / __mu) ELSE 0.0 END - (__y - __mu))) AS dev", log_fn)
  } else if (family_code == 2L) {
    mu_sql = "(1.0 / (1.0 + EXP(-__eta)))"
    w_irls_sql = "(__w * __mu * (1.0 - __mu))"
    s_sql = "(__w * (__y - __mu))"
    dev_sql = sprintf(
      "SUM(2.0 * __w * (CASE WHEN __y > 0 THEN __y * %s(__y / GREATEST(__mu, 1e-15)) ELSE 0.0 END + CASE WHEN __y < 1 THEN (1.0 - __y) * %s((1.0 - __y) / GREATEST(1.0 - __mu, 1e-15)) ELSE 0.0 END)) AS dev",
      log_fn, log_fn
    )
  } else if (family_code == 4L) {
    z_abs = "(ABS(__eta) * 0.70710678118654752440)"
    t_as = paste0("(1.0 / (1.0 + 0.3275911 * ", z_abs, "))")
    erfc_approx = paste0(
      "(", t_as, " * (0.254829592 + ", t_as, " * (-0.284496736 + ", t_as,
      " * (1.421413741 + ", t_as, " * (-1.453152027 + ", t_as, " * 1.061405429)))) * EXP(-", z_abs, " * ", z_abs, "))"
    )
    phi_cdf = paste0("(CASE WHEN __eta >= 0.0 THEN 1.0 - 0.5 * ", erfc_approx, " ELSE 0.5 * ", erfc_approx, " END)")
    mu_sql = paste0("LEAST(GREATEST(", phi_cdf, ", 1e-15), 1.0 - 1e-15)")
    dmu_sql = "GREATEST(0.39894228040143267794 * EXP(-0.5 * __eta * __eta), 1e-15)"
    w_irls_sql = paste0("GREATEST(__w * (", dmu_sql, ") * (", dmu_sql, ") / GREATEST(__mu * (1.0 - __mu), 1e-15), 1e-30)")
    s_sql = paste0("(__w * (", dmu_sql, ") * (__y - __mu) / GREATEST(__mu * (1.0 - __mu), 1e-15))")
    dev_sql = sprintf(
      "SUM(2.0 * __w * (CASE WHEN __y > 0 THEN __y * %s(__y / GREATEST(__mu, 1e-15)) ELSE 0.0 END + CASE WHEN __y < 1 THEN (1.0 - __y) * %s((1.0 - __y) / GREATEST(1.0 - __mu, 1e-15)) ELSE 0.0 END)) AS dev",
      log_fn, log_fn
    )
  } else if (family_code == 5L) {
    mu_sql = "LEAST(GREATEST(1.0 - EXP(-EXP(__eta)), 1e-15), 1.0 - 1e-15)"
    dmu_sql = "GREATEST((1.0 - __mu) * EXP(__eta), 1e-15)"
    w_irls_sql = paste0("GREATEST(__w * (", dmu_sql, ") * (", dmu_sql, ") / GREATEST(__mu * (1.0 - __mu), 1e-15), 1e-30)")
    s_sql = paste0("(__w * (", dmu_sql, ") * (__y - __mu) / GREATEST(__mu * (1.0 - __mu), 1e-15))")
    dev_sql = sprintf(
      "SUM(2.0 * __w * (CASE WHEN __y > 0 THEN __y * %s(__y / GREATEST(__mu, 1e-15)) ELSE 0.0 END + CASE WHEN __y < 1 THEN (1.0 - __y) * %s((1.0 - __y) / GREATEST(1.0 - __mu, 1e-15)) ELSE 0.0 END)) AS dev",
      log_fn, log_fn
    )
  } else {
    mu_sql = "__eta"
    w_irls_sql = "__w"
    s_sql = "(__w * (__y - __mu))"
    dev_sql = "SUM(__w * (__y - __mu) * (__y - __mu)) AS dev"
  }

  grad_terms = vapply(seq_len(p), function(i) sprintf("SUM(%s * __s) AS g_%d", all_x_sql[i], i), character(1))
  info_terms = character()
  for (i in seq_len(p)) {
    for (j in seq_len(i)) {
      info_terms = c(info_terms, sprintf("SUM(__wi * %s * %s) AS h_%d_%d", all_x_sql[i], all_x_sql[j], i, j))
    }
  }

  dev_old = Inf
  converged = FALSE
  XtWX_inv = diag(p)
  kept_names = all_x_names
  dropped_names = character(0)
  last_sql = ""

  for (it in seq_len(max_iter)) {
    step_sql = paste0(
      base_cte, ",\nwork_eta AS (\n  SELECT ", x_sel_prefix,
      "__y, __w, ", build_eta_clamped(beta), " AS __eta FROM base\n),\n",
      "work0 AS (\n  SELECT *, ", mu_sql, " AS __mu FROM work_eta\n),\n",
      "work AS (\n  SELECT *, ", w_irls_sql, " AS __wi, ", s_sql, " AS __s FROM work0\n)\n",
      "SELECT ", dev_sql, ", ", paste(c(grad_terms, info_terms), collapse = ", "), " FROM work"
    )
    last_sql = step_sql
    step_df = dbGetQuery(conn, step_sql)
    dev_cur = as.numeric(step_df[["dev"]])
    g_vec = vapply(seq_len(p), function(i) as.numeric(step_df[[sprintf("g_%d", i)]]), numeric(1))
    H_mat = matrix(0.0, p, p, dimnames = list(all_x_names, all_x_names))
    for (i in seq_len(p)) {
      for (j in seq_len(i)) {
        val = as.numeric(step_df[[sprintf("h_%d_%d", i, j)]])
        H_mat[i, j] = val
        H_mat[j, i] = val
      }
    }

    collin = detect_collinearity(H_mat, matrix(g_vec, ncol = 1L), tol = collin_tol, verbose = verbose)
    kept_names = collin[["keep_names"]]
    dropped_names = collin[["drop_names"]]
    sol = solve_with_fallback(collin[["XtX"]], collin[["Xty"]])
    XtWX_inv = sol[["XtX_inv"]]
    delta = rep(0.0, p)
    names(delta) = all_x_names
    delta[kept_names] = as.numeric(sol[["betahat"]])

    max_score = if (length(kept_names)) max(abs(g_vec[match(kept_names, all_x_names)])) else 0.0

    # Backtracking line search from current beta (guarantees monotone deviance decrease)
    step_scale = 1.0
    beta_try = beta + delta
    if (family_code != 3L) {
      eval_dev = function(b) {
        q = paste0(
          base_cte, ",\nwork_eta AS (\n  SELECT __y, __w, ", build_eta_clamped(b), " AS __eta FROM base\n),\n",
          "work0 AS (\n  SELECT *, ", mu_sql, " AS __mu FROM work_eta\n)\n",
          "SELECT ", dev_sql, " FROM work0"
        )
        as.numeric(dbGetQuery(conn, q)[["dev"]])
      }
      dev_next = eval_dev(beta_try)
      hv = 0L
      while (step_max_halvings > 0L && (!is.finite(dev_next) || dev_next > dev_cur + 1e-6 * (1.0 + abs(dev_cur))) && hv < step_max_halvings) {
        hv = hv + 1L
        step_scale = 0.5^hv
        beta_try = beta + step_scale * delta
        dev_next = eval_dev(beta_try)
      }
    } else {
      # Exact quadratic RSS update for Gaussian: dev(beta + delta) = dev(beta) - g^T delta
      dev_next = max(0.0, dev_cur - sum(g_vec * delta))
    }

    rel_change = abs(dev_next - dev_cur) / (0.1 + abs(dev_next))
    max_step = max(abs(step_scale * delta) / (1.0 + abs(beta)))
    beta = beta_try
    dev_old = dev_next
    if (verbose) {
      message(sprintf("[dbglm] iter %d: dev = %.6f, rel_change = %.3e, step = %.3g", it, dev_old, rel_change, step_scale))
    }
    if ((family_code == 3L) ||
        ((step_max_halvings == 0L || hv < step_max_halvings) &&
         ((rel_change < tol && max_step < sqrt(tol)) ||
          (length(kept_names) > 0L && max_score <= score_tol && max_step < sqrt(tol))))) {
      converged = TRUE
      break
    }
  }

  betahat = matrix(beta[kept_names], ncol = 1L, dimnames = list(kept_names, "estimate"))
  p_kept = length(kept_names)
  df_res = max(n_total - p_kept, 1)

  # Compute HC1 or Cluster score meat matrix in 1 SQL pass at the converged beta
  meat_mat = NULL
  n_clusters = 0L
  if (p_kept > 0L && vcov_type_req %in% c("hc1", "cluster")) {
    kept_pos = match(kept_names, all_x_names)
    kept_x_sql = all_x_sql[kept_pos]
    lin_terms_f = sprintf("(%.17e * %s)", beta, all_x_sql)
    eta_sql_f = paste0("(__off + ", paste(lin_terms_f, collapse = " + "), ")")
    if (family_code == 1L) {
      eta_c_f = paste0("LEAST(GREATEST(", eta_sql_f, ", -35.0), 35.0)")
      mu_f = "EXP(__eta)"
      s_f = "(__w * (__y - __mu))"
    } else if (family_code == 2L) {
      eta_c_f = paste0("LEAST(GREATEST(", eta_sql_f, ", -30.0), 30.0)")
      mu_f = "(1.0 / (1.0 + EXP(-__eta)))"
      s_f = "(__w * (__y - __mu))"
    } else if (family_code == 4L) {
      eta_c_f = paste0("LEAST(GREATEST(", eta_sql_f, ", -8.0), 8.0)")
      z_abs_f = "(ABS(__eta) * 0.70710678118654752440)"
      t_as_f = paste0("(1.0 / (1.0 + 0.3275911 * ", z_abs_f, "))")
      erfc_f = paste0(
        "(", t_as_f, " * (0.254829592 + ", t_as_f, " * (-0.284496736 + ", t_as_f,
        " * (1.421413741 + ", t_as_f, " * (-1.453152027 + ", t_as_f, " * 1.061405429)))) * EXP(-", z_abs_f, " * ", z_abs_f, "))"
      )
      phi_f = paste0("(CASE WHEN __eta >= 0.0 THEN 1.0 - 0.5 * ", erfc_f, " ELSE 0.5 * ", erfc_f, " END)")
      mu_f = paste0("LEAST(GREATEST(", phi_f, ", 1e-15), 1.0 - 1e-15)")
      dmu_f = "GREATEST(0.39894228040143267794 * EXP(-0.5 * __eta * __eta), 1e-15)"
      s_f = paste0("(__w * (", dmu_f, ") * (__y - __mu) / GREATEST(__mu * (1.0 - __mu), 1e-15))")
    } else if (family_code == 5L) {
      eta_c_f = paste0("LEAST(GREATEST(", eta_sql_f, ", -30.0), 3.5)")
      mu_f = "LEAST(GREATEST(1.0 - EXP(-EXP(__eta)), 1e-15), 1.0 - 1e-15)"
      dmu_f = "GREATEST((1.0 - __mu) * EXP(__eta), 1e-15)"
      s_f = paste0("(__w * (", dmu_f, ") * (__y - __mu) / GREATEST(__mu * (1.0 - __mu), 1e-15))")
    } else {
      eta_c_f = eta_sql_f
      mu_f = "__eta"
      s_f = "(__w * (__y - __mu))"
    }
    cl_sel = if (!is.null(cluster_var)) ", __cl" else ""
    work_prefix = paste0(
      base_cte, ",\nwork_eta AS (\n  SELECT ", x_sel_prefix,
      "__y, __w", cl_sel, ", ", eta_c_f, " AS __eta FROM base\n),\n",
      "work0 AS (\n  SELECT *, ", mu_f, " AS __mu FROM work_eta\n),\n",
      "work AS (\n  SELECT *, ", s_f, " AS __s FROM work0\n)"
    )
    if (vcov_type_req == "hc1") {
      m_terms = character()
      for (i in seq_len(p_kept)) {
        for (j in seq_len(i)) {
          m_terms = c(m_terms, sprintf("SUM((__s * %s) * (__s * %s)) AS m_%d_%d", kept_x_sql[i], kept_x_sql[j], i, j))
        }
      }
      meat_sql = paste0(work_prefix, "\nSELECT ", paste(m_terms, collapse = ", "), " FROM work")
      mdf = dbGetQuery(conn, meat_sql)
    } else {
      sc_terms = vapply(seq_len(p_kept), function(i) sprintf("SUM(__s * %s) AS sc_%d", kept_x_sql[i], i), character(1))
      m_terms = c("CAST(COUNT(*) AS BIGINT) AS __ncl")
      for (i in seq_len(p_kept)) {
        for (j in seq_len(i)) {
          m_terms = c(m_terms, sprintf("SUM(sc_%d * sc_%d) AS m_%d_%d", i, j, i, j))
        }
      }
      meat_sql = paste0(
        work_prefix, ",\ncl_scores AS (\n  SELECT __cl, ", paste(sc_terms, collapse = ", "),
        " FROM work GROUP BY __cl\n)\nSELECT ", paste(m_terms, collapse = ", "), " FROM cl_scores"
      )
      mdf = dbGetQuery(conn, meat_sql)
      n_clusters = as.integer(mdf[["__ncl"]])
    }
    meat_mat = matrix(0.0, p_kept, p_kept, dimnames = list(kept_names, kept_names))
    for (i in seq_len(p_kept)) {
      for (j in seq_len(i)) {
        val = as.numeric(mdf[[sprintf("m_%d_%d", i, j)]])
        meat_mat[i, j] = val
        meat_mat[j, i] = val
      }
    }
  }

  vcov_mat = compute_glm_vcov(
    vcov_type = vcov_type_req,
    bread = XtWX_inv,
    meat = meat_mat,
    family_code = family_code,
    deviance = dev_old,
    df_res = df_res,
    n_total = n_total,
    n_params = p_kept,
    n_clusters = n_clusters,
    ssc_parsed = ssc_parsed
  )
  coeftable = gen_coeftable_glm(betahat, vcov_mat, df_res, family_code)

  pois_loglik = NA_real_
  if (family_code == 1L) {
    sat_df = tryCatch(
      dbGetQuery(
        conn,
        paste0(
          base_cte,
          sprintf("\nSELECT SUM(__w * (CASE WHEN __y > 0 THEN __y * %s(__y) ELSE 0.0 END - __y - LGAMMA(__y + 1.0))) AS sat_ll FROM base", log_fn)
        )
      ),
      error = function(e) NULL
    )
    if (!is.null(sat_df) && is.finite(as.numeric(sat_df[["sat_ll"]]))) {
      pois_loglik = as.numeric(sat_df[["sat_ll"]]) - 0.5 * dev_old
    }
  }

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = inputs[["fml"]],
    yvar = yvar,
    xvars = standardize_coef_names(setdiff(kept_names, "(Intercept)")),
    collin.var = standardize_coef_names(dropped_names),
    fe = NULL,
    weights = weights,
    offset = offset,
    family = fam_info[["family_obj"]],
    deviance = dev_old,
    null.deviance = null_dev_sql,
    loglik = if (family_code %in% c(2L, 4L, 5L)) {
      -0.5 * dev_old
    } else if (family_code == 3L) {
      0.5 * (sum_log_w - n_total * (log(2 * pi) + 1 + log(max(dev_old / max(n_total, 1), 1e-300))))
    } else {
      pois_loglik
    },
    iterations = it,
    converged = converged,
    query_string = last_sql,
    nobs = 1L,
    nobs_orig = n_total,
    strategy = "moments",
    df_residual = df_res,
    n_fe_levels = NULL
  )
}

#' Assemble final dbglm result list from C++ solver output
#' @keywords internal
finalize_cpp_glm_output = function(res, inputs, all_x_names, n_total, n_rows_sql, sql, chosen_strategy) {
  kept_idx = as.integer(res[["kept_idx"]])
  kept_names = all_x_names[kept_idx]
  dropped_names = setdiff(all_x_names, kept_names)
  betahat = matrix(as.numeric(res[["coef"]]), ncol = 1L, dimnames = list(kept_names, "estimate"))
  bread = res[["bread"]]
  dimnames(bread) = list(kept_names, kept_names)
  meat = res[["meat"]]
  if (!is.null(meat)) {
    dimnames(meat) = list(kept_names, kept_names)
  }

  fe = inputs[["fe"]]
  n_fe = length(fe)
  n_fe_levels = if (n_fe > 0L) as.numeric(res[["n_fe_levels"]]) else NULL
  df_fe = if (n_fe > 0L) (sum(n_fe_levels) - (n_fe - 1L)) else 0
  p_kept = length(kept_names)
  df_res = max(n_total - p_kept - df_fe, 1)

  ssc_parsed = inputs[["ssc_parsed"]]
  k_fixef = ssc_parsed[["k_fixef"]]
  n_params = if (identical(k_fixef, "none")) {
    p_kept
  } else if (identical(k_fixef, "nested") && identical(inputs[["vcov_type_req"]], "cluster")) {
    p_kept + df_fe - as.numeric(res[["nested_df"]])
  } else {
    p_kept + df_fe
  }

  family_code = inputs[["fam_info"]][["code"]]
  deviance = as.numeric(res[["deviance"]])
  vcov_mat = compute_glm_vcov(
    vcov_type = inputs[["vcov_type_req"]],
    bread = bread,
    meat = meat,
    family_code = family_code,
    deviance = deviance,
    df_res = df_res,
    n_total = n_total,
    n_params = n_params,
    n_clusters = as.integer(res[["n_clusters"]]),
    ssc_parsed = ssc_parsed
  )
  attr(vcov_mat, "deviance") = deviance
  attr(vcov_mat, "null.deviance") = as.numeric(res[["null_deviance"]])

  coeftable = gen_coeftable_glm(betahat, vcov_mat, df_res, family_code)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = inputs[["fml"]],
    yvar = inputs[["yvar"]],
    xvars = standardize_coef_names(setdiff(kept_names, "(Intercept)")),
    collin.var = standardize_coef_names(dropped_names),
    fe = if (length(fe) > 0L) fe else NULL,
    weights = inputs[["weights"]],
    offset = inputs[["offset"]],
    family = inputs[["fam_info"]][["family_obj"]],
    deviance = deviance,
    null.deviance = as.numeric(res[["null_deviance"]]),
    loglik = as.numeric(res[["loglik"]]),
    iterations = as.integer(res[["iterations"]]),
    converged = isTRUE(res[["converged"]]),
    query_string = sql,
    nobs = as.integer(n_rows_sql),
    nobs_orig = n_total,
    strategy = chosen_strategy,
    df_residual = df_res,
    n_fe_levels = n_fe_levels
  )
}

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
    if (is.finite(null_dev)) {
      cat(sprintf(
        "Deviance: %s   Null deviance: %s   Iterations: %d\n",
        format(round(dev, 4), big.mark = ","),
        format(round(null_dev, 4), big.mark = ","),
        iters
      ))
    } else {
      cat(sprintf(
        "Deviance: %s   Iterations: %d\n",
        format(round(dev, 4), big.mark = ","),
        iters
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
#' @importFrom stats model.matrix reformulate terms formula coef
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
  mm = model.matrix(fml_mm, data = newdata)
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
  if (!is.null(off_var) && off_var %in% names(newdata)) {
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
