# Generalized Linear Models on Database Backends (dbglm)
#
# Provides an idiomatic dbglm() estimator supporting:
# 1. strategy = "compress": 1-query SQL sufficient-statistic grouping for
#    discrete or cell-constant 0-FE and HDFE models (Poisson, Binomial)
#    solved via compiled C++17 / OpenMP HDFE-IRLS.
# 2. strategy = "demean": C++17 / OpenMP HDFE-IRLS on DuckDB (with compressed-cell
#    fast path on both DuckDB and Spark/remote backends).
# 3. strategy = "moments": 0-FE SQL sufficient-statistic IRLS (see R/dbglm-sql.R).

#' Control parameters for dbglm()
#'
#' @param glm_tol Relative deviance convergence tolerance (default `1e-8`).
#' @param score_tol Score convergence tolerance (default `1e-8`).
#' @param glm_max_iter Maximum number of outer IRLS iterations (default `100L`).
#' @param step_max_halvings Maximum number of step-halvings per IRLS step (default `25L`).
#' @param collin_tol Collinearity pivoted-Cholesky/QR tolerance (default `1e-10`).
#' @param fe_tol Inner fixed-effect demeaning tolerance (default `getOption("dbreg.ap_tol", 1e-10)`).
#' @param fe_max_iter Maximum inner fixed-effect solver iterations (default `getOption("dbreg.fe_max_iter", 1000L)`).
#' @param ... Additional arguments (currently unused; unrecognized arguments error).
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
  fe_max_iter = getOption("dbreg.fe_max_iter", 1000L),
  ...
) {
  dots = list(...)
  if (length(dots)) {
    dot_names = names(dots)
    if (is.null(dot_names)) dot_names = rep("<unnamed>", length(dots))
    stop("Unused control argument(s) in dbglm_control(): ", paste(dot_names, collapse = ", "), call. = FALSE)
  }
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
    ssc_val = match.arg(ssc_val, c("full", "nested", "none"))
    if (ssc_val == "none") {
      return(list(k_adj = FALSE, k_fixef = "none", g_adj = FALSE))
    }
    return(list(
      k_adj = (isTRUE(has_fe) || vcov_type != "iid"),
      k_fixef = ssc_val,
      g_adj = TRUE
    ))
  }
  stop("`ssc` must be 'full', 'nested', 'none', or a list.", call. = FALSE)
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
#' @param weights Optional character column name or one-sided formula (`~w`)
#'   specifying non-negative observation weights.
#' @param offset Optional character column name or one-sided formula (`~offset_col`)
#'   specifying an offset with coefficient fixed to 1.
#' @param vcov Character string (`"iid"`, `"hc1"`, `"hetero"`) or one-sided
#'   cluster formula (`~cluster_var`). Note that `strategy = "compress"` requires
#'   `vcov = "iid"`.
#' @param ssc Small-sample correction: `"full"` (default, matching [dbreg()]),
#'   `"nested"`, `"none"`, or a `fixest::ssc()` list.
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
#'   DuckDB and `50000L` on remote backends under `strategy = "auto"`).
#' @param tol Outer IRLS convergence tolerance (default `1e-8`).
#' @param max_iter Maximum outer IRLS iterations (default `100L`).
#' @param control Optional control list from [dbglm_control()]. Explicit `tol`
#'   and `max_iter` arguments override the corresponding fields in `control`.
#' @param ... Additional arguments (currently unused; unrecognized arguments error).
#' @return An object of class `c("dbglm", "dbreg")`.
#' @examples
#' # Poisson regression with fixed effects
#' dbglm(breaks ~ tension | wool, data = warpbreaks, family = poisson())
#'
#' # Binomial logit with robust standard errors
#' dbglm(am ~ mpg + wt, data = mtcars, family = binomial(), vcov = "hc1")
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
  ssc = c("full", "nested", "none"),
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
  dots = list(...)
  if (length(dots)) {
    dot_names = names(dots)
    if (is.null(dot_names)) dot_names = rep("<unnamed>", length(dots))
    stop("Unused argument(s) in dbglm(): ", paste(dot_names, collapse = ", "), call. = FALSE)
  }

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
  weights = parse_single_col_arg(weights, "weights")
  offset = parse_single_col_arg(offset, "offset")
  if (!is.null(compress_ratio) && !(is.numeric(compress_ratio) && length(compress_ratio) == 1L &&
                                    is.finite(compress_ratio) && compress_ratio >= 0 && compress_ratio <= 1)) {
    stop("`compress_ratio` must be a numeric in [0, 1] or NULL.", call. = FALSE)
  }

  vcov_parsed = parse_vcov_args(vcov, cluster, valid_types = c("iid", "hc1", "hetero"))
  vcov_type_req = vcov_parsed[["vcov_type"]]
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
  inputs[["factor_levels"]] = sql_design[["factor_levels"]]
  inputs[["term_specs"]] = sql_design[["term_specs"]]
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

#' Build packed C++ control vector for dbreg_glm_hdfe_irls_cpp
#' @keywords internal
dbglm_cpp_ctrl_vec = function(inputs) {
  ctrl = inputs[["control"]]
  as.numeric(c(
    ctrl[["score_tol"]],
    ctrl[["step_max_halvings"]],
    ctrl[["collin_tol"]],
    ctrl[["fe_tol"]],
    ctrl[["fe_max_iter"]],
    as.numeric(isTRUE(inputs[["intercept"]]) || length(inputs[["fe"]]) > 0L)
  ))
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
  threads = as.integer(getOption("dbreg.threads", 2L))
  if (!is.finite(threads) || threads < 1L) threads = 2L
  ctrl_vec = dbglm_cpp_ctrl_vec(inputs)
  verbose = isTRUE(inputs[["verbose"]])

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
  if (length(fe) == 0L && (identical(strategy, "moments") || !identical(backend, "duckdb"))) {
    if (verbose) message("[dbglm] Using strategy: moments (SQL IRLS)")
    return(execute_dbglm_sql_moments(inputs, xvars_sql, xvar_names))
  }

  # Build compact fetch plan: sparse factor / X:factor terms fetch only their
  # base numeric & categorical columns instead of expanding one-hot columns in SQL.
  term_specs = inputs[["term_specs"]]
  use_compact_x = !isTRUE(inputs[["sql_only"]]) &&
                  !isTRUE(inputs[["data_only"]]) &&
                  length(term_specs) > 0L &&
                  any(vapply(term_specs, function(s) identical(s[["type"]], "sparse_factor"), logical(1)))

  compact_num_vars = character(0)
  compact_cat_vars = character(0)
  compact_dense_sql = character(0)
  if (use_compact_x) {
    for (sp in term_specs) {
      if (identical(sp[["type"]], "sparse_factor")) {
        compact_cat_vars = c(compact_cat_vars, sp[["cat"]])
        if (!is.null(sp[["val"]])) compact_num_vars = c(compact_num_vars, sp[["val"]])
      } else {
        compact_dense_sql = c(compact_dense_sql, sp[["sql"]])
      }
    }
    compact_num_vars = unique(compact_num_vars)
    compact_cat_vars = unique(compact_cat_vars)
  }

  # Guard against unbounded full-table pulls for client-side C++ IRLS
  if (!isTRUE(inputs[["sql_only"]]) && !isTRUE(inputs[["data_only"]])) {
    n_est = if (!is.null(inputs[["data"]])) as.numeric(nrow(inputs[["data"]])) else {
      cnt_df = tryCatch(dbGetQuery(conn, paste("SELECT", sql_count(conn, "n"), from_statement)), error = function(e) NULL)
      if (!is.null(cnt_df) && nrow(cnt_df) == 1L) as.numeric(cnt_df[["n"]]) else NA_real_
    }
    if (!identical(backend, "duckdb")) {
      if (!is.finite(n_est)) {
        stop(
          sprintf("[dbglm] Could not verify row count on remote backend '%s' before client-side C++ IRLS.", backend),
          call. = FALSE
        )
      }
      if (n_est > 1000000) {
        stop(
          sprintf(
            "[dbglm] Non-compressible HDFE GLM on remote backend '%s' has %s rows (> 1,000,000 limit for client-side C++ IRLS).",
            backend, format(n_est, big.mark = ",")
          ),
          call. = FALSE
        )
      }
    } else if (is.finite(n_est)) {
      n_x_fetch = if (use_compact_x) {
        length(compact_dense_sql) + length(compact_num_vars) + length(setdiff(compact_cat_vars, fe))
      } else {
        length(xvar_names)
      }
      ncols_fetch = 1L + n_x_fetch + length(fe) + (!is.null(weights)) + (!is.null(offset)) + (!is.null(cluster_var))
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
  fe_cols = if (length(fe)) paste0("__fe", seq_along(fe)) else character(0)
  cast_dbl = function(x) sql_cast_double(x, conn)
  if (use_compact_x) {
    extra_cats = setdiff(compact_cat_vars, fe)
    num_aliases = if (length(compact_num_vars)) paste0("__xn", seq_along(compact_num_vars)) else character(0)
    cat_aliases = if (length(extra_cats)) paste0("__xc", seq_along(extra_cats)) else character(0)
    dense_aliases = if (length(compact_dense_sql)) paste0("__xd", seq_along(compact_dense_sql)) else character(0)
    sel = c(
      paste0(cast_dbl(yvar), " AS __y"),
      if (length(dense_aliases)) sprintf("%s AS %s", vapply(compact_dense_sql, cast_dbl, character(1)), dense_aliases),
      if (length(num_aliases)) sprintf("%s AS %s", vapply(compact_num_vars, cast_dbl, character(1)), num_aliases),
      if (length(cat_aliases)) sprintf("%s AS %s", extra_cats, cat_aliases),
      if (length(fe_cols)) sprintf("%s AS %s", fe, fe_cols),
      if (!is.null(weights)) paste0(cast_dbl(weights), " AS __w"),
      if (!is.null(offset)) paste0(cast_dbl(offset), " AS __off"),
      if (!is.null(cluster_var)) paste0(cluster_var, " AS __cl")
    )
    sql = paste0("SELECT ", paste(sel, collapse = ", "), " ", from_statement)
    df = dbGetQuery(conn, sql)
    n_total = as.numeric(nrow(df))
    if (n_total < 1) {
      stop("[dbglm] No observations in estimation sample.", call. = FALSE)
    }
    x_list = list()
    d_idx = 0L
    for (sp in term_specs) {
      if (identical(sp[["type"]], "sparse_factor")) {
        cat_col_name = if (sp[["cat"]] %in% fe) {
          fe_cols[match(sp[["cat"]], fe)]
        } else {
          cat_aliases[match(sp[["cat"]], extra_cats)]
        }
        val_vec = if (!is.null(sp[["val"]])) df[[num_aliases[match(sp[["val"]], compact_num_vars)]]] else NULL
        x_list[[length(x_list) + 1L]] = list(
          val = val_vec,
          cat = df[[cat_col_name]],
          levels = sp[["levels"]]
        )
      } else {
        for (j in seq_along(sp[["sql"]])) {
          d_idx = d_idx + 1L
          x_list[[length(x_list) + 1L]] = df[[dense_aliases[d_idx]]]
        }
      }
    }
  } else {
    x_cols = if (length(xvar_names)) paste0("__x", seq_along(xvar_names)) else character(0)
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
  }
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
  max_cap = if (identical(strategy, "compress")) {
    as.integer(inputs[["compress_nmax"]])
  } else if (identical(backend, "duckdb")) {
    300000L
  } else {
    50000L
  }
  c_max = as.integer(min(inputs[["compress_nmax"]], max_cap))
  comp_ratio_max = if (!is.null(inputs[["compress_ratio"]]) && is.finite(inputs[["compress_ratio"]])) {
    as.numeric(inputs[["compress_ratio"]])
  } else {
    0.85
  }
  ctrl_vec = dbglm_cpp_ctrl_vec(inputs)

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

  if (!identical(strategy, "compress") && !isTRUE(inputs[["sql_only"]])) {
    sample_df = inputs[["sample_df"]]
    if (is.null(sample_df) || nrow(sample_df) >= 256L) {
      probe_sql = paste0(
        "SELECT ", sql_count(conn, "g"), " FROM (SELECT DISTINCT ", group_expr,
        " FROM (", sql_limit(base_subq, 4096L, backend), ") s) t"
      )
      g_probe = tryCatch(as.numeric(dbGetQuery(conn, probe_sql)[["g"]]), error = function(e) NA_real_)
      probe_lim = if (identical(backend, "duckdb")) 3500L else 2048L
      if (!is.finite(g_probe) || g_probe > probe_lim) {
        return(NULL)
      }
      if (!identical(backend, "duckdb")) {
        cnt_sql = paste0(
          "WITH base AS (\n  ", base_subq, "\n)\n",
          "SELECT ", sql_count(conn, "g"), " FROM (",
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
  is_binom = fam_code %in% c(2L, 4L, 5L)
  log_fn = if (identical(backend, "sqlserver")) "LOG" else "LN"
  want_pois_ylny = (fam_code == 1L)
  build_cell_sql = function(include_lgamma) {
    binom_sat_expr = if (is_binom) {
      sprintf(
        "CASE WHEN __y_in > 0.0 AND __y_in < 1.0 THEN (__y_in * %1$s(__y_in) + (1.0 - __y_in) * %1$s(1.0 - __y_in)) ELSE 0.0 END",
        log_fn
      )
    } else {
      NULL
    }
    agg_terms = if (is.null(weights)) {
      c(
        sql_count(conn, "__n"),
        paste0(cast_dbl(sql_count_expr(backend)), " AS __w"),
        "AVG(__y_in) AS __y",
        "MIN(__y_in) AS __y_min",
        "MAX(__y_in) AS __y_max",
        if (include_lgamma) "SUM(LGAMMA(__y_in + 1.0)) AS __lgamma_y",
        if (want_pois_ylny) sprintf("SUM(CASE WHEN __y_in > 0 THEN __y_in * %s(__y_in) ELSE 0.0 END) AS __ylny", log_fn),
        if (is_binom) sprintf("SUM(%s) AS __binom_sat", binom_sat_expr)
      )
    } else {
      c(
        sql_count(conn, "__n"),
        "SUM(__w_in) AS __w",
        "SUM(__w_in * __y_in) / SUM(__w_in) AS __y",
        "MIN(__y_in) AS __y_min",
        "MAX(__y_in) AS __y_max",
        if (include_lgamma) "SUM(__w_in * LGAMMA(__y_in + 1.0)) AS __lgamma_y",
        if (want_pois_ylny) sprintf("SUM(__w_in * CASE WHEN __y_in > 0 THEN __y_in * %s(__y_in) ELSE 0.0 END) AS __ylny", log_fn),
        if (is_binom) sprintf("SUM(__w_in * (%s)) AS __binom_sat", binom_sat_expr)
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
  query_err = NULL
  cells = tryCatch(dbGetQuery(conn, cell_sql), error = function(e) { query_err <<- e; NULL })
  if (is.null(cells) && want_lgamma) {
    query_err = NULL
    raw_cell_sql = build_cell_sql(FALSE)
    cell_sql = sql_limit(raw_cell_sql, c_max + 1L, backend)
    cells = tryCatch(dbGetQuery(conn, cell_sql), error = function(e) { query_err <<- e; NULL })
  }
  if (is.null(cells)) {
    if (identical(strategy, "compress") && !is.null(query_err)) {
      stop("[dbglm] strategy = 'compress' SQL query failed: ", conditionMessage(query_err), call. = FALSE)
    }
    return(NULL)
  }
  if (!nrow(cells) || nrow(cells) > c_max) {
    return(NULL)
  }
  if (isTRUE(inputs[["data_only"]])) {
    return(cells)
  }

  # Validate row-level outcome domain from cell MIN/MAX
  y_min_all = min(as.numeric(cells[["__y_min"]]), na.rm = TRUE)
  y_max_all = max(as.numeric(cells[["__y_max"]]), na.rm = TRUE)
  if (fam_code == 1L && (!is.finite(y_min_all) || y_min_all < 0)) {
    stop("[dbglm] Poisson outcome must be finite and non-negative (y >= 0).", call. = FALSE)
  }
  if (is_binom && (!is.finite(y_min_all) || !is.finite(y_max_all) || y_min_all < 0 || y_max_all > 1)) {
    stop("[dbglm] Binomial outcome must be finite and lie in [0, 1].", call. = FALSE)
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
    as.integer(fam_code),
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
  if (is_binom) {
    row_sat = if ("__binom_sat" %in% names(cells)) sum(as.numeric(cells[["__binom_sat"]])[keep_idx]) else 0.0
    res[["deviance"]] = 2.0 * (row_sat - as.numeric(res[["loglik"]]))
    sw = sum(as.numeric(cells[["__w"]])[keep_idx])
    swy = sum(as.numeric(cells[["__w"]])[keep_idx] * as.numeric(cells[["__y"]])[keep_idx])
    p0 = if (isTRUE(inputs[["intercept"]]) || length(fe) > 0L) {
      min(max(swy / max(sw, 1e-30), 1e-15), 1 - 1e-15)
    } else {
      min(max(inputs[["fam_info"]][["family_obj"]][["linkinv"]](0.0), 1e-15), 1 - 1e-15)
    }
    res[["null_deviance"]] = 2.0 * (row_sat - (swy * log(p0) + (sw - swy) * log(1 - p0)))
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

#' Assemble final dbglm result list from C++ solver output
#' @keywords internal
finalize_cpp_glm_output = function(res, inputs, all_x_names, n_total, n_rows_sql, sql, chosen_strategy) {
  if (!isTRUE(res[["converged"]])) {
    warning(
      sprintf("[dbglm] IRLS algorithm did not converge within %d iterations.", as.integer(res[["iterations"]])),
      call. = FALSE
    )
  }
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
  n_fe_levels = if (n_fe > 0L) setNames(as.numeric(res[["n_fe_levels"]]), fe) else NULL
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
    factor_levels = inputs[["factor_levels"]],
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
