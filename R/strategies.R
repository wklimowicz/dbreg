# Strategy execution functions for dbreg
# Each function takes an inputs environment and returns a result list.

#' Execute moments strategy (no fixed effects)
#' @keywords internal
execute_moments_strategy = function(inputs) {
  env2env(
    inputs,
    environment(), c(
      "from_statement", "conn", "sql_only", "verbose",
      "data_only", "vcov_type_req", "fml", "fe", "intercept", "xvars", "yvar",
      "weights", "compression_ratio_est"
    )
  )
  # Get SQL expressions for design matrix terms
  # For interactions/factors, this expands to CASE WHEN expressions
  # Expand factors and interactions to SQL expressions (numeric terms pass
  # through unchanged)
  table_ref = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE)
  sql_design = sql_model_matrix(
    fml,
    conn,
    table_ref,
    expand = "all",
    fe_vars = fe,
    intercept = intercept,
    schema_cache = inputs[["schema_zero"]]
  )
  xvars_sql = sql_design[["select_exprs"]]
  xvar_names = sql_design[["aliases"]]
  register_factor_display(inputs, sql_design[["factor_levels"]], sql_design[["level_aliases"]], sql_design[["i_columns"]])
  
  frame = build_base_frame(inputs, xvars_sql, xvar_names)
  moments_sql = frame_moments_sql(frame, yvar, xvar_names, conn)

  if (sql_only) {
    return(moments_sql)
  }
  if (verbose) {
    message(if (!is.null(weights)) "[dbreg] Executing weighted moments SQL\n" else "[dbreg] Executing moments SQL\n")
  }
  moments_df = dbGetQuery(conn, moments_sql)
  if (data_only) {
    return(moments_df)
  }
  n_total = as.numeric(moments_df[["n_total"]])

  S = cross_moments(moments_df, xvar_names, yvar, intercept = frame[["intercept"]])
  vars_all = c(if (frame[["intercept"]]) "(Intercept)", xvar_names)
  p = length(vars_all)
  fit = fit_ols(S, yvar, vars_all, drop_collinear = TRUE, verbose = verbose)
  betahat = fit[["coef"]]
  p = length(fit[["x"]])
  rss = fit[["rss"]]
  tss = moment_tss(S, yvar)
  df_res = max(n_total - p, 1)
  
  # Compute meat matrix if needed (HC1 or cluster)
  meat = fit_meat(fit, frame, yvar, inputs)
  
  vcov_mat = compute_vcov(
    vcov_type = vcov_type_req,
    strategy = "moments",
    XtX_inv = fit[["bread"]],
    rss = rss,
    df_res = df_res,
    nobs_orig = n_total,
    n_params = p,
    meat = meat
  )
  attr(vcov_mat, "rss") = rss
  attr(vcov_mat, "tss") = tss

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvars),
    fe = NULL,
    weights = weights,
    query_string = moments_sql,
    nobs = 1L,
    nobs_orig = n_total,
    strategy = "moments",
    compression_ratio_est = compression_ratio_est,
    df_residual = df_res
  )
}

#' Solve weighted multi-way FE demeaning on compressed cells in memory
#'
#' Eliminates the largest FE family via exact Schur complement and solves the
#' reduced system by dense Cholesky (when reduced size <= 2048) or Block-Jacobi
#' preconditioned Conjugate Gradients + Irons-Tuck MAP refinement.
#' @keywords internal
demean_cells_in_memory = function(Y, w, codes, sizes, tol = 1e-11, max_iter = 1000L) {
  n_fe = length(codes)
  n = nrow(Y)
  M = ncol(Y)
  if (n_fe == 1L) {
    g = codes[[1L]]
    h = as.numeric(rowsum(w, g, reorder = TRUE))
    b = rowsum(Y * w, g, reorder = TRUE)
    means = b / h
    return(Y - means[g, , drop = FALSE])
  }

  # Center Y by global weighted mean for numerical stability
  w_sum = sum(w)
  if (w_sum > 0) {
    mu = as.numeric(crossprod(w, Y)) / w_sum
    Y = sweep(Y, 2L, mu, "-")
  }

  # Precompute per-FE inverse group weights
  h_list = lapply(seq_len(n_fe), function(k) as.numeric(rowsum(w, codes[[k]], reorder = TRUE)))

  # Eliminate the largest FE family (big_k) via Schur complement
  big_k = which.max(sizes)
  rest_k = setdiff(seq_len(n_fe), big_k)
  G_big = sizes[big_k]
  G_rest = sum(sizes[rest_k])
  c_big = codes[[big_k]]
  h_big = h_list[[big_k]]

  if (G_rest <= 2048L && length(rest_k) == 1L) {
    # Fast 2-way exact Schur Cholesky
    r_k = rest_k[1L]
    c_rest = codes[[r_k]]
    h_rest = h_list[[r_k]]
    C = Matrix::sparseMatrix(i = c_big, j = c_rest, x = w, dims = c(G_big, G_rest))
    C_scaled = C
    C_scaled@x = C_scaled@x / h_big[C_scaled@i + 1L]
    S = diag(h_rest, G_rest) - as.matrix(Matrix::crossprod(C, C_scaled))

    b_big = rowsum(Y * w, c_big, reorder = TRUE)
    b_rest = rowsum(Y * w, c_rest, reorder = TRUE)
    rhs2 = b_rest - as.matrix(Matrix::crossprod(C_scaled, b_big))

    sdiag = sqrt(pmax(diag(S), 0))
    pos = which(is.finite(sdiag) & sdiag^2 > 1e-11 * h_rest)
    u2 = matrix(0, G_rest, M)
    if (length(pos)) {
      C_mat = S[pos, pos, drop = FALSE] / outer(sdiag[pos], sdiag[pos])
      piv = suppressWarnings(chol(C_mat, pivot = TRUE, tol = 1e-11))
      rk = attr(piv, "rank")
      if (!is.null(rk) && rk >= 1L) {
        keep = pos[attr(piv, "pivot")[seq_len(rk)]]
        sc = sdiag[keep]
        fac = tryCatch(chol(S[keep, keep, drop = FALSE] / outer(sc, sc)), error = function(e) NULL)
        if (!is.null(fac)) {
          u2[keep, ] = backsolve(fac, backsolve(fac, rhs2[keep, , drop = FALSE] / sc, transpose = TRUE)) / sc
        }
      }
    }
    u1 = (b_big - as.matrix(C %*% u2)) / h_big
    return(Y - u1[c_big, , drop = FALSE] - u2[c_rest, , drop = FALSE])
  }

  # General Q-way Irons-Tuck accelerated MAP on the C cells
  sweep_once = function(V) {
    for (k in seq_len(n_fe)) {
      g = codes[[k]]
      means = rowsum(V * w, g, reorder = TRUE) / h_list[[k]]
      V = V - means[g, , drop = FALSE]
    }
    V
  }
  for (it in seq_len(max_iter)) {
    Y1 = sweep_once(Y)
    max_diff = max(abs(Y1 - Y))
    if (is.finite(max_diff) && max_diff <= tol) {
      return(Y1)
    }
    Y2 = sweep_once(Y1)
    d1 = Y2 - Y1
    d2 = d1 - (Y1 - Y)
    for (m in seq_len(M)) {
      denom = sum(w * d2[, m]^2)
      if (is.finite(denom) && denom > 1e-30) {
        alpha = sum(w * d1[, m] * d2[, m]) / denom
        Y2[, m] = Y2[, m] - alpha * d1[, m]
      }
    }
    Y = sweep_once(Y2)
  }
  Y
}

#' Fast local C++17 / OpenMP HDFE solver for DuckDB inputs
#'
#' Scans the required columns once from DuckDB into our compiled C++17 / OpenMP
#' demean + Schur-PCG + sandwich meat engine, avoiding SQL temp-table writes
#' and multi-pass CTE joins.
#' @keywords internal
execute_local_hdfe_cpp = function(inputs, xvars_sql, xvar_names) {
  if (!isTRUE(getOption("dbreg.local_solver", TRUE))) {
    return(NULL)
  }
  conn = inputs[["conn"]]
  backend = detect_backend(conn)[["name"]]
  fe = inputs[["fe"]]
  vcov_type_req = inputs[["vcov_type_req"]]
  if (!identical(backend, "duckdb") ||
      length(fe) < 2L ||
      isTRUE(inputs[["sql_only"]]) ||
      isTRUE(inputs[["data_only"]]) ||
      !is.null(getOption("dbreg.ap_method")) ||
      !is.null(getOption("dbreg.ap_max_iter")) ||
      !is.null(getOption("dbreg.ap_tol")) ||
      !is.null(getOption("dbreg.ap_batch_size")) ||
      !(vcov_type_req %in% c("iid", "hc1", "cluster"))) {
    return(NULL)
  }

  from_statement = inputs[["from_statement"]]
  yvar = inputs[["yvar"]]
  weights = inputs[["weights"]]
  cluster_var = if (identical(vcov_type_req, "cluster")) inputs[["cluster_var"]] else NULL
  ncols_fetch = 1L + length(xvar_names) + length(fe) + (!is.null(weights)) + (!is.null(cluster_var))
  mem_budget = getOption("dbreg.local_solver_max_bytes", 2.5e9)
  n_total_est = inputs[["n_total_est"]]
  if (is.null(n_total_est) || !is.finite(n_total_est)) {
    cnt_df = tryCatch(
      dbGetQuery(conn, paste("SELECT CAST(COUNT(*) AS BIGINT) AS n", from_statement)),
      error = function(e) NULL
    )
    if (is.null(cnt_df) || nrow(cnt_df) != 1L) {
      return(NULL)
    }
    n_total_est = as.numeric(cnt_df[["n"]])
    inputs[["n_total_est"]] = n_total_est
  }
  if (!is.finite(n_total_est) || n_total_est < 1 || n_total_est * ncols_fetch * 8 > mem_budget) {
    return(NULL)
  }
  if (isTRUE(inputs[["verbose"]])) {
    message("[dbreg] Using local C++ HDFE solver")
  }

  all_vars = c(yvar, xvar_names)
  all_sql = c(yvar, xvars_sql)
  yx_cols = paste0("__v", seq_along(all_vars))
  fe_cols = paste0("__fe", seq_along(fe))
  cast_dbl = function(x) sql_cast_double(x, conn)
  sel = c(
    sprintf("%s AS %s", vapply(all_sql, cast_dbl, character(1)), yx_cols),
    paste0(fe, " AS ", fe_cols),
    if (!is.null(weights)) paste0(cast_dbl(weights), " AS __w"),
    if (!is.null(cluster_var)) paste0(cluster_var, " AS __cl")
  )
  sql = paste0("SELECT ", paste(sel, collapse = ", "), " ", from_statement)
  df = tryCatch(dbGetQuery(conn, sql), error = function(e) NULL)
  if (is.null(df) || nrow(df) < 1L) {
    return(NULL)
  }
  n_total = as.numeric(nrow(df))
  threads = as.integer(getOption("dbreg.threads", 2L))
  if (!is.finite(threads) || threads < 1L) threads = 2L

  tol = getOption("dbreg.ap_tol", 1e-10)
  max_iter = as.integer(getOption("dbreg.fe_max_iter", 10000L))
  res = tryCatch(
    .Call(
      "dbreg_fe_demean_cpp",
      unname(as.list(df[yx_cols])),
      unname(as.list(df[fe_cols])),
      if (!is.null(weights)) df[["__w"]] else NULL,
      if (!is.null(cluster_var)) df[["__cl"]] else NULL,
      as.numeric(tol),
      max_iter,
      threads,
      PACKAGE = "dbreg"
    ),
    error = function(e) NULL
  )
  if (is.null(res) || !isTRUE(res[["converged"]])) {
    return(NULL)
  }

  S = res[["cross"]]
  rownames(S) = all_vars
  colnames(S) = all_vars
  fit = fit_ols(S, yvar, xvar_names, drop_collinear = TRUE, verbose = isTRUE(inputs[["verbose"]]))
  betahat = fit[["coef"]]
  xvar_names_kept = fit[["x"]]
  collin_vars = fit[["dropped"]]
  p_kept = length(xvar_names_kept)
  rss = fit[["rss"]]
  n_fe_levels = as.numeric(res[["n_fe_levels"]])
  n_fe = length(fe)
  df_fe = sum(n_fe_levels) - (n_fe - 1)
  df_res = max(n_total - p_kept - df_fe, 1)

  meat = NULL
  n_params_cluster = p_kept + df_fe
  if (vcov_type_req %in% c("hc1", "cluster")) {
    kept_idx = match(xvar_names_kept, all_vars)
    meat = .Call(
      "dbreg_fe_meat_cpp",
      res[["state"]],
      as.integer(kept_idx),
      as.numeric(betahat),
      identical(vcov_type_req, "cluster"),
      PACKAGE = "dbreg"
    )
    rownames(meat) = xvar_names_kept
    colnames(meat) = xvar_names_kept
    if (identical(vcov_type_req, "cluster")) {
      attr(meat, "n_clusters") = as.numeric(res[["n_clusters"]])
      if (identical(inputs[["ssc"]], "nested")) {
        n_params_cluster = p_kept + df_fe - as.numeric(res[["nested_df"]])
      }
    }
  }

  vcov_mat = compute_vcov(
    vcov_type = vcov_type_req,
    strategy = "demean",
    XtX_inv = fit[["bread"]],
    rss = rss,
    df_res = df_res,
    nobs_orig = n_total,
    n_params = n_params_cluster,
    meat = meat
  )
  attr(vcov_mat, "rss") = rss
  attr(vcov_mat, "tss") = as.numeric(res[["tss"]])

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = inputs[["fml"]],
    yvar = yvar,
    xvars = standardize_coef_names(xvar_names_kept),
    collin.var = standardize_coef_names(collin_vars),
    fe = fe,
    weights = weights,
    query_string = sql,
    nobs = n_total,
    nobs_orig = n_total,
    strategy = "demean",
    compression_ratio_est = inputs[["compression_ratio_est"]],
    df_residual = df_res,
    n_fe_levels = n_fe_levels
  )
}

#' Fast 1-FE single-row SQL moments strategy
#'
#' Computes exact within-group demeaned cross-products and total TSS for any
#' 1-FE IID model in a single SQL query returning 1 row (no JOIN, no cell transfer).
#' @keywords internal
execute_1fe_moments_fast = function(inputs, xvars_sql, xvar_names) {
  conn = inputs[["conn"]]
  backend = detect_backend(conn)[["name"]]
  fe = inputs[["fe"]]
  vcov_type_req = inputs[["vcov_type_req"]]
  if (!backend %in% c("duckdb", "spark", "postgres") ||
      length(fe) != 1L ||
      !identical(vcov_type_req, "iid") ||
      isTRUE(inputs[["sql_only"]]) ||
      isTRUE(inputs[["data_only"]]) ||
      isTRUE(inputs[["has_extreme_offset"]]) ||
      !is.null(getOption("dbreg.ap_method")) ||
      !is.null(getOption("dbreg.ap_max_iter")) ||
      !is.null(getOption("dbreg.ap_tol")) ||
      !is.null(getOption("dbreg.ap_batch_size"))) {
    return(NULL)
  }
  if (isTRUE(inputs[["verbose"]])) {
    message("[dbreg] Using 1-FE moments fast path")
  }
  yvar = inputs[["yvar"]]
  w_col = inputs[["weights"]]
  all_vars = c(yvar, xvar_names)
  all_sql = c(yvar, xvars_sql)
  m = length(all_vars)
  if (m < 2L || m > 25L) {
    return(NULL)
  }
  from_statement = inputs[["from_statement"]]
  cast_dbl = function(x) sql_cast_double(x, conn)
  v_aliases = paste0("__v", seq_len(m))
  base_cols = c(
    fe[1L],
    sprintf("%s AS %s", vapply(all_sql, cast_dbl, character(1)), v_aliases),
    if (!is.null(w_col)) sprintf("%s AS __w_in", cast_dbl(w_col))
  )

  if (m <= 6L) {
    inner_terms = character()
    outer_cov_terms = character()
    cov_names = character()
    if (is.null(w_col)) {
      w_cnt = cast_dbl("COUNT(*)")
      inner_terms = c(
        "CAST(COUNT(*) AS BIGINT) AS __n",
        paste0(w_cnt, " AS __w"),
        "AVG(__v1) AS __ym",
        vapply(seq_len(m), function(i) sprintf("SUM(__v%d) AS __sx_%d", i, i), character(1)),
        vapply(seq_len(m), function(i) sprintf("SUM(__v%d * __v%d) AS __rss_%d", i, i, i), character(1))
      )
      for (i in seq_len(m)) {
        for (j in seq_len(i)) {
          nm = sprintf("s_%d_%d", i, j)
          cov_names = c(cov_names, nm)
          inner_terms = c(inner_terms, sprintf("%s * COVAR_POP(__v%d, __v%d) AS __wcv_%d_%d", w_cnt, i, j, i, j))
          outer_cov_terms = c(outer_cov_terms, sprintf("SUM(__wcv_%d_%d) AS %s", i, j, nm))
        }
      }
    } else {
      inner_terms = c(
        "CAST(COUNT(*) AS BIGINT) AS __n",
        "SUM(__w_in) AS __w",
        "SUM(__w_in * __v1) / SUM(__w_in) AS __ym",
        vapply(seq_len(m), function(i) sprintf("SUM(__w_in * __v%d) AS __sx_%d", i, i), character(1)),
        vapply(seq_len(m), function(i) sprintf("SUM(__w_in * __v%d * __v%d) AS __rss_%d", i, i, i), character(1))
      )
      for (i in seq_len(m)) {
        for (j in seq_len(i)) {
          nm = sprintf("s_%d_%d", i, j)
          cov_names = c(cov_names, nm)
          inner_terms = c(
            inner_terms,
            sprintf("SUM(__w_in * __v%d * __v%d) - (SUM(__w_in * __v%d) * SUM(__w_in * __v%d)) / SUM(__w_in) AS __wcv_%d_%d", i, j, i, j, i, j)
          )
          outer_cov_terms = c(outer_cov_terms, sprintf("SUM(__wcv_%d_%d) AS %s", i, j, nm))
        }
      }
    }
    outer_sx_terms = vapply(seq_len(m), function(i) sprintf("SUM(__sx_%d) AS sum_wx_%d", i, i), character(1))
    outer_rss_terms = vapply(seq_len(m), function(i) sprintf("SUM(__rss_%d) AS raw_ss_%d", i, i), character(1))

    sql = paste0(
      "WITH base AS (\n  SELECT ", paste(base_cols, collapse = ", "), " ", from_statement, "\n),\n",
      "grp AS (\n  SELECT ", paste(inner_terms, collapse = ", "), "\n  FROM base\n  GROUP BY ", fe[1L], "\n)\n",
      "SELECT\n  CAST(SUM(__n) AS BIGINT) AS n_total,\n  CAST(COUNT(*) AS BIGINT) AS n_fe1,\n",
      "  SUM(__w) AS sum_w,\n  SUM(__w * __ym) AS sum_wy_raw,\n  SUM(__w * __ym * __ym) AS sum_wym_sq,\n  ",
      paste(c(outer_sx_terms, outer_rss_terms, outer_cov_terms), collapse = ",\n  "), "\nFROM grp"
    )
    df = tryCatch(dbGetQuery(conn, sql), error = function(e) NULL)
    if (is.null(df) || nrow(df) != 1L) {
      return(NULL)
    }
    n_total = as.numeric(df[["n_total"]])
    n_fe1 = as.numeric(df[["n_fe1"]])
    sum_w = as.numeric(df[["sum_w"]])
    if (!is.finite(n_total) || n_total < 1 || !is.finite(sum_w) || sum_w <= 0) {
      return(NULL)
    }

    cross = matrix(0, nrow = m, ncol = m, dimnames = list(all_vars, all_vars))
    idx = 1L
    for (i in seq_len(m)) {
      for (j in seq_len(i)) {
        val = as.numeric(df[[cov_names[idx]]])
        cross[i, j] = val
        cross[j, i] = val
        idx = idx + 1L
      }
    }
    if (any(!is.finite(cross))) {
      return(NULL)
    }
    for (i in seq_len(m)) {
      raw_ss_i = as.numeric(df[[sprintf("raw_ss_%d", i)]])
      sum_wx_i = as.numeric(df[[sprintf("sum_wx_%d", i)]])
      col_tss = max(raw_ss_i - (sum_wx_i^2) / sum_w, 0.0)
      if (raw_ss_i > 1e10 * max(col_tss, 1e-30) && (cross[i, i] < 0 || abs(cross[i, i]) > 1e-24 * max(raw_ss_i, 1e-30))) {
        return(NULL)
      }
      if (i >= 2L && (col_tss <= 1e-14 * max(raw_ss_i, 1e-30) || cross[i, i] <= 1e-11 * max(col_tss, 1e-30))) {
        cross[i, ] = 0.0
        cross[, i] = 0.0
      }
    }
    sum_wy_raw = as.numeric(df[["sum_wy_raw"]])
    sum_wym_sq = as.numeric(df[["sum_wym_sq"]])
    tss_total = cross[1L, 1L] + max(0, sum_wym_sq - (sum_wy_raw^2) / sum_w)
  } else {
    # Low-memory no-join path for m > 6 (e.g. many-covariates with 21 variables):
    # only m SUM() states per group in the GROUP BY hash table, plus 1 ungrouped raw moments pass.
    raw_terms = c(
      "CAST(COUNT(*) AS BIGINT) AS n_total",
      if (is.null(w_col)) paste0(cast_dbl("COUNT(*)"), " AS sum_w") else "SUM(__w_in) AS sum_w",
      if (is.null(w_col)) "SUM(__v1) AS sum_wy_raw" else "SUM(__w_in * __v1) AS sum_wy_raw",
      if (is.null(w_col)) sprintf("SUM(__v%d) AS sum_wx_%d", seq_len(m), seq_len(m))
      else sprintf("SUM(__w_in * __v%d) AS sum_wx_%d", seq_len(m), seq_len(m))
    )
    btw_terms = "CAST(COUNT(*) AS BIGINT) AS n_fe1"
    for (i in seq_len(m)) {
      for (j in seq_len(i)) {
        raw_terms = c(
          raw_terms,
          if (is.null(w_col)) sprintf("SUM(__v%d * __v%d) AS r_%d_%d", i, j, i, j)
          else sprintf("SUM(__w_in * __v%d * __v%d) AS r_%d_%d", i, j, i, j)
        )
        btw_terms = c(btw_terms, sprintf("SUM((__s%d * __s%d) / __w) AS b_%d_%d", i, j, i, j))
      }
    }
    grp_sums = c(
      if (is.null(w_col)) paste0(cast_dbl("COUNT(*)"), " AS __w") else "SUM(__w_in) AS __w",
      if (is.null(w_col)) sprintf("SUM(__v%d) AS __s%d", seq_len(m), seq_len(m))
      else sprintf("SUM(__w_in * __v%d) AS __s%d", seq_len(m), seq_len(m))
    )
    base_subq = paste0("SELECT ", paste(base_cols, collapse = ", "), " ", from_statement)
    q_raw = paste0("WITH base AS (", base_subq, ") SELECT ", paste(raw_terms, collapse = ", "), " FROM base")
    q_btw = paste0(
      "WITH base AS (", base_subq, "), grp AS (SELECT ", paste(grp_sums, collapse = ", "),
      " FROM base GROUP BY ", fe[1L], ") SELECT ", paste(btw_terms, collapse = ", "), " FROM grp"
    )
    sql = q_btw
    df_raw = tryCatch(dbGetQuery(conn, q_raw), error = function(e) NULL)
    df_btw = tryCatch(dbGetQuery(conn, q_btw), error = function(e) NULL)
    if (is.null(df_raw) || is.null(df_btw) || nrow(df_raw) != 1L || nrow(df_btw) != 1L) {
      return(NULL)
    }
    n_total = as.numeric(df_raw[["n_total"]])
    n_fe1 = as.numeric(df_btw[["n_fe1"]])
    sum_w = as.numeric(df_raw[["sum_w"]])
    if (!is.finite(n_total) || n_total < 1 || !is.finite(sum_w) || sum_w <= 0) {
      return(NULL)
    }
    cross = matrix(0, nrow = m, ncol = m, dimnames = list(all_vars, all_vars))
    for (i in seq_len(m)) {
      for (j in seq_len(i)) {
        val = as.numeric(df_raw[[sprintf("r_%d_%d", i, j)]]) - as.numeric(df_btw[[sprintf("b_%d_%d", i, j)]])
        cross[i, j] = val
        cross[j, i] = val
      }
    }
    if (any(!is.finite(cross))) {
      return(NULL)
    }
    for (i in seq_len(m)) {
      r_ii = as.numeric(df_raw[[sprintf("r_%d_%d", i, i)]])
      sum_wx_i = as.numeric(df_raw[[sprintf("sum_wx_%d", i)]])
      col_tss = max(r_ii - (sum_wx_i^2) / sum_w, 0.0)
      if (r_ii > 1e10 * max(col_tss, 1e-30) && (cross[i, i] < 0 || abs(cross[i, i]) > 1e-24 * max(r_ii, 1e-30))) {
        return(NULL)
      }
      if (i >= 2L && (col_tss <= 1e-14 * max(r_ii, 1e-30) || cross[i, i] <= 1e-11 * max(col_tss, 1e-30))) {
        cross[i, ] = 0.0
        cross[, i] = 0.0
      }
    }
    sum_wy_raw = as.numeric(df_raw[["sum_wy_raw"]])
    tss_total = max(0, as.numeric(df_raw[["r_1_1"]]) - (sum_wy_raw^2) / sum_w)
  }

  fit = fit_ols(cross, yvar, xvar_names, drop_collinear = TRUE, verbose = isTRUE(inputs[["verbose"]]))
  betahat = fit[["coef"]]
  xvar_names_kept = fit[["x"]]
  collin_vars = fit[["dropped"]]
  p_kept = length(xvar_names_kept)
  rss = fit[["rss"]]
  df_fe = n_fe1
  df_res = max(n_total - p_kept - df_fe, 1)

  vcov_mat = compute_vcov(
    vcov_type = "iid",
    strategy = "demean",
    XtX_inv = fit[["bread"]],
    rss = rss,
    df_res = df_res,
    nobs_orig = n_total,
    n_params = p_kept + df_fe,
    meat = NULL
  )
  attr(vcov_mat, "rss") = rss
  attr(vcov_mat, "tss") = tss_total

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = inputs[["fml"]],
    yvar = yvar,
    xvars = standardize_coef_names(xvar_names_kept),
    collin.var = standardize_coef_names(collin_vars),
    fe = fe,
    weights = w_col,
    query_string = sql,
    nobs = 1L,
    nobs_orig = n_total,
    strategy = "demean",
    compression_ratio_est = inputs[["compression_ratio_est"]],
    df_residual = df_res,
    n_fe_levels = n_fe1
  )
}

#' Fast FE-only cell-moments strategy for panels with repeated FE cells
#'
#' Groups only by fixed effects (and cluster_var when clustered), computing
#' cell counts, means, and within-cell covariances in 1 SQL query.
#' Recovers exact row-level OLS coefficients, total TSS, and IID or clustered SEs.
#' @keywords internal
execute_cell_moments_fast = function(inputs, xvars_sql, xvar_names) {
  conn = inputs[["conn"]]
  backend = detect_backend(conn)[["name"]]
  fe = inputs[["fe"]]
  vcov_type_req = inputs[["vcov_type_req"]]
  if (!backend %in% c("duckdb", "spark") ||
      !length(fe) ||
      (length(fe) == 1L && identical(vcov_type_req, "iid")) ||
      !vcov_type_req %in% c("iid", "cluster") ||
      isTRUE(inputs[["sql_only"]]) ||
      isTRUE(inputs[["data_only"]]) ||
      isTRUE(inputs[["has_extreme_offset"]]) ||
      !is.null(getOption("dbreg.ap_method")) ||
      !is.null(getOption("dbreg.ap_max_iter")) ||
      !is.null(getOption("dbreg.ap_tol")) ||
      !is.null(getOption("dbreg.ap_batch_size"))) {
    return(NULL)
  }
  sample_df = inputs[["sample_df"]]
  if (!is.null(sample_df) && nrow(sample_df) < 256L) {
    return(NULL)
  }
  yvar = inputs[["yvar"]]
  w_col = inputs[["weights"]]
  cluster_var = if (identical(vcov_type_req, "cluster")) inputs[["cluster_var"]] else NULL
  all_vars = c(yvar, xvar_names)
  all_sql = c(yvar, xvars_sql)
  m = length(all_vars)
  if (m < 2L || m > 10L) {
    return(NULL)
  }
  from_statement = inputs[["from_statement"]]
  group_cols = unique(c(fe, cluster_var))
  group_expr = paste(group_cols, collapse = ", ")
  default_cap = if (identical(backend, "spark")) 50000L else 15000L
  c_max = if (is.null(inputs[["compress_nmax"]])) default_cap else as.integer(min(inputs[["compress_nmax"]], default_cap))
  max_ratio = if (identical(backend, "spark")) 0.50 else 0.50
  n_total_est = inputs[["n_total_est"]]
  cell_cap = if (!is.null(n_total_est) && is.finite(n_total_est)) {
    min(default_cap, as.integer(floor(max_ratio * n_total_est)), c_max)
  } else {
    min(default_cap, c_max)
  }
  if (!is.finite(cell_cap) || cell_cap < 1L) {
    return(NULL)
  }
  if (backend %in% c("duckdb", "spark")) {
    # Fast 4096-row prefix probe: putting LIMIT inside the subquery prevents
    # scanning/hashing the entire table when every row is a unique cell.
    probe_sql = paste0(
      "SELECT CAST(COUNT(*) AS BIGINT) AS g FROM (SELECT DISTINCT ", group_expr,
      " FROM (", sql_limit(paste("SELECT", group_expr, from_statement), 4096L, backend), ") s) t"
    )
    g_probe = tryCatch(as.numeric(dbGetQuery(conn, probe_sql)[["g"]]), error = function(e) NA_real_)
    if (!is.finite(g_probe) || g_probe > 2048L) {
      return(NULL)
    }
    # On remote Spark/Databricks, verify total distinct cells <= cell_cap using
    # a 1-integer COUNT(*) before pulling wide COVAR_POP columns over ODBC.
    if (identical(backend, "spark")) {
      cnt_sql = paste0(
        "SELECT CAST(COUNT(*) AS BIGINT) AS g FROM (",
        sql_limit(paste("SELECT 1 AS __one", from_statement, "GROUP BY", group_expr), cell_cap + 1L, backend),
        ") _cg"
      )
      g_tot = tryCatch(as.numeric(dbGetQuery(conn, cnt_sql)[["g"]]), error = function(e) NA_real_)
      if (!is.finite(g_tot) || g_tot < 1 || g_tot > cell_cap) {
        return(NULL)
      }
    }
  }
  if (isTRUE(inputs[["verbose"]])) {
    message("[dbreg] Using cell-moments fast path")
  }

  mean_cols = paste0("__cm_", seq_len(m))
  cov_terms = character()
  cov_names = character()
  cast_dbl = function(x) sql_cast_double(x, conn)
  if (is.null(w_col)) {
    w_select = paste0(cast_dbl("COUNT(*)"), " AS __w")
    n_select = "CAST(COUNT(*) AS BIGINT) AS __n"
    mean_sql = paste0("AVG(", cast_dbl(all_sql), ") AS ", mean_cols)
    for (i in seq_len(m)) {
      for (j in seq_len(i)) {
        nm = sprintf("__cv_%d_%d", i, j)
        cov_names = c(cov_names, nm)
        cov_terms = c(cov_terms, sprintf("COVAR_POP(%s, %s) AS %s", cast_dbl(all_sql[i]), cast_dbl(all_sql[j]), nm))
      }
    }
  } else {
    w_sql = cast_dbl(w_col)
    w_select = paste0("SUM(", w_sql, ") AS __w")
    n_select = "CAST(COUNT(*) AS BIGINT) AS __n"
    mean_sql = paste0("SUM(", w_sql, " * ", cast_dbl(all_sql), ") / SUM(", w_sql, ") AS ", mean_cols)
    for (i in seq_len(m)) {
      for (j in seq_len(i)) {
        nm = sprintf("__cv_%d_%d", i, j)
        cov_names = c(cov_names, nm)
        cov_terms = c(cov_terms, sprintf("SUM(%s * %s * %s) AS %s", w_sql, cast_dbl(all_sql[i]), cast_dbl(all_sql[j]), nm))
      }
    }
  }
  cell_sql = sql_limit(
    paste0(
      "SELECT ", group_expr, ", ", n_select, ", ", w_select, ", ",
      paste(c(mean_sql, cov_terms), collapse = ", "), " ",
      from_statement, " GROUP BY ", group_expr
    ),
    cell_cap + 1L,
    backend
  )
  cells = tryCatch(dbGetQuery(conn, cell_sql), error = function(e) NULL)
  if (is.null(cells) || !nrow(cells) || nrow(cells) > cell_cap) {
    return(NULL)
  }
  n_cells = nrow(cells)

  w = as.numeric(cells[["__w"]])
  n_total = sum(as.numeric(cells[["__n"]]))
  if (any(!is.finite(w) | w <= 0) || !is.finite(n_total) || n_total < 1000 || nrow(cells) > max_ratio * n_total) {
    return(NULL)
  }

  # Build per-cell covariance lists and total W_within
  W_within = matrix(0, nrow = m, ncol = m)
  cell_cov = matrix(0, nrow = nrow(cells), ncol = m * (m + 1L) / 2L)
  idx_cov = 1L
  for (i in seq_len(m)) {
    for (j in seq_len(i)) {
      raw_cv = as.numeric(cells[[cov_names[idx_cov]]])
      if (is.null(w_col)) {
        # w * COVAR_POP(v_i, v_j)
        w_cv = w * raw_cv
      } else {
        w_cv = raw_cv - w * as.numeric(cells[[mean_cols[i]]]) * as.numeric(cells[[mean_cols[j]]])
      }
      cell_cov[, idx_cov] = w_cv
      val = sum(w_cv)
      W_within[i, j] = val
      W_within[j, i] = val
      idx_cov = idx_cov + 1L
    }
  }
  if (any(!is.finite(W_within))) {
    return(NULL)
  }

  Y_raw = as.matrix(cells[mean_cols])
  storage.mode(Y_raw) = "double"
  if (any(!is.finite(Y_raw))) {
    return(NULL)
  }
  # Guard against catastrophic cancellation on extreme uncentered offsets
  sum_w_all = sum(w)
  if (any(diag(W_within) < 0)) {
    return(NULL)
  }
  col_max = apply(abs(Y_raw), 2L, max)
  col_means_w = as.numeric(crossprod(w, Y_raw)) / sum_w_all
  col_var_between = if (nrow(Y_raw) > 1L) {
    as.numeric(crossprod(w, sweep(Y_raw, 2L, col_means_w, "-")^2)) / sum_w_all
  } else {
    rep(0.0, ncol(Y_raw))
  }
  col_sd = sqrt(pmax(diag(W_within), 0) / sum_w_all + col_var_between + 1e-30)
  if (any(!is.finite(col_sd) | col_max > 1e5 * col_sd)) {
    return(NULL)
  }

  # Total TSS from cell statistics (0 extra SQL queries!)
  y_bar_cell = Y_raw[, 1L]
  y_global_mean = sum(w * y_bar_cell) / sum(w)
  tss_total = W_within[1L, 1L] + sum(w * (y_bar_cell - y_global_mean)^2)

  n_fe = length(fe)
  codes = lapply(seq_len(n_fe), function(k) {
    col = cells[[fe[k]]]
    match(col, unique(col))
  })
  sizes = vapply(codes, max, integer(1))
  n_fe_levels = as.numeric(sizes)

  # Demean cell means (when cluster_var is not in fe, cells may repeat FE tuples,
  # which demean_cells_in_memory handles naturally via w-weighted group sums)
  Y_tilde = demean_cells_in_memory(Y_raw, w, codes, sizes)
  if (any(!is.finite(Y_tilde))) {
    return(NULL)
  }
  cross = crossprod(Y_tilde * sqrt(w)) + W_within
  sum_w_all = sum(w)
  for (i in 2:m) {
    m_i = sum(w * Y_raw[, i]) / sum_w_all
    orig_var_i = W_within[i, i] + sum(w * (Y_raw[, i] - m_i)^2)
    orig_ss_i = orig_var_i + sum_w_all * m_i * m_i
    if (orig_var_i <= 1e-24 * max(orig_ss_i, 1e-30) || cross[i, i] <= 1e-11 * max(orig_var_i, 1e-30)) {
      cross[i, ] = 0.0
      cross[, i] = 0.0
    }
  }
  rownames(cross) = all_vars
  colnames(cross) = all_vars

  verbose = isTRUE(inputs[["verbose"]])
  fit = fit_ols(cross, yvar, xvar_names, drop_collinear = TRUE, verbose = verbose)
  betahat = fit[["coef"]]
  xvar_names_kept = fit[["x"]]
  collin_vars = fit[["dropped"]]
  p_kept = length(xvar_names_kept)
  rss = fit[["rss"]]
  df_fe = sum(n_fe_levels) - (n_fe - 1)
  df_res = max(n_total - p_kept - df_fe, 1)

  meat = NULL
  n_params_cluster = p_kept + df_fe
  if (identical(vcov_type_req, "cluster")) {
    kept_idx = match(xvar_names_kept, all_vars) # indices in 2..m
    beta_vec = as.numeric(betahat)
    # 1. Between-cell score: w_c * x_tilde_c * (y_tilde_c - x_tilde_c * beta)
    x_tilde_kept = Y_tilde[, kept_idx, drop = FALSE]
    e_tilde_cell = Y_tilde[, 1L] - as.numeric(x_tilde_kept %*% beta_vec)
    scores_cell = x_tilde_kept * (w * e_tilde_cell)

    # 2. Within-cell score: W_within_c[X, y] - W_within_c[X, X] %*% beta
    cov_idx = function(a, b) {
      if (a >= b) as.integer(a * (a - 1L) / 2L + b) else as.integer(b * (b - 1L) / 2L + a)
    }
    for (a_pos in seq_len(p_kept)) {
      a_var = kept_idx[a_pos]
      w_xy_c = cell_cov[, cov_idx(a_var, 1L)]
      w_xx_beta_c = numeric(nrow(cells))
      for (b_pos in seq_len(p_kept)) {
        b_var = kept_idx[b_pos]
        w_xx_beta_c = w_xx_beta_c + cell_cov[, cov_idx(a_var, b_var)] * beta_vec[b_pos]
      }
      scores_cell[, a_pos] = scores_cell[, a_pos] + (w_xy_c - w_xx_beta_c)
    }

    cl_col = cells[[cluster_var]]
    cl_codes = match(cl_col, unique(cl_col))
    cluster_scores = rowsum(scores_cell, cl_codes, reorder = FALSE)
    meat = crossprod(cluster_scores)
    rownames(meat) = xvar_names_kept
    colnames(meat) = xvar_names_kept
    attr(meat, "n_clusters") = nrow(cluster_scores)
    if (identical(inputs[["ssc"]], "nested")) {
      # Check nesting directly in memory from cells!
      nested_df = 0L
      for (k in seq_len(n_fe)) {
        # Nested iff each FE level maps to 1 unique cluster in cells
        n_pairs = nrow(unique(cbind(codes[[k]], cl_codes)))
        if (n_pairs == sizes[k]) {
          nested_df = nested_df + max(sizes[k] - 1L, 0L)
        }
      }
      n_params_cluster = p_kept + df_fe - nested_df
    }
  }

  vcov_mat = compute_vcov(
    vcov_type = vcov_type_req,
    strategy = "demean",
    XtX_inv = fit[["bread"]],
    rss = rss,
    df_res = df_res,
    nobs_orig = n_total,
    n_params = n_params_cluster,
    meat = meat
  )
  attr(vcov_mat, "rss") = rss
  attr(vcov_mat, "tss") = tss_total

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = inputs[["fml"]],
    yvar = yvar,
    xvars = standardize_coef_names(xvar_names_kept),
    collin.var = standardize_coef_names(collin_vars),
    fe = fe,
    weights = w_col,
    query_string = cell_sql,
    nobs = nrow(cells),
    nobs_orig = n_total,
    strategy = "demean",
    compression_ratio_est = n_cells / n_total,
    df_residual = df_res,
    n_fe_levels = n_fe_levels
  )
}

#' Execute demean strategy (1+ fixed effects)
#' 
#' Double demeaning / within estimator. Gives identical coefficients to 
#' fixed effects regression.
#' 
#' @keywords internal
execute_demean_strategy = function(inputs) {
  env2env(
    inputs,
    environment(),
    c(
      "from_statement", "conn", "sql_only", "data_only",
      "vcov_type_req", "fml", "fe", "xvars", "yvar", "verbose", "weights",
      "compression_ratio_est", "ssc"
    )
  )
  # Expand factors and interactions to SQL expressions (numeric terms pass
  # through unchanged)
  table_ref = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE)
  sql_design = sql_model_matrix(
    fml,
    conn,
    table_ref,
    expand = "all",
    fe_vars = fe,
    schema_cache = inputs[["schema_zero"]]
  )
  xvars_sql = sql_design[["select_exprs"]]
  xvar_names = sql_design[["aliases"]]
  register_factor_display(inputs, sql_design[["factor_levels"]], sql_design[["level_aliases"]], sql_design[["i_columns"]])

  fast_1fe = execute_1fe_moments_fast(inputs, xvars_sql, xvar_names)
  if (!is.null(fast_1fe)) {
    return(fast_1fe)
  }
  fast_cells = execute_cell_moments_fast(inputs, xvars_sql, xvar_names)
  if (!is.null(fast_cells)) {
    return(fast_cells)
  }
  fast_cpp = execute_local_hdfe_cpp(inputs, xvars_sql, xvar_names)
  if (!is.null(fast_cpp)) {
    return(fast_cpp)
  }
  
  frame = build_demean_frame(inputs, xvars_sql, xvar_names)
  on.exit(frame[["cleanup"]](), add = TRUE)
  demean_sql = frame_moments_sql(frame, yvar, xvar_names, conn)
  if (sql_only) {
    return(demean_sql)
  }

  # Execute SQL and build matrices
  if (verbose) {
    message(if (!is.null(weights)) "[dbreg] Executing weighted demean SQL\n" else "[dbreg] Executing demean SQL\n")
  }
  demean_df = dbGetQuery(conn, demean_sql)
  if (data_only) {
    demean_df[["dbreg_tss"]] = NULL
    return(demean_df)
  }
  n_total = as.numeric(demean_df[["n_total"]])
  n_fe_levels = vapply(seq_along(fe), function(k) {
    val = demean_df[[sprintf("n_fe%d", k)]]
    if (is.null(val)) 1 else as.numeric(val)
  }, numeric(1))

  S = cross_moments(demean_df, xvar_names, yvar, intercept = FALSE)
  fit = fit_ols(S, yvar, xvar_names, drop_collinear = TRUE, verbose = verbose)
  betahat = fit[["coef"]]
  xvar_names_kept = fit[["x"]]
  collin_vars = fit[["dropped"]]
  p_kept = length(xvar_names_kept)
  rss = fit[["rss"]]
  n_fe = length(fe)
  df_fe = sum(n_fe_levels) - (n_fe - 1)
  df_res = max(n_total - p_kept - df_fe, 1)
  
  # Compute meat matrix if needed (HC1 or cluster)
  meat = fit_meat(fit, frame, yvar, inputs)
  n_params_cluster = p_kept + df_fe  # K for CR1 correction
  if (vcov_type_req == "cluster") {
    # For ssc = "nested", exclude nested FE levels from K
    if (ssc == "nested") {
      n_params_cluster = p_kept + df_fe - nested_fe_df(inputs, n_fe_levels = n_fe_levels)
    }
  }
  
  vcov_mat = compute_vcov(
    vcov_type = vcov_type_req,
    strategy = "demean",
    XtX_inv = fit[["bread"]],
    rss = rss,
    df_res = df_res,
    nobs_orig = n_total,
    n_params = n_params_cluster,
    meat = meat
  )
  attr(vcov_mat, "rss") = rss
  tss_inline = if ("dbreg_tss" %in% names(demean_df)) as.numeric(demean_df[["dbreg_tss"]]) else NA_real_
  attr(vcov_mat, "tss") = if (is.finite(tss_inline)) tss_inline else source_tss(inputs)

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvar_names_kept),
    collin.var = standardize_coef_names(collin_vars),
    fe = fe,
    weights = weights,
    query_string = demean_sql,
    nobs = 1L,
    nobs_orig = n_total,
    strategy = "demean",
    compression_ratio_est = compression_ratio_est,
    df_residual = df_res,
    n_fe_levels = n_fe_levels
  )
}

#' Execute true Mundlak/CRE strategy
#'
#' Regresses Y on X plus group means of X for each fixed effect.
#' Y is NOT demeaned - predictions are on the original scale.
#'
#' @keywords internal
execute_mundlak_strategy = function(inputs) {
  env2env(
    inputs,
    environment(), c(
      "from_statement", "conn", "cluster_var", "sql_only",
      "verbose", "data_only", "vcov_type_req", "yvar", "fe", "fml", "xvars",
      "weights", "compression_ratio_est"
    )
  )
  n_fe = length(fe)

  if (n_fe == 0) {
    stop("mundlak strategy requires at least one fixed effect")
  }

  # Expand factors and interactions to SQL expressions (numeric terms pass
  # through unchanged)
  table_ref = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE)
  sql_design = sql_model_matrix(
    fml,
    conn,
    table_ref,
    expand = "all",
    fe_vars = fe,
    schema_cache = inputs[["schema_zero"]]
  )
  xvars_sql = sql_design[["select_exprs"]]
  xvar_names = sql_design[["aliases"]]
  register_factor_display(inputs, sql_design[["factor_levels"]], sql_design[["level_aliases"]], sql_design[["i_columns"]])
  
  weights_expr_base = sql_weight_expr(weights)
  weights_expr_aug = if (is.null(weights)) NULL else sql_weight_expr("weights")


  # Build base CTE with expanded columns AND original xvars (for group means)
  base_select = c(fe, yvar, xvars)
  for (i in seq_along(xvar_names)) {
    # Only add expanded terms that aren't already in original xvars
    if (!xvar_names[i] %in% xvars) {
      base_select = c(base_select, sprintf("%s AS %s", xvars_sql[i], xvar_names[i]))
    }
  }
  if (!is.null(weights) && !weights %in% c(fe, yvar, xvars, xvar_names)) {
    base_select = c(base_select, weights)
  }
  if (!is.null(cluster_var) && !cluster_var %in% c(fe, yvar, xvars, xvar_names, weights)) {
    base_select = c(base_select, cluster_var)
  }

  # Group means of every regressor column (incl. factor dummies and
  # interactions), one set per FE. Anything less isn't FE-equivalent (#77).
  # Means get opaque internal names, with display names registered below.
  cte_parts = character(0)
  join_parts = character(0)
  aug_bar_parts = character(0)
  xbar_all = character(0)
  for (k in seq_along(fe)) {
    fe_k = fe[k]
    xbar_k = if (length(xvar_names)) sprintf("dbreg_bar%d_%d", k, seq_along(xvar_names)) else character(0)
    xbar_all = c(xbar_all, xbar_k)
    means_cols = vapply(
      seq_along(xvar_names),
      function(i) sql_weighted_mean(xvar_names[i], weights_expr_base, xbar_k[i]),
      character(1)
    )
    cte_parts = c(cte_parts, if (length(means_cols)) {
      sprintf("fe%d_means AS (SELECT %s, %s FROM base GROUP BY %s)", k, fe_k, paste(means_cols, collapse = ", "), fe_k)
    } else {
      sprintf("fe%d_means AS (SELECT DISTINCT %s FROM base)", k, fe_k)
    })
    join_parts = c(join_parts, sprintf("JOIN fe%d_means m%d ON b.%s = m%d.%s", k, k, fe_k, k, fe_k))
    aug_bar_parts = c(aug_bar_parts, paste0("m", k, ".", xbar_k))
  }

  # Select columns for augmented table (include FE for counting)
  aug_select_parts = c(sprintf("b.%s", fe), sprintf("b.%s", yvar), sprintf("b.%s", xvar_names))
  if (!is.null(cluster_var) && !cluster_var %in% c(fe, yvar, xvar_names)) {
    aug_select_parts = c(aug_select_parts, sprintf("b.%s AS %s", cluster_var, cluster_var))
  }
  if (!is.null(weights)) {
    aug_select_parts = c(aug_select_parts, sprintf("b.%s AS weights", weights))
  }
  aug_select = paste(c(aug_select_parts, aug_bar_parts), collapse = ", ")

  # Display names for the means: "<coef name>_bar_<fe>"
  map = inputs[["name_map"]]
  coef_map = map
  is_var = names(coef_map) %in% names(inputs[["source_map"]])
  coef_map[is_var] = coef_var_name(coef_map[is_var])
  term_display = standardize_coef_names(restore_names(xvar_names, coef_map))
  fe_display = restore_names(fe, map)
  mundlak_means = data.frame(
    term = rep(term_display, length(fe)),
    fe = rep(fe_display, each = length(xvar_names)),
    name = paste0(rep(term_display, length(fe)), "_bar_", rep(fe_display, each = length(xvar_names)))
  )
  inputs[["name_map"]] = c(map, setNames(mundlak_means[["name"]], xbar_all))

  # Regressors before means, so collinearity (e.g. a regressor that's constant
  # within groups) drops the mean and keeps the regressor, as in CRE
  all_regressors = c(xvar_names, xbar_all)

  frame = list(
    cte_sql = paste0(
      "WITH base AS (SELECT ", paste(base_select, collapse = ", "), " ", from_statement, "),\n",
      paste(cte_parts, collapse = ",\n"), ",\n",
      "augmented AS (SELECT ", aug_select, " FROM base b ", paste(join_parts, collapse = " "), ")"
    ),
    cte_name = "augmented",
    cols = setNames(c(yvar, all_regressors), c(yvar, all_regressors)),
    weights_expr = weights_expr_aug,
    intercept = TRUE,
    cast = TRUE,
    prefix_terms = c(
      sql_count(conn, "n_total"),
      if (n_fe >= 1) sql_count(conn, "n_fe1", fe[1], distinct = TRUE) else "1 AS n_fe1",
      if (n_fe >= 2) sql_count(conn, "n_fe2", fe[2], distinct = TRUE) else "1 AS n_fe2"
    )
  )
  mundlak_sql = frame_moments_sql(frame, yvar, all_regressors, conn)

  if (sql_only) {
    return(mundlak_sql)
  }

  if (verbose) {
    message(if (!is.null(weights)) "[dbreg] Executing weighted mundlak SQL\n" else "[dbreg] Executing mundlak SQL\n")
  }
  mundlak_df = dbGetQuery(conn, mundlak_sql)
  if (data_only) {
    return(mundlak_df)
  }

  n_total = as.numeric(mundlak_df[["n_total"]])
  n_fe1 = as.numeric(mundlak_df[["n_fe1"]])
  n_fe2 = as.numeric(mundlak_df[["n_fe2"]])

  S = cross_moments(mundlak_df, all_regressors, yvar)
  vars_all = c("(Intercept)", all_regressors)
  p = length(vars_all)
  fit = fit_ols(S, yvar, vars_all, drop_collinear = TRUE, verbose = verbose)
  betahat = fit[["coef"]]
  p = length(fit[["x"]])
  rss = fit[["rss"]]
  tss = moment_tss(S, yvar)
  df_res = max(n_total - p, 1)

  # Compute meat matrix if needed (HC1 or cluster)
  meat = fit_meat(fit, frame, yvar, inputs)

  vcov_mat = compute_vcov(
    vcov_type = vcov_type_req,
    strategy = "mundlak",
    XtX_inv = fit[["bread"]],
    rss = rss,
    df_res = df_res,
    nobs_orig = n_total,
    n_params = p,
    meat = meat
  )
  attr(vcov_mat, "rss") = rss
  attr(vcov_mat, "tss") = tss

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvar_names),
    collin.var = fit[["dropped"]],
    fe = fe,
    weights = weights,
    query_string = mundlak_sql,
    nobs = 1L,
    nobs_orig = n_total,
    strategy = "mundlak",
    compression_ratio_est = compression_ratio_est,
    df_residual = df_res,
    mundlak_means = mundlak_means,
    n_fe1 = n_fe1,
    n_fe2 = n_fe2
  )
}

#' Execute compress strategy (groupby compression)
#' @keywords internal
execute_compress_strategy = function(inputs) {
  env2env(
    inputs,
    environment(),
    c(
      "has_interactions", "conn", "sql_only", "data_only", "vcov_type_req",
      "fml", "fe", "xvars", "weights", "yvar", "verbose", "intercept",
      "compression_ratio_est", "ssc"
    )
  )
  from_statement = inputs[["from_statement"]]
  # catch for sampled (limited) queries
  if (grepl("LIMIT\\s+\\d+\\s*$", from_statement, ignore.case = TRUE)) {
    from_statement = glue("FROM (SELECT * {from_statement})")
  }

  # Handle interactions: expand to SQL expressions
  if (isTRUE(has_interactions)) {
    # Extract table name from FROM statement for sql_model_matrix
    table_ref = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE)
    
    # Get SQL expansions for RHS terms (expand interactions only, keep main effects as-is)
    sql_design = sql_model_matrix(
      fml,
      conn,
      table_ref,
      expand = "interactions",
      fe_vars = fe,
      intercept = intercept
    )
    
    # Build SELECT expressions with aliases
    select_exprs = paste0(sql_design[["select_exprs"]], " AS ", sql_design[["aliases"]])
    xvars_sql = paste(select_exprs, collapse = ", ")
    xvar_names = sql_design[["aliases"]]
    register_factor_display(inputs, sql_design[["factor_levels"]], sql_design[["level_aliases"]], sql_design[["i_columns"]])
  } else {
    xvars_sql = paste(xvars, collapse = ", ")
    xvar_names = xvars
  }
  
  weights_expr = sql_weight_expr(weights)
  # FE columns (no expansion needed - used for grouping)
  fe_sql = if (length(fe)) paste(fe, collapse = ", ") else NULL
  
  # Combined columns for SELECT and GROUP BY
  all_cols_sql = if (!is.null(fe_sql)) paste(xvars_sql, fe_sql, sep = ", ") else xvars_sql
  group_cols = if (!is.null(fe_sql)) c(xvar_names, fe) else xvar_names
  group_cols_sql = paste(group_cols, collapse = ", ")
  moment_terms = build_weighted_moment_terms(
    y_sql = yvar,
    weights_expr = weights_expr,
    prefix_terms = "COUNT(*) AS n",
    include_w_sq = TRUE
  )
  
  query_string = paste0(
    "WITH cte AS (\n    SELECT\n        ",
    all_cols_sql,
    ",\n        ",
    paste(moment_terms, collapse = ",\n        "),
    "\n    ",
    from_statement,
    "\n    GROUP BY ",
    group_cols_sql,
    "\n    )\n    SELECT\n    *,\n    sum_wy / sum_w AS mean_Y,\n    sqrt(sum_w) AS wts,\n",
    # Cell ids, reproducible in later queries (see compute_meat_cluster_compress_sql())
    "    ROW_NUMBER() OVER (ORDER BY ", group_cols_sql, ") AS dbreg_cell\n    FROM cte"
  )

  if (sql_only) {
    return(query_string)
  }
  if (verbose) {
    message(if (!is.null(weights)) "[dbreg] Executing weighted compress strategy SQL\n" else "[dbreg] Executing compress strategy SQL\n")
  }
  exec_sql = query_string
  prefix_guarded = isTRUE(inputs[["compress_prefix_fastpath"]]) && !data_only
  if (prefix_guarded) {
    c_cap = as.integer(inputs[["compress_nmax"]])
    exec_sql = sql_limit(query_string, c_cap + 1L, detect_backend(conn)[["name"]])
  }
  compressed_dat = decode_compressed_moments(dbGetQuery(conn, exec_sql))
  nobs_orig = sum(compressed_dat[["n"]])
  nobs_comp = nrow(compressed_dat)
  compression_ratio = nobs_comp / max(nobs_orig, 1)
  if (prefix_guarded &&
      (nobs_comp > as.integer(inputs[["compress_nmax"]]) ||
       (!is.null(inputs[["compress_ratio"]]) && compression_ratio > inputs[["compress_ratio"]]))) {
    inputs[["compress_prefix_fastpath"]] = FALSE
    if (length(fe) > 0L) {
      return(execute_demean_strategy(inputs))
    } else {
      return(execute_moments_strategy(inputs))
    }
  }

  if (verbose && compression_ratio > 0.8) {
    warning(paste0(
      sprintf(
        "[dbreg] compression ineffective (%.1f%% of original rows). ",
        100 * compression_ratio
      ),
      sprintf("Consider strategy = '%s'.", if (length(fe)) "demean" else "moments")
    ))
  }

  if (length(fe)) {
    for (f in fe) {
      compressed_dat[[f]] = factor(compressed_dat[[f]])
    }
  }
  if (data_only) {
    compressed_dat[["dbreg_cell"]] = NULL
    return(compressed_dat)
  }

  # Build design matrix
  # Use expanded column names if interactions were present
  design_vars = if (isTRUE(has_interactions)) xvar_names else xvars
  # Factor dummies (incl. FE) built in R are named after their (safe) variable
  # and level; register display names for them
  is_cat = vapply(c(design_vars, fe), function(v) {
    v %in% names(compressed_dat) && (is.factor(compressed_dat[[v]]) || is.character(compressed_dat[[v]]))
  }, logical(1))
  register_factor_display(inputs, lapply(setNames(nm = c(design_vars, fe)[is_cat]), function(v) unique(compressed_dat[[v]])))
  # A fixed effect with one observed level spans exactly the constant.
  constant_fe = fe[vapply(compressed_dat[fe], nlevels, integer(1)) == 1L]
  terms = setdiff(c(design_vars, fe), constant_fe)
  formula = if (length(terms)) reformulate(terms, intercept = intercept || length(constant_fe) > 0L) else ~1
  X = sparse.model.matrix(
    formula,
    compressed_dat
  )
  if (ncol(X) == 0) {
    stop("Design matrix has zero columns.")
  }
  Y = compressed_dat[, "mean_Y"]
  wts = compressed_dat[["wts"]]
  Xw = X * wts
  Yw = Y * wts
  XtX = crossprod(Xw)
  XtY = crossprod(Xw, Yw)

  # Detect and handle collinearity
  collin = detect_collinearity(XtX, XtY, verbose = verbose)
  XtX = collin[["XtX"]]
  XtY = collin[["Xty"]]
  collin_vars = collin[["drop_names"]]
  if (collin[["collinear"]]) {
    keep_idx = match(collin[["keep_names"]], colnames(X))
    X = X[, keep_idx, drop = FALSE]
  }

  solve_result = solve_with_fallback(XtX, XtY)
  betahat = solve_result[["betahat"]]
  XtX_inv = solve_result[["XtX_inv"]]
  if (is.null(dim(betahat))) {
    betahat = matrix(betahat, ncol = 1)
  }
  rownames(betahat) = colnames(X)
  yhat = as.numeric(X %*% betahat)

  sum_w = compressed_dat[["sum_w"]]
  sum_wy = compressed_dat[["sum_wy"]]
  sum_wy_sq = compressed_dat[["sum_wy_sq"]]
  rss_g = sum_wy_sq - 2 * yhat * sum_wy + sum_w * (yhat^2)
  rss_total = sum(rss_g)
  df_res = max(nobs_orig - ncol(X), 1)

  # Calculate TSS for R2
  sum_wy_total = sum(compressed_dat[["sum_wy"]])
  sum_wy_sq_total = sum(compressed_dat[["sum_wy_sq"]])
  sum_w_total = sum(compressed_dat[["sum_w"]])
  tss = sum_wy_sq_total - (sum_wy_total^2 / sum_w_total)
  
  # For clustered SEs, need to query cluster-by-cell stats
  meat = NULL
  n_params_cluster = ncol(X)  # K for CR1 correction
  if (vcov_type_req == "hc1" && !is.null(weights)) {
    sum_w2 = compressed_dat[["sum_w2"]]
    sum_w2y = compressed_dat[["sum_w2y"]]
    sum_w2y_sq = compressed_dat[["sum_w2y_sq"]]
    rss_g_w2 = sum_w2y_sq - 2 * yhat * sum_w2y + sum_w2 * (yhat^2)
    meat = crossprod(X, Diagonal(x = as.numeric(rss_g_w2)) %*% X)
  }
  if (vcov_type_req == "cluster") {
    # Cells are keyed on the expanded columns, so expose them (and only the
    # other columns the query needs) to it
    cells_from = if (isTRUE(has_interactions)) {
      cols = setdiff(unique(c(inputs[["cluster_var"]], yvar, weights, fe)), xvar_names)
      paste0("FROM (SELECT ", paste(c(cols, xvars_sql), collapse = ", "), " ", from_statement, ") AS dbreg_cells")
    } else {
      from_statement
    }
    # Many clusters but few cells: sum the scores by cluster in the database
    # instead of fetching one row per cluster and cell
    meat = if (use_cluster_sql(nrow(compressed_dat), ncol(X), inputs)) {
      compute_meat_cluster_compress_sql(inputs, cells_from, group_cols, compressed_dat[["dbreg_cell"]], X, list(yhat))[[1]]
    } else {
      compute_meat_cluster_compress(inputs, cells_from, group_cols, compressed_dat, X, yhat)
    }
    # For ssc = "nested", exclude nested FE levels from K
    if (ssc == "nested") {
      n_params_cluster = ncol(X) - nested_fe_df(inputs, from_statement)
    }
  }
  
  vcov_mat = compute_vcov(
    vcov_type = vcov_type_req,
    strategy = "compress",
    XtX_inv = XtX_inv,
    rss = rss_total,
    df_res = df_res,
    nobs_orig = nobs_orig,
    n_params = n_params_cluster,
    X = X,
    rss_g = rss_g,
    meat = meat
  )
  attr(vcov_mat, "rss") = rss_total
  attr(vcov_mat, "tss") = tss

  coeftable = gen_coeftable(betahat, vcov_mat, max(nobs_orig - ncol(X), 1))

  # Coefficient names for xvars (excluding intercept and FE dummies)
  # Match coefficients that start with any design_var name
  all_coef_names = rownames(coeftable)
  all_coef_names = all_coef_names[all_coef_names != "(Intercept)"]
  design_pattern = paste0("^(", paste(standardize_coef_names(design_vars), collapse = "|"), ")")
  coef_names = all_coef_names[grepl(design_pattern, all_coef_names)]

  return(
    list(
      coeftable = coeftable,
      data = compressed_dat,
      vcov = vcov_mat,
      fml = fml,
      yvar = yvar,
      xvars = standardize_coef_names(xvars),
      collin.var = standardize_coef_names(collin_vars),
      coef_names = coef_names,
      fe = fe,
      weights = weights,
      query_string = query_string,
      nobs = nobs_comp,
      nobs_orig = nobs_orig,
      strategy = "compress",
      compression_ratio = compression_ratio,
      compression_ratio_est = compression_ratio_est,
      df_residual = max(nobs_orig - ncol(X), 1)
    )
  )
}

#' Degrees of freedom of FE variables nested within cluster variable
#' 
#' For ssc = "nested", we exclude an FE's parameters from K if the FE is nested
#' within the cluster variable (i.e., each FE value belongs to exactly one
#' cluster). Matching fixest, each nested FE contributes G - 1 parameters (its
#' levels less one for the absorbed intercept), so the result is
#' sum(G_j - 1) over nested FEs.
#' 
#' @keywords internal
nested_fe_df = function(inputs, from_statement = inputs[["from_statement"]], n_fe_levels = NULL) {
  env2env(inputs, environment(), c("conn", "fe", "cluster_var"))
  if (is.null(fe) || length(fe) == 0 || is.null(cluster_var)) {
    return(0L)
  }
  backend = detect_backend(conn)[["name"]]
  sample_df = if (identical(from_statement, inputs[["from_statement"]])) inputs[["sample_df"]] else NULL
  nested_df = 0L
  for (idx in seq_along(fe)) {
    f = fe[idx]
    known_levels = if (!is.null(n_fe_levels) && length(n_fe_levels) >= idx && is.finite(n_fe_levels[idx])) {
      as.numeric(n_fe_levels[idx])
    } else {
      NULL
    }
    if (identical(f, cluster_var)) {
      n_levels = if (!is.null(known_levels)) {
        known_levels
      } else {
        count_sql = glue("SELECT COUNT(DISTINCT {f}) AS n FROM (SELECT * {from_statement}) t")
        tryCatch(as.numeric(dbGetQuery(conn, count_sql)[["n"]]), error = function(e) 0)
      }
      nested_df = nested_df + max(as.numeric(n_levels) - 1, 0)
      next
    }
    if (!is.null(sample_df) && nrow(sample_df) > 1L && all(c(f, cluster_var) %in% names(sample_df))) {
      sdf = sample_df[, c(f, cluster_var), drop = FALSE]
      if (nrow(unique(sdf)) > length(unique(sdf[[f]]))) {
        next
      }
    }
    # Nested iff no FE value spans more than one cluster
    nested_sql = sql_limit(
      glue(
        "SELECT {f} FROM (SELECT * {from_statement}) t ",
        "GROUP BY {f} HAVING COUNT(DISTINCT {cluster_var}) > 1"
      ),
      1,
      backend
    )
    n_levels = tryCatch(
      if (nrow(dbGetQuery(conn, nested_sql)) == 0) {
        if (!is.null(known_levels)) {
          known_levels
        } else {
          count_sql = glue("SELECT COUNT(DISTINCT {f}) AS n FROM (SELECT * {from_statement}) t")
          dbGetQuery(conn, count_sql)[["n"]]
        }
      } else {
        0L
      },
      error = function(e) {
        warning(
          "[dbreg] Could not check whether fixed effect '", f, "' is nested in '",
          cluster_var, "' (", conditionMessage(e), "). Treating it as not nested ",
          "for the ssc = \"nested\" correction.",
          call. = FALSE
        )
        0L
      }
    )
    nested_df = nested_df + max(as.numeric(n_levels) - 1, 0)
  }
  nested_df
}
