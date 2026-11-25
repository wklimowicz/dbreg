# 0-FE SQL sufficient-statistic IRLS ("moments" strategy) for dbglm()

#' Build dialect-safe SQL expressions for a GLM family/link
#' @keywords internal
sql_glm_family_exprs = function(family_code, log_fn, backend) {
  clamp = function(expr, lo, hi) sql_clamp(expr, lo, hi, backend)
  max2 = function(expr, fl) sql_max2(expr, fl, backend)

  eta_clamp = function(eta_s) {
    if (family_code == 1L) clamp(eta_s, "-35.0", "35.0")
    else if (family_code == 2L) clamp(eta_s, "-30.0", "30.0")
    else if (family_code == 4L) clamp(eta_s, "-8.2", "8.2")
    else if (family_code == 5L) clamp(eta_s, "-30.0", "3.6")
    else eta_s
  }

  binom_dev_sql = sprintf(
    "SUM(2.0 * __w * (CASE WHEN __y > 0 THEN __y * %1$s(__y / %2$s) ELSE 0.0 END + CASE WHEN __y < 1 THEN (1.0 - __y) * %1$s((1.0 - __y) / %3$s) ELSE 0.0 END)) AS dev",
    log_fn, max2("__mu", "1e-15"), max2("1.0 - __mu", "1e-15")
  )

  if (family_code == 1L) {
    list(
      eta_clamp = eta_clamp,
      mu_sql = "EXP(__eta)",
      w_irls_sql = "(__w * __mu)",
      s_sql = "(__w * (__y - __mu))",
      dev_sql = sprintf("SUM(2.0 * __w * (CASE WHEN __y > 0 THEN __y * %s(__y / __mu) ELSE 0.0 END - (__y - __mu))) AS dev", log_fn)
    )
  } else if (family_code == 2L) {
    list(
      eta_clamp = eta_clamp,
      mu_sql = "(1.0 / (1.0 + EXP(-__eta)))",
      w_irls_sql = "(__w * __mu * (1.0 - __mu))",
      s_sql = "(__w * (__y - __mu))",
      dev_sql = binom_dev_sql
    )
  } else if (family_code == 4L) {
    z_abs = "(ABS(__eta) * 0.70710678118654752440)"
    t_as = paste0("(1.0 / (1.0 + 0.3275911 * ", z_abs, "))")
    erfc_approx = paste0(
      "(", t_as, " * (0.254829592 + ", t_as, " * (-0.284496736 + ", t_as,
      " * (1.421413741 + ", t_as, " * (-1.453152027 + ", t_as, " * 1.061405429)))) * EXP(-", z_abs, " * ", z_abs, "))"
    )
    phi_cdf = paste0("(CASE WHEN __eta >= 0.0 THEN 1.0 - 0.5 * ", erfc_approx, " ELSE 0.5 * ", erfc_approx, " END)")
    dmu_sql = max2("0.39894228040143267794 * EXP(-0.5 * __eta * __eta)", "1e-15")
    denom = max2("__mu * (1.0 - __mu)", "1e-15")
    list(
      eta_clamp = eta_clamp,
      mu_sql = clamp(phi_cdf, "1e-15", "1.0 - 1e-15"),
      w_irls_sql = max2(paste0("__w * (", dmu_sql, ") * (", dmu_sql, ") / ", denom), "1e-30"),
      s_sql = paste0("(__w * (", dmu_sql, ") * (__y - __mu) / ", denom, ")"),
      dev_sql = binom_dev_sql
    )
  } else if (family_code == 5L) {
    dmu_sql = max2("(1.0 - __mu) * EXP(__eta)", "1e-15")
    denom = max2("__mu * (1.0 - __mu)", "1e-15")
    list(
      eta_clamp = eta_clamp,
      mu_sql = clamp("1.0 - EXP(-EXP(__eta))", "1e-15", "1.0 - 1e-15"),
      w_irls_sql = max2(paste0("__w * (", dmu_sql, ") * (", dmu_sql, ") / ", denom), "1e-30"),
      s_sql = paste0("(__w * (", dmu_sql, ") * (__y - __mu) / ", denom, ")"),
      dev_sql = binom_dev_sql
    )
  } else {
    list(
      eta_clamp = eta_clamp,
      mu_sql = "__eta",
      w_irls_sql = "__w",
      s_sql = "(__w * (__y - __mu))",
      dev_sql = "SUM(__w * (__y - __mu) * (__y - __mu)) AS dev"
    )
  }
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
  is_binom = family_code %in% c(2L, 4L, 5L)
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

  ctrl = inputs[["control"]]
  score_tol = ctrl[["score_tol"]]
  step_max_halvings = ctrl[["step_max_halvings"]]
  collin_tol = ctrl[["collin_tol"]]
  verbose = isTRUE(inputs[["verbose"]])
  backend = detect_backend(conn)[["name"]]
  log_fn = if (identical(backend, "sqlserver")) "LOG" else "LN"
  exprs = sql_glm_family_exprs(family_code, log_fn, backend)

  build_eta_clamped = function(b) {
    lin_t = sprintf("(%.17e * %s)", b, all_x_sql)
    exprs[["eta_clamp"]](paste0("(__off + ", paste(lin_t, collapse = " + "), ")"))
  }

  grad_terms = vapply(seq_len(p), function(i) sprintf("SUM(%s * __s) AS g_%d", all_x_sql[i], i), character(1))
  info_terms = character()
  for (i in seq_len(p)) {
    for (j in seq_len(i)) {
      info_terms = c(info_terms, sprintf("SUM(__wi * %s * %s) AS h_%d_%d", all_x_sql[i], all_x_sql[j], i, j))
    }
  }
  build_step_sql = function(b) {
    paste0(
      base_cte, ",\nwork_eta AS (\n  SELECT ", x_sel_prefix,
      "__y, __w, ", build_eta_clamped(b), " AS __eta FROM base\n),\n",
      "work0 AS (\n  SELECT *, ", exprs[["mu_sql"]], " AS __mu FROM work_eta\n),\n",
      "work AS (\n  SELECT *, ", exprs[["w_irls_sql"]], " AS __wi, ", exprs[["s_sql"]], " AS __s FROM work0\n)\n",
      "SELECT ", exprs[["dev_sql"]], ", ", paste(c(grad_terms, info_terms), collapse = ", "), " FROM work"
    )
  }

  if (isTRUE(inputs[["sql_only"]])) {
    return(build_step_sql(rep(0.0, p)))
  }
  if (isTRUE(inputs[["data_only"]])) {
    stop("[dbglm] data_only = TRUE is not supported with strategy = 'moments'.", call. = FALSE)
  }

  want_lgamma = (family_code == 1L && backend %in% c("duckdb", "postgres", "spark", "bigquery"))
  build_init_sql = function(include_lgamma) {
    init_extra = if (family_code == 1L) {
      paste0(
        sprintf(", SUM(__w * CASE WHEN __y > 0 THEN __y * %s(__y) ELSE 0.0 END) AS sum_wylny", log_fn),
        if (include_lgamma) ", SUM(__w * LGAMMA(__y + 1.0)) AS sum_wlgamma" else ""
      )
    } else if (is_binom) {
      sprintf(
        ", SUM(__w * CASE WHEN __y > 0.0 AND __y < 1.0 THEN (__y * %1$s(__y) + (1.0 - __y) * %1$s(1.0 - __y)) ELSE 0.0 END) AS sum_binom_sat",
        log_fn
      )
    } else {
      sprintf(", SUM(__w * __y * __y) AS sum_wy2, SUM(%s(__w)) AS sum_log_w", log_fn)
    }
    paste0(
      base_cte, "\nSELECT ", sql_count(conn, "n_total"),
      ", SUM(__w) AS sum_w, SUM(__w * __y) AS sum_wy, MIN(__y) AS y_min, MAX(__y) AS y_max",
      init_extra, " FROM base"
    )
  }
  init_df = tryCatch(dbGetQuery(conn, build_init_sql(want_lgamma)), error = function(e) NULL)
  if (is.null(init_df)) {
    init_df = dbGetQuery(conn, build_init_sql(FALSE))
  }

  n_total = as.numeric(init_df[["n_total"]])
  if (!is.finite(n_total) || n_total < 1) {
    stop("[dbglm] No observations in estimation sample.", call. = FALSE)
  }
  y_min_all = as.numeric(init_df[["y_min"]])
  y_max_all = as.numeric(init_df[["y_max"]])
  if (family_code == 1L && (!is.finite(y_min_all) || y_min_all < 0)) {
    stop("[dbglm] Poisson outcome must be finite and non-negative (y >= 0).", call. = FALSE)
  }
  if (is_binom && (!is.finite(y_min_all) || !is.finite(y_max_all) || y_min_all < 0 || y_max_all > 1)) {
    stop("[dbglm] Binomial outcome must be finite and lie in [0, 1].", call. = FALSE)
  }

  sum_w = as.numeric(init_df[["sum_w"]])
  sum_wy = as.numeric(init_df[["sum_wy"]])
  sum_log_w = if (family_code == 3L) as.numeric(init_df[["sum_log_w"]]) else 0.0
  binom_sat = if (is_binom && "sum_binom_sat" %in% names(init_df)) as.numeric(init_df[["sum_binom_sat"]]) else 0.0
  y_mean = sum_wy / max(sum_w, 1e-30)

  null_dev_sql = if (!is.null(offset) || !intercept) {
    NA_real_
  } else if (is_binom) {
    p0 = min(max(y_mean, 1e-15), 1 - 1e-15)
    2.0 * (binom_sat - (sum_wy * log(p0) + (sum_w - sum_wy) * log(1 - p0)))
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

  eval_step = function(b) {
    q = build_step_sql(b)
    df = dbGetQuery(conn, q)
    g_v = vapply(seq_len(p), function(i) as.numeric(df[[sprintf("g_%d", i)]]), numeric(1))
    H_m = matrix(0.0, p, p, dimnames = list(all_x_names, all_x_names))
    for (i in seq_len(p)) {
      for (j in seq_len(i)) {
        val = as.numeric(df[[sprintf("h_%d_%d", i, j)]])
        H_m[i, j] = val
        H_m[j, i] = val
      }
    }
    list(dev = as.numeric(df[["dev"]]), g = g_v, H = H_m, sql = q)
  }

  eval_dev_only = function(b) {
    q = paste0(
      base_cte, ",\nwork_eta AS (\n  SELECT __y, __w, ", build_eta_clamped(b), " AS __eta FROM base\n),\n",
      "work0 AS (\n  SELECT *, ", exprs[["mu_sql"]], " AS __mu FROM work_eta\n)\n",
      "SELECT ", exprs[["dev_sql"]], " FROM work0"
    )
    as.numeric(dbGetQuery(conn, q)[["dev"]])
  }

  # 1-scan-per-IRLS-step loop: evaluate (dev, g, H) at current beta once, then
  # step to beta_try and evaluate (dev, g, H) at beta_try directly (only running
  # extra dev-only scans if step-halving is triggered).
  cur = eval_step(beta)
  converged = FALSE
  XtWX_inv = diag(p)
  kept_names = all_x_names
  dropped_names = character(0)
  last_sql = cur[["sql"]]
  it = 0L

  for (iter in seq_len(max_iter)) {
    it = iter
    dev_cur = cur[["dev"]]
    g_vec = cur[["g"]]
    H_mat = cur[["H"]]

    collin = detect_collinearity(H_mat, matrix(g_vec, ncol = 1L), tol = collin_tol, verbose = verbose)
    kept_names = collin[["keep_names"]]
    dropped_names = collin[["drop_names"]]
    sol = solve_with_fallback(collin[["XtX"]], collin[["Xty"]])
    XtWX_inv = sol[["XtX_inv"]]
    delta = rep(0.0, p)
    names(delta) = all_x_names
    delta[kept_names] = as.numeric(sol[["betahat"]])

    max_score = if (length(kept_names)) max(abs(g_vec[match(kept_names, all_x_names)])) else 0.0
    step_scale = 1.0
    beta_try = beta + delta
    hv = 0L

    if (family_code == 3L) {
      dev_next = max(0.0, dev_cur - sum(g_vec * delta))
      beta = beta_try
      cur[["dev"]] = dev_next
      converged = TRUE
      break
    }

    nxt = eval_step(beta_try)
    dev_next = nxt[["dev"]]
    if (step_max_halvings > 0L && (!is.finite(dev_next) || dev_next > dev_cur + 1e-6 * (1.0 + abs(dev_cur)))) {
      while ((!is.finite(dev_next) || dev_next > dev_cur + 1e-6 * (1.0 + abs(dev_cur))) && hv < step_max_halvings) {
        hv = hv + 1L
        step_scale = 0.5^hv
        beta_try = beta + step_scale * delta
        dev_next = eval_dev_only(beta_try)
      }
      nxt = eval_step(beta_try)
      dev_next = nxt[["dev"]]
    }

    rel_change = abs(dev_next - dev_cur) / (0.1 + abs(dev_next))
    max_step = max(abs(step_scale * delta) / (1.0 + abs(beta)))
    beta = beta_try
    cur = nxt
    last_sql = cur[["sql"]]

    if (verbose) {
      message(sprintf("[dbglm] iter %d: dev = %.6f, rel_change = %.3e, step = %.3g", it, dev_next, rel_change, step_scale))
    }
    if ((step_max_halvings == 0L || hv < step_max_halvings) &&
        ((rel_change < tol && max_step < sqrt(tol)) ||
         (length(kept_names) > 0L && max_score <= score_tol && max_step < sqrt(tol)))) {
      # Refresh XtWX_inv at converged beta from cur[["H"]] (already evaluated, 0 extra scans)
      collin_f = detect_collinearity(cur[["H"]], matrix(cur[["g"]], ncol = 1L), tol = collin_tol, verbose = FALSE)
      sol_f = solve_with_fallback(collin_f[["XtX"]], collin_f[["Xty"]])
      if (!identical(collin_f[["keep_names"]], kept_names)) {
        delta_f = rep(0.0, p)
        names(delta_f) = all_x_names
        delta_f[collin_f[["keep_names"]]] = as.numeric(sol_f[["betahat"]])
        beta = beta + delta_f
      }
      kept_names = collin_f[["keep_names"]]
      dropped_names = collin_f[["drop_names"]]
      XtWX_inv = sol_f[["XtX_inv"]]
      converged = TRUE
      break
    }
  }

  if (!converged) {
    warning(sprintf("[dbglm] IRLS algorithm did not converge within %d iterations.", it), call. = FALSE)
  }

  dev_old = cur[["dev"]]
  betahat = matrix(beta[kept_names], ncol = 1L, dimnames = list(kept_names, "estimate"))
  p_kept = length(kept_names)
  df_res = max(n_total - p_kept, 1)

  # Compute HC1 or Cluster score meat in 1 SQL pass reusing exprs + compute_score_meat()
  meat_mat = NULL
  n_clusters = 0L
  if (p_kept > 0L && vcov_type_req %in% c("hc1", "cluster")) {
    kept_pos = match(kept_names, all_x_names)
    kept_x_sql = all_x_sql[kept_pos]
    cl_sel = if (!is.null(cluster_var)) ", __cl" else ""
    work_cte = paste0(
      base_cte, ",\nwork_eta AS (\n  SELECT ", x_sel_prefix,
      "__y, __w", cl_sel, ", ", build_eta_clamped(beta), " AS __eta FROM base\n),\n",
      "work0 AS (\n  SELECT *, ", exprs[["mu_sql"]], " AS __mu FROM work_eta\n),\n",
      "work AS (\n  SELECT *, ", exprs[["s_sql"]], " AS __s FROM work0\n)"
    )
    score_frame = list(cte_sql = work_cte, cte_name = "work", weights_expr = NULL)
    meat_inputs = new.env(parent = emptyenv())
    meat_inputs[["conn"]] = conn
    meat_inputs[["vcov_type_req"]] = vcov_type_req
    meat_inputs[["cluster_var"]] = "__cl"
    has_int_kept = "(Intercept)" %in% kept_names
    slope_names = setdiff(kept_names, "(Intercept)")
    slope_sql = kept_x_sql[match(slope_names, kept_names)]
    meat_mat = compute_score_meat(
      inputs = meat_inputs,
      frame = score_frame,
      resid_sql = c(glm = "__s"),
      score_sql = slope_sql,
      score_names = slope_names,
      score_intercept = has_int_kept
    )[[1L]]
    if (identical(vcov_type_req, "cluster")) {
      n_clusters = as.integer(attr(meat_mat, "n_clusters"))
    }
    meat_mat = meat_mat[kept_names, kept_names, drop = FALSE]
    if (identical(vcov_type_req, "cluster")) {
      attr(meat_mat, "n_clusters") = n_clusters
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
  attr(vcov_mat, "deviance") = dev_old
  attr(vcov_mat, "null.deviance") = null_dev_sql
  coeftable = gen_coeftable_glm(betahat, vcov_mat, df_res, family_code)

  pois_loglik = NA_real_
  if (family_code == 1L && "sum_wlgamma" %in% names(init_df)) {
    sat_ll = as.numeric(init_df[["sum_wylny"]]) - sum_wy - as.numeric(init_df[["sum_wlgamma"]])
    if (is.finite(sat_ll)) pois_loglik = sat_ll - 0.5 * dev_old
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
    factor_levels = inputs[["factor_levels"]],
    deviance = dev_old,
    null.deviance = null_dev_sql,
    loglik = if (is_binom) {
      binom_sat - 0.5 * dev_old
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
