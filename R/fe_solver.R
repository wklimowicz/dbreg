# Fixed effects from sufficient statistics: a direct solver for the "demean"
# strategy when the fixed effects can't be swept out analytically (two FE
# that are unbalanced or weighted, or three or more FE). It replaces the
# alternating projections (AP) of dbreg_alternating_projections(), which need
# one pass over the rows per cycle and many cycles when the FE are poorly
# connected (e.g. workers who rarely change firms).
#
# Model: z = F a + e for every column z of Z = [y, X], weights w, with F the
# dummies of the FE. The FE values a solve the normal equations K a = F'Wz,
# K = F'WF. Order the FE so that FE 1 has the most levels and write
#
#   K = | D1   N1 |      D1 = diag(n_i)   weights per level of FE 1
#       | N1'  A  |      N1               crosstab of FE 1 with the others
#                        A  = diag(d) + crosstabs among the other FE
#
# FE 1 is eliminated exactly (its block is diagonal):
#
#   S a2 = r,  S = A - N1' D1^-1 N1,  r = B - N1' D1^-1 s
#   a1 = D1^-1 (s - N1 a2)
#
# with s and B the sums of w z within the levels of FE 1 and of the others.
# Only the reduced system, over the levels of the other FE, is solved in R.
# The sums of FE 1 (one row per level, often millions) usually stay in the
# database. When the pair count and upload size are bounded on a SQL
# warehouse, both back-substitutions can use the sparse blocks already in R.
#
# S is sparse, symmetric and positive semi-definite. It is singular: in each
# connected component, a constant can move between FE 1 and any other FE.
# One level of each other FE per component is set to 0 (a reference), which
# leaves S nonsingular unless the FE are nested or assigned round robin. Any
# solution gives the same demeaned values, so that remaining redundancy needs
# no treatment: conjugate gradients stay in the range of S on such a
# (consistent) system.
#
# S is applied without being formed: one product with N1 and one with its
# transpose per iteration. Forming it costs about sum_i k_i^2 operations (k_i
# the levels row i of N1 touches) and makes each later product cheaper when
# many rows of N1 meet the same pairs of levels (workers and firms), but far
# dearer when they meet many different ones (products sold in most stores:
# N1' D1^-1 N1 is then nearly dense). Which is cheaper depends on the number
# of iterations, unknown in advance, so the choice is that of the rent-or-buy
# problem: S is formed once the time spent without it reaches the cost of
# forming it, which costs at most twice the better choice in hindsight. Time
# is counted in operations, with those of forming S (a sparse product
# through Matrix, with its allocations) weighted 20 times those of a product
# without S: measured on several shapes of N1, an operation of forming S
# took 9 to 36 times as long.
# The iterations go on unchanged after the switch (the operator is the
# same). The preconditioner is the diagonal of S (Jacobi); a sparse Cholesky
# factor of S plus a small ridge is the last resort before falling back to
# AP, since it needs S formed and can fill in.
#
# The SQL frame computes E = Z - F a row by row. A warehouse GLM can
# sometimes recover E'WE directly (fe_projected_moments()) and skip the
# row pass until inference. The moments E'WE are exact up to second
# order in the error of a (E'WE = Z'MZ + d'Kd, d the error of a, because
# F'WE* = 0 at the exact solution), so the accuracy of the solve barely
# matters for the coefficients, and the rows carry the demeaned values for
# the score pass of robust and clustered standard errors.

#' Demeaned estimation frame from a direct FE solve
#'
#' As in [build_demean_frame()], the `demeaned` CTE supplies FE and
#' cluster identifiers, `dbreg_fes_w` and `<var>_tilde` columns.
#'
#' Each row carries an integer index per FE (`dbreg_fes_i1`, ...).
#' A lookup maps the original levels to these indices. Consecutive
#' integer levels can supply their own indices on SQL warehouses.
#'
#' @inheritParams build_demean_frame
#' @param max_collect Largest number of crosstab rows to read into R (the
#'   `dbreg.fe_max_crosstab` option, on backends other than DuckDB); above
#'   it the solve is not attempted (`dbreg_fe_unsolved`, so `"auto"` falls
#'   back to alternating projections).
#' @param base Optional table or subquery of working rows with the columns
#'   of [fe_solver_base_select()]. The caller supplies the matching level
#'   index in `inputs[["fe_index"]]` and may supply the working means in
#'   `inputs[["fe_means"]]` for this pass. Without a base or index,
#'   both are built here from `from_statement`.
#' @return The frame (see `R/frames.R`), whose `cleanup(keep)` drops the
#'   temporary tables it created but `keep`, and `fe_values`: `mu` (the means
#'   Z was centered at) and, for each FE in the order of `fe`, the `tables`
#'   holding its solved values and the `offsets` added to its level number
#'   to give `dbreg_idx`. The columns `dbreg_g0`, `dbreg_g1`, ... correspond
#'   to Z, starting with y. `value_tables` lists the physical tables once
#'   each. When the values are passed in SQL, `inline_values` holds a
#'   matrix per effect and `value_tables` is empty.
#' @keywords internal
build_fe_solver_frame = function(inputs, x_sql, x_names, tag = "dbreg", max_collect = Inf, base = NULL) {
  env2env(
    inputs,
    environment(),
    c("conn", "fe", "yvar", "weights", "cluster_var", "verbose", "from_statement")
  )
  backend = detect_backend(conn)
  vars = c(yvar, x_names)
  nv = length(vars)
  j = seq_len(nv) - 1L # columns of Z: 0 is y
  ic = sprintf("dbreg_fes_i%d", seq_along(fe)) # level numbers of the rows

  seed = paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", sprintf("%06d", sample.int(1e6, 1)))
  created = new.env() # temp tables, shared by tmp() and cleanup()
  created[["tables"]] = character(0)
  tmp = function(stem) {
    nm = dialect_temp_name(backend, paste0("dbreg_fes_", stem, "_", seed))
    created[["tables"]] = c(nm, created[["tables"]]) # dropped in reverse order of creation
    nm
  }
  cleanup = function(keep = character(0)) {
    for (tb in setdiff(created[["tables"]], keep)) dialect_drop_table(backend, conn, tb)
    created[["tables"]] = intersect(created[["tables"]], keep)
  }
  ok = FALSE
  on.exit(if (!ok) cleanup(), add = TRUE)
  q = function(sql) dbGetQuery(conn, sql)

  # The levels of each FE and the rows (identifiers, Z as double, weights and
  # level numbers), once
  index = inputs[["fe_index"]]
  if (!is.null(base) && is.null(index)) {
    stop("build_fe_solver_frame(): `base` needs inputs[[\"fe_index\"]].", call. = FALSE)
  }
  if (is.null(base)) {
    index = fe_build_index(conn, fe, from_statement, function(sql) {
      tb = tmp(paste0("key", length(created[["tables"]]) + 1L))
      dialect_create_temp_table(backend, conn, tb, sql)
      tb
    })
    base = tmp("base")
    key = sprintf("dbreg_k%d", seq_along(fe))
    dialect_create_temp_table(backend, conn, base, paste0(
      "SELECT ", paste(fe_solver_base_select(inputs, x_sql, sprintf("%s.dbreg_idx", key)), collapse = ", "),
      " FROM (SELECT * ", from_statement, ") t ",
      paste(sprintf("LEFT JOIN %s %s ON t.%s = %s.dbreg_key", index[["tables"]], key, fe, key), collapse = " ")
    ))
  }
  G = index[["G"]]
  zc = sprintf("dbreg_fes_z%d", j)

  inline_values = correction = bound = NULL
  # Center Z at its weighted means, so that large constant offsets don't swamp
  # the residual scale of the solve (FE absorb constants: E is unchanged)
  mu = inputs[["fe_means"]]
  if (is.null(mu)) {
    mu = as.numeric(q(paste0(
      "SELECT ", paste(sprintf("SUM(dbreg_fes_w * %s) / SUM(dbreg_fes_w) AS m%d", zc, j), collapse = ", "),
      " FROM ", base, " WHERE dbreg_fes_w > 0"
    ))[1, ])
  }
  zcm = sprintf("(%s - %.17g)", zc, mu)

  # One FE (GLMs): its values are the weighted means of Z by level, a1 = D1^-1 s
  if (length(fe) == 1L) {
    tables = tmp("v1")
    offsets = 0
    dialect_create_temp_table(backend, conn, tables, paste0(
      "SELECT ", ic[1], " AS dbreg_idx, ", paste(sprintf("SUM(dbreg_fes_w * %s) / SUM(dbreg_fes_w) AS dbreg_g%d", zcm, j), collapse = ", "),
      " FROM ", base, " WHERE dbreg_fes_w > 0 GROUP BY ", ic[1]
    ))
    if (verbose) {
      message(sprintf("[%s] Direct FE solver: %s (%s levels), by its means", tag, fe[1], prettyNum(G[1], big.mark = ",")))
    }
  } else {
    # Weights and sums of Z per level of each FE (levels with positive weight)
    sums = paste(sprintf("SUM(dbreg_fes_w * %s) AS s%d", zcm, j), collapse = ", ")
    level_sql = function(k) {
      paste0(
        "SELECT ", ic[k], " AS idx, SUM(dbreg_fes_w) AS n, COUNT(*) AS cnt, ", sums,
        " FROM ", base, " WHERE dbreg_fes_w > 0 GROUP BY ", ic[k]
      )
    }
    # Eliminate the largest FE. Offsets index the remaining levels.
    big = which.max(G)
    others = setdiff(seq_along(fe), big)
    offset = c(0, cumsum(G[others]))[seq_along(others)]
    gidx = function(o, alias) sprintf("(%s.%s + %.0f)", alias, ic[others[o]], offset[o])
    num = function(df) as.data.frame(lapply(df, as.numeric)) # (BIGINT may come back as integer64)
    # The crosstabs read into R, capped at max_collect rows. Each level of FE 1
    # meets at least one level of each other FE: a bound before any crosstab.
    collect_cap = function(n) {
      if (n > max_collect) {
        fe_unsolved(sprintf(
          "the FE crosstabs have at least %s rows to read into R, above dbreg.fe_max_crosstab = %s; raise it with options(dbreg.fe_max_crosstab = ...)%s",
          format(n, big.mark = ",", scientific = FALSE), format(max_collect, big.mark = ",", scientific = FALSE),
          # (GLMs have no Mundlak strategy)
          if (is.null(inputs[["family"]])) ", or consider strategy = \"mundlak\"" else ""
        ))
      }
    }
    collect_cap(G[big] * length(others))
    packed = dialect_batch_fe(conn, length(fe)) &&
      fe_can_batch_pairs(G, max_collect) && fe_can_pack(G, nv)
    if (packed) {
      block = NULL
      if (!is.null(inputs[["fe_groups"]])) {
        block = fe_group_blocks(conn, base, inputs[["fe_groups"]], sums, j, collect_cap)
        if (is.null(block)) inputs[["fe_groups"]] = NULL
      }
      if (is.null(block)) {
        block = fe_read_blocks(conn, base, ic, G, big, others, offset, sums, j, collect_cap)
      }
      N1 = block[["N1"]]
      s1 = block[["s"]]
      n1 = block[["n1"]]
      d = block[["d"]]
      m = length(d)
      cnt = block[["cnt"]]
      B = block[["B"]]
      O = block[["O"]]
      block = NULL
      P = as.matrix(Matrix::crossprod(N1, s1 / n1))
    } else {
      lv = tmp(sprintf("lev%d", big))
      dialect_create_temp_table(backend, conn, lv, level_sql(big))
      # Columns `cols` of the level summaries of FE k, one row per level (0 for
      # levels without weight, which have no row). The largest FE's are read
      # from its temp table, and only its weights (often millions of levels);
      # the others' are aggregated directly
      per_level = function(k, cols) {
        sql = if (k == big) {
          paste0("SELECT idx, ", paste(cols, collapse = ", "), " FROM ", lv)
        } else {
          level_sql(k)
        }
        x = num(q(sql))
        out = matrix(0, G[k], length(cols), dimnames = list(NULL, cols))
        out[x[["idx"]], ] = as.matrix(x[cols])
        out
      }
      oth = lapply(others, per_level, cols = c("n", "cnt", paste0("s", j)))
      d = as.numeric(unlist(lapply(oth, function(x) x[, "n"])))
      m = length(d)
      # (levels without weight have empty rows in N1, which the 1 leaves empty)
      n1 = per_level(big, "n")[, 1]
      n1[n1 == 0] = 1
      cnt = as.numeric(unlist(lapply(oth, function(x) x[, "cnt"])))
      B = do.call(rbind, lapply(oth, function(x) x[, paste0("s", j), drop = FALSE]))

      # Crosstab of FE 1 with the others (kept, for a1), read as a sparse N1
      # (one SELECT per other FE, each reading base once: MySQL
      # can't read a temp table twice in one query, see dialect_create_temp_union())
      ct = tmp("ct")
      dialect_create_temp_union(backend, conn, ct, vapply(seq_along(others), function(o) paste0(
        "SELECT b.", ic[big], " AS bi, ", gidx(o, "b"), " AS idx, SUM(b.dbreg_fes_w) AS n FROM ", base, " b ",
        "WHERE b.dbreg_fes_w > 0 GROUP BY b.", ic[big], ", b.", ic[others[o]]
      ), character(1)))
      n_collect = 0
      if (is.finite(max_collect)) {
        n_collect = as.numeric(q(paste0("SELECT COUNT(*) AS n FROM ", ct))[["n"]])
        collect_cap(n_collect)
      }
      N1 = fe_sparse_cross(q(paste0("SELECT bi, idx, n FROM ", ct)), G[big], m)

      # Crosstabs among the other FE
      O = Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(m, m))
      pairs = if (length(others) > 1) utils::combn(length(others), 2, simplify = FALSE) else list()
      for (pr in pairs) {
        a = pr[1]
        b = pr[2]
        pair_sql = paste0(
          "SELECT ", gidx(a, "r"), " AS i, ", gidx(b, "r"), " AS j, SUM(r.dbreg_fes_w) AS n FROM ", base, " r ",
          "WHERE r.dbreg_fes_w > 0 GROUP BY r.", ic[others[a]], ", r.", ic[others[b]]
        )
        # (counted first only when the product of the level counts, a bound on its
        # rows, could exceed the cap; the rows read are what count against it)
        if (is.finite(max_collect) && n_collect + G[others[a]] * G[others[b]] > max_collect) {
          collect_cap(n_collect + as.numeric(q(paste0("SELECT COUNT(*) AS n FROM (", pair_sql, ") t"))[["n"]]))
        }
        x = num(q(pair_sql))
        n_collect = n_collect + nrow(x)
        O = O + Matrix::sparseMatrix(i = x[["i"]], j = x[["j"]], x = x[["n"]], dims = c(m, m))
      }

      # N1' D1^-1 s, in the database (0 for levels not in ct, without weight)
      pq = num(q(paste0(
        "SELECT c.idx, ", paste(sprintf("SUM(c.n * l.s%d / l.n) AS p%d", j, j), collapse = ", "),
        " FROM ", ct, " c JOIN ", lv, " l ON c.bi = l.idx GROUP BY c.idx"
      )))
      P = matrix(0, m, nv)
      P[pq[["idx"]], ] = as.matrix(pq[paste0("p", j)])
      pq = NULL
    }

    # The reduced system S = diag(d) + O + O' - N1' D1^-1 N1 and its solve.
    #
    # References: in each connected component of the FE graph, one level of
    # each other FE is set to 0, which removes the null space a constant
    # moving between FE gives (it would grow without bound in the iterations).
    # The components depend only on which levels meet, so repeated solves on
    # the same rows (the iterations of a GLM, R/glm.R) reuse them while the
    # sparsity pattern is the same.
    pattern = list(dim(N1), N1@p, N1@i, O@p, O@i)
    cache = inputs[["fe_components_cache"]]
    comp = if (identical(cache[["pattern"]], pattern)) cache[["comp"]] else fe_components(N1, O, m)
    inputs[["fe_components_cache"]] = list(pattern = pattern, comp = comp)
    ref = !duplicated(paste(comp, rep(seq_along(others), G[others])))
    # Levels that FE 1 absorbs entirely (a FE nested in it): S_ll = d_l -
    # sum_i N_il^2 / n_i is zero up to rounding, and so is their row of S (S is
    # positive semi-definite); their value is arbitrary: 0, like a reference.
    # The bound is that of the rounding of the sums: d_l and N_il are sums of
    # cnt_l weights (SQL), and sum_i N_il^2 / n_i has k_l terms each at most
    # N_il, so the computed S_ll is within about (cnt_l + k_l) eps d_l of the
    # exact one. Below that, a level can't be told apart from an absorbed one
    # in double precision. (Levels without weight: d_l = 0, also 0.)
    diagS = d - as.numeric(Matrix::crossprod(N1^2, 1 / n1))
    absorbed = diagS <= (cnt + diff(N1@p)) * .Machine[["double.eps"]] * d
    r = B - P
    # Residuals are measured against the size of B and P, before they cancel:
    # for a column constant within FE 1 (absorbed by it), r is rounding noise,
    # and solved as soon as the residual is at that rounding
    scale = pmax(sqrt(colSums(B^2)) + sqrt(colSums(P^2)), .Machine[["double.xmin"]])
    sol = fe_solve_reduced(N1, n1, O, d, diagS, which(!ref & !absorbed), r, scale)
    # The residual of the full system (references and absorbed levels
    # included): a check of the references and of the absorbed levels too
    error = fe_apply_s(N1, n1, O, d, sol[["x"]]) - r
    sol[["residual"]] = max(sqrt(colSums(error^2)) / scale)
    if (!packed) N1 = NULL
    O = NULL
    if (verbose) {
      message(sprintf(
        "[%s] Direct FE solver: %s (%s levels) eliminated, %s levels solved by %s, %d iterations, relative residual %.1e",
        tag, fe[big], prettyNum(G[big], big.mark = ","), prettyNum(m, big.mark = ","), sol[["method"]],
        sol[["iterations"]], sol[["residual"]]
      ))
    }
    if (!(sol[["residual"]] <= getOption("dbreg.fe_max_residual", 1e-6))) {
      fe_unsolved(sprintf("the reduced FE system was not solved (relative residual %.1e)", sol[["residual"]]))
    }

    if (packed && !is.null(inputs[["fe_means"]])) {
      # Eliminate FE 1 in the cross-product as in the solve. Subtract
      # the residual term to allow for an approximate reduced solve.
      x = sol[["x"]]
      correction = crossprod(s1, s1 / n1) + crossprod(r, x) - crossprod(x, error)
      bound = crossprod(abs(s1), abs(s1) / n1) + crossprod(abs(B) + abs(P), abs(x)) +
        crossprod(abs(x), abs(error))
    }
    values = sol[["x"]]
    if (packed) {
      # The same back-substitution using the sparse crosstab already in R.
      a1 = (s1 - as.matrix(N1 %*% values)) / n1
      N1 = NULL
      values = rbind(values, a1)
    }
    offsets = numeric(length(fe))
    if (isTRUE(inputs[["inline_fe"]])) {
      start = numeric(length(fe))
      start[c(big, others)] = c(m, offset)
      inline_values = lapply(seq_along(fe), function(k) values[start[k] + seq_len(G[k]), , drop = FALSE])
      tables = vapply(inline_values, dialect_fe_values, character(1))
    } else {
      gt = tmp("g")
      data = stats::setNames(data.frame(seq_len(nrow(values)), values), c("dbreg_idx", sprintf("dbreg_g%d", j)))
      dialect_write_temp_table(backend, conn, gt, data)
      if (!fe_values_stored(conn, gt, nrow(values))) {
        fe_unsolved("the database did not store the solved FE values as sent (a driver that miswrites rows)")
      }
      if (packed) {
        offsets[c(big, others)] = c(m, offset)
        tables = rep(gt, length(fe))
      }
    }
    if (!packed) {
      vals = tmp(sprintf("v%d", big))
      dialect_create_temp_table(backend, conn, vals, paste0(
        "SELECT l.idx AS dbreg_idx, ",
        paste(sprintf("(l.s%d - COALESCE(t.c%d, 0)) / l.n AS dbreg_g%d", j, j, j), collapse = ", "),
        " FROM ", lv, " l LEFT JOIN (SELECT c.bi, ", paste(sprintf("SUM(c.n * g.dbreg_g%d) AS c%d", j, j), collapse = ", "),
        " FROM ", ct, " c JOIN ", gt, " g ON c.idx = g.dbreg_idx GROUP BY c.bi) t ON l.idx = t.bi"
      ))

      # (the level sums and the crosstab are read no more: dropped now rather
      # than with the frame, as the crosstab has about as many rows as the data)
      intermediates = c(ct, lv)
      for (tb in intermediates) dialect_drop_table(backend, conn, tb)
      created[["tables"]] = setdiff(created[["tables"]], intermediates)

      # The tables of the FE values, in the order of `fe`, read at dbreg_idx = level
      # number + offset. The other FE are read from gt, indexed over all of them;
      # where a query can't read a temp table twice, a table per FE when there are
      # several.
      tables = character(length(fe))
      tables[big] = vals
      for (o in seq_along(others)) {
        if (length(others) == 1L || dialect_reopens_temp_table(backend)) {
          tables[others[o]] = gt
          offsets[others[o]] = offset[o]
        } else {
          tables[others[o]] = tmp(sprintf("v%d", others[o]))
          dialect_create_temp_table(backend, conn, tables[others[o]], paste0(
            "SELECT dbreg_idx - ", sprintf("%.0f", offset[o]), " AS dbreg_idx, ", paste(sprintf("dbreg_g%d", j), collapse = ", "), " FROM ", gt,
            " WHERE dbreg_idx > ", sprintf("%.0f", offset[o]), " AND dbreg_idx <= ", sprintf("%.0f", offset[o] + G[others[o]])
          ))
        }
      }
    }
  }

  # The demeaned rows: Z less the FE values of each row (levels without
  # weight have no value: 0, as in fixest)
  alias = sprintf("f%d", seq_along(fe))
  tilde = sprintf(
    "(b.%s - %.17g - %s) AS %s_tilde",
    zc, mu, vapply(j, function(jj) paste(sprintf("COALESCE(%s.dbreg_g%d, 0)", alias, jj), collapse = " - "), character(1)), vars
  )
  joins = sprintf("LEFT JOIN %s %s ON %s = %s.dbreg_idx", tables, alias, fe_level_idx(paste0("b.", ic), offsets), alias)
  id_cols = unique(c(fe, cluster_var))
  id_cols = id_cols[!is.na(id_cols) & id_cols != ""]
  ok = TRUE
  list(
    cte_sql = paste0(
      "WITH demeaned AS (\n  SELECT ", paste(c(sprintf("b.%s", id_cols), "b.dbreg_fes_w", tilde), collapse = ",\n    "),
      "\n  FROM ", base, " b\n  ", paste(joins, collapse = "\n  "), "\n)"
    ),
    cte_name = "demeaned",
    cols = stats::setNames(paste0(vars, "_tilde"), vars),
    weights_expr = "dbreg_fes_w",
    intercept = FALSE,
    cast = TRUE,
    # (the levels of each FE: those of its level table, without missing values)
    prefix_terms = c(
      dialect_count(conn, alias = "n_total"),
      sprintf("%.0f AS n_fe%d", G, seq_along(fe))
    ),
    inline_demean = TRUE,
    ap_tol = 0, # (no AP: only rounding noise left, see absorbed_regressors())
    cleanup = cleanup,
    correction = correction, bound = bound,
    fe_values = list(mu = mu, tables = tables, offsets = offsets, inline_values = inline_values,
                     value_tables = if (is.null(inline_values)) unique(tables) else character())
  )
}

# SQL of the level number plus an offset (0: none)
fe_level_idx = function(idx_sql, offsets) {
  ifelse(offsets == 0, idx_sql, sprintf("(%s + %.0f)", idx_sql, offsets))
}

#' Levels of a fixed effect
#'
#' `fe_key_sql()` numbers the levels of `fe` among the rows of
#' `from_statement`, in the order of their values: one row per level,
#' `dbreg_key` (the value) and `dbreg_idx` (1, 2, ...). `fe_index()` reads the
#' number of levels of such tables, and stops with `dbreg_fe_unsolved` if a
#' level is missing (`drop_missings = FALSE`).
#'
#' @param fe FE column.
#' @param from_statement FROM clause of the rows.
#' @keywords internal
fe_key_sql = function(fe, from_statement) {
  paste0(
    "SELECT ", fe, " AS dbreg_key, ROW_NUMBER() OVER (ORDER BY ", fe, ") AS dbreg_idx FROM (SELECT ", fe, " ",
    from_statement, ") t GROUP BY ", fe
  )
}

#' @rdname fe_key_sql
#' @param conn Database connection.
#' @param tables Tables of `fe_key_sql()`, one per FE.
#' @return `fe_index()`: list(tables, G), G the numbers of levels.
fe_index = function(conn, tables) {
  # (one query, each table read once)
  sizes = dbGetQuery(conn, paste(sprintf(
    "SELECT %d AS k, COUNT(*) AS g, COUNT(*) - COUNT(dbreg_key) AS n_null FROM %s", seq_along(tables), tables
  ), collapse = " UNION ALL "))
  sizes = sizes[order(sizes[["k"]]), ]
  if (any(as.numeric(sizes[["n_null"]]) > 0)) {
    fe_unsolved("missing fixed effect values")
  }
  list(tables = tables, G = as.numeric(sizes[["g"]]))
}

# Each row has one active key and NULLs in the other columns. Count all
# dimensions in one pass. A missing active key would leave a row uncounted.
fe_shared_index = function(conn, shared) {
  keys = shared[["keys"]]
  counts = sprintf("COUNT(dbreg_k%d) AS g%d", seq_along(keys), seq_along(keys))
  sizes = db_query(conn, paste(
    "SELECT COUNT(*) AS n,", paste(counts, collapse = ", "), "FROM", shared[["table"]]
  ))
  G = as.numeric(sizes[1L, -1L, drop = FALSE])
  if (sum(G) != sizes[["n"]]) fe_unsolved("missing fixed effect values")
  list(tables = keys, G = G, table = shared[["table"]])
}

# Keep the same typed (dbreg_key, dbreg_idx) lookup per effect, even
# when they share a table. Only the table itself needs cleanup.
fe_build_index = function(conn, fe, from_statement, create) {
  if (dialect_batch_fe(conn, length(fe))) {
    shared = dialect_fe_keys(fe, from_statement, create)
    return(fe_shared_index(conn, shared))
  }
  tables = vapply(seq_along(fe), function(k) create(fe_key_sql(fe[k], from_statement)), character(1))
  fe_index(conn, tables)
}

#' Columns of the rows of a direct FE solve
#'
#' The FE and cluster identifiers, Z (the outcome and regressors) as double
#' (`dbreg_fes_z0` for y, then one per regressor), the weights (`dbreg_fes_w`)
#' and the level numbers of the FE (`dbreg_fes_i1`, ...).
#'
#' @param inputs Inputs environment.
#' @param x_sql SQL expressions of the regressors.
#' @param idx_sql SQL of the level number of each FE.
#' @return SELECT list.
#' @keywords internal
fe_solver_base_select = function(inputs, x_sql, idx_sql) {
  env2env(inputs, environment(), c("conn", "fe", "yvar", "weights", "cluster_var"))
  id_cols = unique(c(fe, cluster_var))
  id_cols = id_cols[!is.na(id_cols) & id_cols != ""]
  weights_expr = sql_weight_expr(weights)
  if (is.null(weights_expr)) weights_expr = "1.0"
  # (the outcome and regressors only as doubles: the solve and the demeaned
  # rows read nothing else)
  c(
    id_cols,
    sprintf("%s AS dbreg_fes_z%d", dialect_cast_double(conn, c(yvar, x_sql)), seq_along(c(yvar, x_sql)) - 1L),
    sprintf("%s AS dbreg_fes_w", dialect_cast_double(conn, weights_expr)),
    sprintf("%s AS dbreg_fes_i%d", idx_sql, seq_along(fe))
  )
}

# Whether the uploaded FE values hold dbreg_idx = 1, ..., m once each. Every
# later join is on it, so a driver that stores other rows than the ones sent (the
# Databricks ODBC driver has, in batched inserts, without an error) would
# drop and duplicate observations silently.
fe_values_stored = function(conn, table, m) {
  stored = dbGetQuery(conn, paste0(
    "SELECT ", dialect_count(conn, alias = "n"), ", ", dialect_count(conn, "dbreg_idx", distinct = TRUE, alias = "n_distinct"),
    ", MIN(dbreg_idx) AS lo, MAX(dbreg_idx) AS hi FROM ", table
  ))
  stored = vapply(stored, as.numeric, numeric(1))
  isTRUE(all(stored == c(m, m, 1, m)))
}

# The direct solve can't be used here: build_demean_frame() falls back to AP
fe_unsolved = function(message) {
  stop(structure(class = c("dbreg_fe_unsolved", "error", "condition"), list(message = message, call = NULL)))
}

# Backends the direct solver is tested on (by the test suite or by hand: Spark
# on RISE, 2026-12). An error elsewhere is reported by fe_solver_report().
fe_solver_tested_backends = c("duckdb", "spark")

# Report of a direct solver error on an untested backend, with what an issue
# needs: backend, connection class, versions and the error itself
fe_solver_report = function(conn, backend, e) {
  pkg_version = function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  conn_pkg = attr(class(conn), "package")
  if (is.null(conn_pkg)) conn_pkg = NA_character_
  sprintf(paste0(
    "The direct FE solver failed on the \"%s\" backend, which it is not yet tested on.\n",
    "Please report this at https://github.com/grantmcdermott/dbreg/issues with these details:\n",
    "  backend: %s (connection class %s%s)\n",
    "  dbreg %s, R %s\n",
    "  error: %s"
  ),
    backend, backend, class(conn)[1], if (is.na(conn_pkg)) "" else sprintf(", package %s %s", conn_pkg, pkg_version(conn_pkg)),
    pkg_version("dbreg"), getRversion(), conditionMessage(e)
  )
}

# S x = S applied to x, without forming S (O: the crosstabs among the other
# FE, one triangle)
fe_apply_s = function(N1, n1, O, d, x) {
  as.matrix(d * x + O %*% x + Matrix::crossprod(O, x) - Matrix::crossprod(N1, (N1 %*% x) / n1))
}

#' Solve the reduced FE system
#'
#' Solves `S x = r`, `S = diag(d) + O + O' - N1' D1^-1 N1`, on the levels
#' `keep` (the others are 0), by preconditioned conjugate gradients; see the
#' header of `R/fe_solver.R`.
#'
#' @param N1 Sparse crosstab of the largest FE with the others (G1 x m).
#' @param n1 Weights per level of the largest FE.
#' @param O Sparse crosstabs among the other FE (m x m, one triangle).
#' @param d Weights per level of the other FE.
#' @param diagS Diagonal of `S`.
#' @param keep Levels solved for.
#' @param r Right-hand sides (m x k).
#' @param scale Size of each column of `r` before cancellation: residuals
#'   are relative to it.
#' @param tol Relative residual at which a column is solved.
#' @param maxit Maximum iterations.
#' @return list(x (all levels, 0 outside `keep`), method, iterations)
#' @keywords internal
fe_solve_reduced = function(N1, n1, O, d, diagS, keep, r, scale = sqrt(colSums(r^2)), tol = getOption("dbreg.fe_tol", 1e-12),
                            maxit = getOption("dbreg.fe_max_iter", 5000L)) {
  x = matrix(0, nrow(r), ncol(r))
  if (!length(keep)) {
    return(list(x = x, method = "none", iterations = 0L))
  }
  rk = r[keep, , drop = FALSE]
  N1 = N1[, keep, drop = FALSE]
  O = O[keep, keep, drop = FALSE]
  dk = d[keep]
  # costs of a product without S and of forming S, in operations of the
  # former (an operation of forming S is ~20 times slower; see the header)
  cost_apply = (2 * Matrix::nnzero(N1) + 2 * Matrix::nnzero(O) + length(keep)) * ncol(r)
  cost_form = 20 * sum(as.numeric(Matrix::rowSums(N1 != 0))^2)
  # state shared by form() and apply_s(): S, whether its products are used,
  # whether forming it was tried, and the work spent without it
  st = new.env()
  st[["S"]] = NULL
  st[["use_s"]] = FALSE
  st[["tried"]] = FALSE
  st[["spent"]] = 0
  # keep: S is kept even when its products are dearer (for Cholesky)
  form = function(keep = FALSE) {
    st[["tried"]] = TRUE
    S = tryCatch(
      Matrix::forceSymmetric(Matrix::Diagonal(x = dk) + O + Matrix::t(O) - Matrix::crossprod(N1, N1 / n1), uplo = "U"),
      error = function(e) NULL # (e.g. memory: stay without it)
    )
    # (S denser than its parts, products with S dearer: not used for them)
    st[["use_s"]] = !is.null(S) && Matrix::nnzero(S) * ncol(r) <= cost_apply
    st[["S"]] = if (st[["use_s"]] || keep) S
    !is.null(st[["S"]])
  }
  apply_s = function(v) {
    if (st[["use_s"]]) {
      return(as.matrix(st[["S"]] %*% v))
    }
    st[["spent"]] = st[["spent"]] + cost_apply
    out = fe_apply_s(N1, n1, O, dk, v)
    if (!st[["tried"]] && st[["spent"]] >= cost_form) form()
    out
  }
  dinv = 1 / diagS[keep]
  sol = fe_pcg(apply_s, rk, function(v) v * dinv, tol, maxit, scale)
  sol[["method"]] = "Jacobi CG"
  if (sol[["residual"]] > tol && (!is.null(st[["S"]]) || form(keep = TRUE))) {
    S = st[["S"]]
    ds = as.numeric(Matrix::diag(S))
    ridge = pmax(1e-8 * ds + 1e-14 * max(ds), .Machine[["double.xmin"]])
    fac = tryCatch(Matrix::Cholesky(S + Matrix::Diagonal(x = ridge), perm = TRUE, LDL = FALSE), error = function(e) NULL)
    if (!is.null(fac)) {
      chol_sol = fe_pcg(apply_s, rk, function(v) as.matrix(Matrix::solve(fac, v, system = "A")), tol, maxit, scale, x0 = sol[["x"]])
      if (chol_sol[["residual"]] < sol[["residual"]]) {
        chol_sol[["iterations"]] = sol[["iterations"]] + chol_sol[["iterations"]]
        sol = chol_sol
        sol[["method"]] = "Jacobi, then Cholesky-preconditioned CG"
      }
    }
  }
  if (st[["use_s"]]) sol[["method"]] = paste(sol[["method"]], "(S formed)")
  x[keep, ] = sol[["x"]]
  sol[["x"]] = x
  sol
}

# Preconditioned conjugate gradients on the columns of r (operator `apply_s`,
# preconditioner `prec`, start `x0`; residuals relative to `scale`), keeping the best iterate of each
# column; stops at `tol`, at `maxit`, when no column improves for 20
# iterations (the rounding of a singular system), or when no positive
# curvature is left.
fe_pcg = function(apply_s, r, prec, tol, maxit, scale, x0 = NULL) {
  m = nrow(r)
  bnorm = pmax(scale, .Machine[["double.xmin"]])
  if (is.null(x0)) {
    x = matrix(0, m, ncol(r))
    res = r
  } else {
    x = x0
    res = r - apply_s(x0)
  }
  z = prec(res)
  p = z
  rz = colSums(res * z)
  it = 0L
  rel = sqrt(colSums(res^2)) / bnorm
  best = rel
  xbest = x
  stall = 0L
  while (any(rel > tol) && it < maxit) {
    it = it + 1L
    Sp = apply_s(p)
    den = colSums(p * Sp)
    # (no positive curvature left: rounding of a singular system)
    if (!any(den > 0 & rel > tol)) break
    alpha = ifelse(den > 0, rz / den, 0)
    x = x + sweep(p, 2L, alpha, `*`)
    res = res - sweep(Sp, 2L, alpha, `*`)
    rel = sqrt(colSums(res^2)) / bnorm
    better = rel < best
    xbest[, better] = x[, better]
    if (all(rel >= (1 - 1e-3) * best)) stall = stall + 1L else stall = 0L
    best = pmin(best, rel)
    if (stall >= 20L) break
    z = prec(res)
    rz_new = colSums(res * z)
    beta = ifelse(rz > 0, rz_new / rz, 0)
    p = z + sweep(p, 2L, beta, `*`)
    rz = rz_new
  }
  list(x = xbest, iterations = it, residual = max(best))
}

#' Connected components of the FE graph
#'
#' Labels the levels of the other FE by connected component of the graph of
#' all FE levels linked by the crosstabs `N1` and `O`.
#'
#' @param N1 Sparse crosstab of the largest FE with the others (G1 x m).
#' @param O Sparse crosstabs among the other FE (m x m).
#' @param m Number of levels of the other FE.
#' @return Integer component labels of the m levels.
#' @keywords internal
fe_components = function(N1, O, m) {
  # The levels a row of N1 touches are all connected: each is linked to the
  # first of them (a star), so the levels of the largest FE drop out of the
  # graph. Duplicate edges are removed, then union-find (hooking of roots,
  # pointer jumping) over the m levels.
  # (the transpose, column-compressed, lists the levels each row of N1
  # touches contiguously: no sort)
  Nt = Matrix::t(Matrix::drop0(N1))
  per_row = diff(Nt@p)
  aj = Nt@i + 1L
  starts = Nt@p[-length(Nt@p)]
  first = rep(aj[starts[per_row > 0] + 1L], per_row[per_row > 0])
  Ot = Matrix::summary(Matrix::drop0(O))
  u = c(aj, Ot[["i"]])
  v = c(first, Ot[["j"]])
  keep = u != v
  u = u[keep]
  v = v[keep]
  lo = pmin(u, v)
  hi = pmax(u, v)
  dup = duplicated(lo * (m + 1) + hi)
  lo = lo[!dup]
  hi = hi[!dup]
  i = c(lo, hi)
  j = c(hi, lo)
  # Hooking of roots: each root points to the smallest root it is linked
  # to, then labels are compressed to their roots; edges inside a
  # component are dropped as they appear
  lab = seq_len(m)
  repeat {
    ri = lab[i]
    rj = lab[j]
    inside = ri == rj
    i = i[!inside]
    j = j[!inside]
    ri = ri[!inside]
    rj = rj[!inside]
    down = ri > rj
    if (!any(down)) break
    o = order(ri[down], rj[down])
    head = !duplicated(ri[down][o])
    roots = ri[down][o][head]
    lab[roots] = pmin(lab[roots], rj[down][o][head])
    repeat {
      nxt = lab[lab]
      if (identical(nxt, lab)) break
      lab = nxt
    }
  }
  lab
}

# Sort by column and then row. Each (bi, idx) pair occurs at most once.
fe_sparse_cross = function(nt, g, m) {
  bi = as.integer(nt[["bi"]])
  ci = as.integer(nt[["idx"]])
  o = order(ci, bi, method = "radix")
  Matrix::sparseMatrix(
    i = bi[o], p = c(0L, cumsum(tabulate(ci, m))), x = as.numeric(nt[["n"]])[o],
    dims = c(g, m), check = FALSE
  )
}

# Avoid collecting all pairs at once when a dense design could
# exceed the configured collection cap. An inconclusive upper bound
# selects the original solver, which measures actual rows per block.
fe_can_batch_pairs = function(G, max_collect) {
  # An explicitly uncapped solve keeps the ordinary, blockwise reads.
  if (!is.finite(max_collect)) return(FALSE)
  G = as.numeric(G)
  # The packed index (a - 1) * m + b must fit a SQL INT.
  if (sum(G) * (sum(G) - max(G)) > .Machine[["integer.max"]]) return(FALSE)
  pairs = utils::combn(G, 2L)
  sum(pairs[1L, ] * pairs[2L, ]) <= max_collect
}

# Bound the JSON upload before collecting the pairs. Each %.17g double
# takes at most 25 bytes with its comma. Allow 10 digits for the positive
# integer index, two brackets and two separators, plus the SQL wrapper.
fe_can_pack = function(G, nv) {
  all(G > 0) && sum(as.numeric(G)) * (25 * nv + 14) + 4096 + 100 * nv < 4 * 1024^2
}

# With bounded FE dimensions, read two compact aggregate results. No raw
# records. The small levels are numbered first. For each pair involving
# the largest FE that level appears in column a, above m.
fe_read_blocks = function(conn, base, ic, G, big, others, offset, sums, j, collect_cap) {
  m = sum(G[others])
  sql = dialect_fe_blocks(base, ic, big, others, offset, m, sums)
  z = dbGetQuery(conn, sql[1L])
  # Keep the SELECT narrow on many-level designs. For a short row of
  # weights, pivot only if the whole rectangle fits in one cell per
  # observation. The pair cap was checked before choosing this solver.
  rows = sum(as.numeric(z[["cnt"]])[as.numeric(z[["a"]]) > m])
  if (m > 1L && m <= 128L && sum(G) * m <= rows) {
    pairs = dbGetQuery(conn, dialect_fe_pivot(sql[2L], m))
    x = matrix(0, sum(G), m)
    x[as.integer(pairs[["a"]]), ] = as.matrix(pairs[paste0("w", seq_len(m))])
    x[is.na(x)] = 0
    x = Matrix::Matrix(x, sparse = TRUE)
    collect_cap(length(x@x))
    O = x[seq_len(m), , drop = FALSE]
    N1 = x[m + seq_len(G[big]), , drop = FALSE]
  } else {
    pairs = dbGetQuery(conn, sql[2L])
    collect_cap(nrow(pairs))
    code = as.integer(pairs[["code"]]) - 1L
    a = as.integer(code %/% m) + 1L
    b = as.integer(code %% m) + 1L
    n = as.numeric(pairs[["n"]])
    wide = a > m
    O = Matrix::sparseMatrix(i = a[!wide], j = b[!wide], x = n[!wide], dims = c(m, m))
    N1 = fe_sparse_cross(list(bi = a[wide] - m, idx = b[wide], n = n[wide]), G[big], m)
  }
  fe_level_blocks(z, j, N1, O)
}

fe_level_blocks = function(z, j, N1, O) {
  m = ncol(N1)
  cols = c("n", "cnt", paste0("s", j))
  v = matrix(0, nrow(N1) + m, length(cols))
  v[as.integer(z[["a"]]), ] = as.matrix(as.data.frame(lapply(z[cols], as.numeric)))
  small = seq_len(m)
  large = m + seq_len(nrow(N1))
  n1 = v[large, 1L]
  n1[n1 == 0] = 1
  list(
    n1 = n1, d = v[small, 1L], cnt = v[small, 2L], B = v[small, -(1:2), drop = FALSE],
    s = v[large, -(1:2), drop = FALSE], O = O, N1 = N1
  )
}

# S = (Z - D A)' W (Z - D A), where Z is centered, D indicates levels.
# D'WD A - D'WZ has small-block entries equal to the reduced residual.
# Subtracting large projected terms can erase a small residual. On a
# badly scaled or nearly singular augmented Gram matrix, use the original
# row residual computation. Numerical guard, not a rigorous error bound.
fe_projected_moments = function(pass, nm, counts, frame) {
  correction = frame[["correction"]]
  bound = frame[["bound"]]
  info = pass[["info"]]
  if (is.null(correction)) return(NULL)
  k = length(nm) + 1L
  raw = matrix(0, k, k)
  raw[lower.tri(raw, diag = TRUE)] = as.numeric(info[1, paste0("u", seq_len(k * (k + 1L) / 2L)), drop = FALSE])
  raw[upper.tri(raw)] = t(raw)[upper.tri(raw)]
  mu = pass[["mu"]]
  center = as.numeric(info[["sum_w"]]) * tcrossprod(mu)
  S = raw - center - (correction + t(correction)) / 2
  scale = sqrt(diag(raw) + diag(center) + diag(bound))
  if (any(!is.finite(S)) || any(!is.finite(scale)) || any(scale <= 0)) return(NULL)
  std = S / tcrossprod(scale)
  if (any(!is.finite(std)) || min(eigen(std, symmetric = TRUE, only.values = TRUE)[["values"]]) < 1e-3) return(NULL)
  dimnames(S) = rep(list(c("dbreg_z", nm)), 2L)
  ids = c(nm, "dbreg_z")
  for (j in seq_along(counts)) info[[paste0("n_fe", j)]] = counts[j]
  list(S = S[ids, ids, drop = FALSE], df = info, sql = pass[["query"]])
}

fe_raw_sql = function(k) {
  z = paste0("dbreg_fes_z", seq_len(k) - 1L)
  ix = which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)
  c("COUNT(*) AS n_total", "SUM(CASE WHEN dbreg_fes_w > 0 THEN dbreg_fes_w END) AS sum_w",
    sprintf("SUM(CASE WHEN dbreg_fes_w > 0 THEN dbreg_fes_w * %s * %s END) AS u%d",
            z[ix[, 1L]], z[ix[, 2L]], seq_len(nrow(ix))))
}

# A mixed-radix number made only from the generated level indices.
# Stay well inside exact double precision for the divisions in R.
fe_group_plan = function(G, max_collect, nv) {
  if (length(G) < 3L || length(G) > 8L || any(G < 1) || prod(G) >= 2^49) return(NULL)
  big = which.max(G)
  ord = c(big, setdiff(seq_along(G), big))
  dims = G[ord]
  # Limit the result in rows and cells, and skip designs where the
  # ordinary pair cross-tabulation is already small.
  cap = floor(min(1e6, 8e6 / (3L + nv), max_collect, dims[1L] * sum(dims[-1L]) / 2))
  if (cap < 1000 || cap <= sum(G)) return(NULL)
  list(ord = ord, dims = dims, stride = c(1, cumprod(dims)[-length(G)]), cap = cap)
}

fe_group_blocks = function(conn, base, plan, sums, j, collect_cap) {
  query = dialect_fe_groups(base, plan, sums, j)
  z = dbGetQuery(conn, query)
  fe_unpack_groups(z, plan, j, collect_cap)
}

# Nonnegative keys represent complete groups. Each negative key gives
# the ordinary sums for one FE level. The latter include counts, so the
# solver's absorbed-level check still uses the number of observations.
fe_unpack_groups = function(z, plan, j, collect_cap) {
  if (!nrow(z) || nrow(z) > plan[["cap"]]) return(NULL)
  code = as.numeric(z[["a"]])
  level = code < 0
  if (!any(level) || all(level) || anyNA(z[["cnt"]][level])) return(NULL)
  levels = z[level, , drop = FALSE]
  levels[["a"]] = -code[level]
  w = as.numeric(z[["n"]][!level])
  code = code[!level]
  dims = plan[["dims"]]
  if (any(code >= prod(dims)) || any(!is.finite(w)) || any(w <= 0)) return(NULL)
  ids = lapply(seq_along(dims), function(i) {
    pos = floor(code / plan[["stride"]][i])
    as.integer(1 + pos - dims[i] * floor(pos / dims[i]))
  })
  # sparseMatrix sums duplicate indices. Process one pair at a time
  # to avoid expanding every group to all of its pairs in memory.
  rest = seq_along(dims)[-1L]
  N1 = do.call(cbind, lapply(rest, function(i) {
    Matrix::sparseMatrix(i = ids[[1L]], j = ids[[i]], x = w, dims = dims[c(1L, i)])
  }))
  m = ncol(N1)
  off = c(0, cumsum(dims[-1L]))
  O = Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(m, m))
  for (pair in utils::combn(rest, 2L, simplify = FALSE)) {
    a = pair[1L]
    b = pair[2L]
    O = O + Matrix::sparseMatrix(i = ids[[a]] + off[a - 1L], j = ids[[b]] + off[b - 1L],
                                  x = w, dims = c(m, m))
  }
  collect_cap(length(N1@x) + length(O@x))
  fe_level_blocks(levels, j, N1, O)
}
