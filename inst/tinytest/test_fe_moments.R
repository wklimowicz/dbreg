# Compare projected and explicit cross-products for the same direct solve.
# The last three cases must go through the ordinary residual query.
con = DBI::dbConnect(duckdb::duckdb())
set.seed(174)
n = 600L
d = data.frame(dbreg_z = rnorm(n), x = rnorm(n), u = rnorm(n), w = exp(runif(n, -2, 1)),
               a = sample.int(8, n, TRUE), b = sample.int(14, n, TRUE))
d[["w"]][1:3] = 0
check_projection = function(x) {
  d[["x"]] = x
  DBI::dbWriteTable(con, "obs", d, overwrite = TRUE)
  nm = c("x", "u")
  mu = colSums(d[c("dbreg_z", nm)] * d[["w"]]) / sum(d[["w"]])
  inputs = list(conn = con, fe = c("a", "b"), yvar = "dbreg_z", weights = "w", cluster_var = NULL,
                verbose = FALSE, from_statement = "FROM obs", fe_means = mu)
  frame = dbreg:::build_fe_solver_frame(inputs, nm, nm)
  on.exit(frame[["cleanup"]]())
  sql = paste0("SELECT ", paste(dbreg:::fe_raw_sql(3L), collapse = ", "),
               " FROM (SELECT dbreg_z AS dbreg_fes_z0, x AS dbreg_fes_z1, u AS dbreg_fes_z2, ",
               "w AS dbreg_fes_w FROM obs) z")
  pass = list(info = DBI::dbGetQuery(con, sql), query = sql, mu = mu)
  m = dbreg:::fe_projected_moments(pass, nm, c(8, 14), frame)
  if (is.null(m)) return(NULL)
  residual = dbreg:::frame_moments_sql(frame, "dbreg_z", nm, con)
  ref = dbreg:::cross_moments(DBI::dbGetQuery(con, residual), nm, "dbreg_z", intercept = FALSE)
  max(abs(m[["S"]] - ref)) / max(abs(ref))
}
expect_true(check_projection(d[["x"]]) < 1e-12)
expect_true(is.null(check_projection(d[["x"]] + 1e8)))
expect_true(is.null(check_projection(d[["a"]])))
expect_true(is.null(check_projection(d[["u"]] + 1e-8 * d[["x"]])))
DBI::dbDisconnect(con, shutdown = TRUE)

# A half step before the first fit has no previous FE values.
state = list(b = 2, c = 1, terms = list(dbreg:::glm_scalar_term(c(2, -3), 1L)))
half = dbreg:::glm_scalar_half(list(b = 0, c = 0, terms = list()), state)
expect_equal(half[["terms"]][[1]][["alpha"]], c(1, -1.5))
again = dbreg:::glm_scalar_half(state, half)
expect_equal(again[["terms"]][[1]][["alpha"]], c(1.5, -2.25))
expect_equal(c(again[["b"]], again[["c"]]), c(1.5, 0.75))
