# Repeated combinations with the largest FE out of order. DuckDB uses
# // for the SQL warehouse's integer division.
G = c(12, 160, 17, 2)
plan = dbreg:::fe_group_plan(G, 1e5, 2L)
expect_true(is.null(dbreg:::fe_group_plan(G[1:2], 1e5, 2L)))
expect_true(is.null(dbreg:::fe_group_plan(rep(1000, 6), 1e5, 2L)))
expect_true(is.null(dbreg:::fe_group_plan(G, 500, 2L)))
set.seed(8)
ic = paste0("dbreg_fes_i", seq_along(G))
x = as.data.frame(lapply(G, function(g) rep(sample.int(g, 500, TRUE), each = 3L)))
names(x) = ic
x[["dbreg_fes_w"]] = runif(nrow(x), 0.2, 2)
x[["z"]] = rnorm(nrow(x))
con = DBI::dbConnect(duckdb::duckdb())
DBI::dbWriteTable(con, "obs", x)
sums = "SUM(dbreg_fes_w * z) AS s0, SUM(dbreg_fes_w * z * z) AS s1"
cap = function(n) stopifnot(n <= 1e5)
ref = dbreg:::fe_read_blocks(con, "obs", ic, G, 2, c(1, 3, 4), c(0, 12, 29), sums, 0:1, cap)
query = dbreg:::dialect_fe_groups("obs", plan, sums, 0:1)
sql = gsub(" DIV ", " // ", query, fixed = TRUE)
z = DBI::dbGetQuery(con, sql)
got = dbreg:::fe_unpack_groups(z, plan, 0:1, cap)
for (name in names(ref)) {
  expect_equal(as.matrix(got[[name]]), as.matrix(ref[[name]]), tolerance = 1e-12, info = name)
}
truncated = plan
truncated[["cap"]] = nrow(z) - 1L
expect_true(is.null(dbreg:::fe_unpack_groups(z, truncated, 0:1, cap)))
# Make the first combination a singleton. Its weight is excluded, and
# at least one NULL level count puts the entire solve on the pairs path.
x[1L, ic] = 1L
x[-1L, 1L] = pmax(2L, x[-1L, 1L])
DBI::dbWriteTable(con, "obs", x, overwrite = TRUE)
z = DBI::dbGetQuery(con, sql)
expect_false(any(as.numeric(z[["a"]]) == 0))
expect_true(is.null(dbreg:::fe_unpack_groups(z, plan, 0:1, cap)))
DBI::dbDisconnect(con, shutdown = TRUE)
