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

# Six effects with a key above the SQL INT range. Two class copies of
# the same observation still have the same FE key and distinct weights.
dims = c(40, 28952, 20, 38, 2, 2)
wide = dbreg:::fe_group_plan(dims, 1e7, 4L)
d = as.data.frame(as.list(dims))
names(d) = paste0("dbreg_fes_i", seq_along(dims))
d = d[c(1L, 1L), ]
d[["dbreg_fes_w"]] = c(0.015, 0.985)
d[["z"]] = c(-1, 1)
DBI::dbWriteTable(con, "wide", d)
sql = dbreg:::dialect_fe_groups("wide", wide, sums, 0:1)
z = DBI::dbGetQuery(con, gsub(" DIV ", " // ", sql, fixed = TRUE))
key = as.numeric(z[["a"]])
expect_equal(key[key >= 0], prod(dims) - 1)
expect_equal(z[["n"]][key >= 0], 1)
expect_equal(z[["s0"]][key < 0], rep(0.97, length(dims)))
DBI::dbDisconnect(con, shutdown = TRUE)
