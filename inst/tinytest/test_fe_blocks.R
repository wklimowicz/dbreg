# DuckDB can exercise the grouping-set queries without a SQL warehouse.
# Its own solves continue to use separate tables.
con = DBI::dbConnect(duckdb::duckdb())
expect_false(dbreg:::dialect_batch_fe(con, 3L))
expect_true(dbreg:::fe_can_batch_pairs(c(2, 3, 2), 16))
expect_false(dbreg:::fe_can_batch_pairs(c(2, 3, 2), 15))
expect_true(dbreg:::fe_can_pack(c(29900, 100), 5))
expect_false(dbreg:::fe_can_pack(c(29900, 100), 6))
expect_false(dbreg:::fe_can_pack(c(2, 1e6), 4))
expect_false(dbreg:::fe_can_batch_pairs(c(50000L, 50000L), 1e11))
expect_false(dbreg:::fe_can_batch_pairs(c(2, 3, 2), Inf))

x = data.frame(a = c(1, 1, 2, 1, 2), b = c(1, 1, 2, 2, 3), c = c(1, 1, 1, 2, 2),
               dbreg_fes_w = c(1, 0.5, 3, 2, 0), z = 1:5, label = c("x", "y", "x", "y", NA))
DBI::dbWriteTable(con, "base", x)
create = function(sql) {
  DBI::dbExecute(con, paste("CREATE TEMP TABLE keys AS", sql))
  "keys"
}
shared = dbreg:::dialect_fe_keys(c("a", "label"), "FROM base", create)
expect_error(dbreg:::fe_index(con, shared[["keys"]]), "missing fixed effect")
expect_error(dbreg:::fe_shared_index(con, shared), "missing fixed effect")
# Original NULLs must be distinguished from grouping-set placeholders.
clean = dbreg:::dialect_fe_keys(c("a", "label"), "FROM base WHERE label IS NOT NULL",
  function(sql) {
    DBI::dbExecute(con, paste("CREATE TEMP TABLE clean_keys AS", sql))
    "clean_keys"
  })
expect_equal(dbreg:::fe_shared_index(con, clean)[["G"]], c(2, 2))
summary_fe = function(from, perfect = "MIN(z) > 5") {
  dbreg:::dialect_fe_summary(con, c("a", "b"), from, perfect)
}
expect_equal(summary_fe("FROM base", "MIN(z) > 3")[["hit"]], 1L)
expect_equal(summary_fe("FROM base")[["hit"]], 0L)
# A native integer range can be numbered by subtracting its minimum.
# Non-integer types, real NULLs and holes must use the ordinary lookup.
index = function(b) {
  from = paste0("FROM (SELECT CAST(a AS INT) - 3 AS a, ", b, " AS b, z FROM base) x")
  dbreg:::glm_dense_index(summary_fe(from), 1:2)
}
expect_equal(index("CAST(b AS INT)"), list(G = c(2, 3), origin = c(-2, 1)))
expect_true(is.null(index("CAST(2*b AS INT)")))
expect_true(is.null(index("CAST(NULLIF(b,3) AS INT)")))
expect_true(is.null(index("CAST(b AS BIGINT)")))
expect_true(is.null(index("b")))
expect_true(is.null(index("label")))
keys = DBI::dbGetQuery(con, "SELECT * FROM keys ORDER BY dbreg_dim, dbreg_idx")
expect_equal(keys[["dbreg_k1"]][1:2], c(1, 2))
expect_equal(sort(keys[["dbreg_k2"]]), c("x", "y"))

# The middle FE is largest. Its last level has zero weight.
block = dbreg:::fe_read_blocks(con, "base", c("a", "b", "c"), c(2, 3, 2), 2, c(1, 3),
                               c(0, 2), "SUM(dbreg_fes_w * z) AS s0", 0, function(n) stopifnot(n <= 16))
expect_equal(block[["n1"]], c(1.5, 5, 1))
expect_equal(c(block[["s"]]), c(2, 17, 0))
expect_equal(block[["cnt"]], c(3, 1, 3, 1))
expect_equal(c(block[["B"]]), c(10, 9, 11, 8))
expected = rbind(c(1.5, 0, 1.5, 0), c(2, 3, 3, 2), c(0, 0, 0, 0))
expect_equal(as.matrix(block[["N1"]]), expected)
expect_equal(as.matrix(block[["O"]])[1:2, 3:4], rbind(c(1.5, 2), c(3, 0)))

# The same weighted observations split eight ways make the rectangle
# smaller than the sample. Missing pairs and empty levels are zeros.
many = x[rep(seq_len(nrow(x)), 8L), ]
many[["dbreg_fes_w"]] = many[["dbreg_fes_w"]] / 8
DBI::dbWriteTable(con, "many", many)
pivot = dbreg:::fe_read_blocks(con, "many", c("a", "b", "c"), c(2, 3, 2), 2, c(1, 3),
                               c(0, 2), "SUM(dbreg_fes_w * z) AS s0", 0, function(n) stopifnot(n == 9))
for (field in names(block)) {
  ref = as.matrix(block[[field]])
  if (field == "cnt") ref = ref * 8
  expect_equal(as.matrix(pivot[[field]]), ref, info = field)
}
# Two dimensions leave the whole small block empty. A pair whose code
# is a multiple of the width belongs at the end of the same row.
two = dbreg:::fe_read_blocks(con, "many", c("a", "b"), c(2, 3), 2, 1, 0,
                             "SUM(dbreg_fes_w * z) AS s0", 0, function(n) stopifnot(n == 3))
expect_equal(as.matrix(two[["N1"]]), expected[, 1:2])
expect_equal(as.matrix(two[["O"]]), matrix(0, 2, 2))
DBI::dbDisconnect(con, shutdown = TRUE)
