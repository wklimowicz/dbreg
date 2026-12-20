library(dbreg)

# The fitted relation contains exactly the estimation sample. Its keys
# survive filtering, term expansion, offsets and recursive perfect-fit drops.
local({
  set.seed(2705)
  n = 2400L
  d = data.frame(x = rnorm(n), a = sample(20, n, TRUE), b = sample(8, n, TRUE),
                 y = rbinom(n, 1, 0.4), w = runif(n, .1, 1), off = rnorm(n, 0, .1))
  d[["case id"]] = sprintf("k%05d", seq_len(n))
  d$w[1] = 0
  d$x[2] = NA_real_
  d$a[3:6] = 21L
  d$b[5:8] = 9L
  d$y[3:6] = 0L
  d$y[7:8] = 1L
  d[["case id"]][1:8] = NA_character_
  con = DBI::dbConnect(duckdb::duckdb(config = list(threads = "1")))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  DBI::dbWriteTable(con, "observations", d[sample.int(n), ])
  inventory = DBI::dbListTables(con)
  fit = function(key) dbreg(y ~ x | a + b, conn = con, table = "observations",
    weights = ~w, offset = ~off, family = binomial("cloglog"), row_id = key)
  plain = fit(NULL)
  expect_true(is.null(plain$fitted_table))
  expect_equal(DBI::dbListTables(con), inventory)
  m = fit(~`case id`)
  out = DBI::dbReadTable(con, m$fitted_table)
  ref = d[-(1:8), ]
  expect_identical(names(out), c("row_id", "eta"))
  expect_identical(sort(out$row_id), ref[["case id"]])
  expect_equal(nrow(out), m$nobs_orig)
  expect_equal(out$eta[match(ref[["case id"]], out$row_id)],
               as.numeric(predict(m, ref, type = "link")), tolerance = 1e-8)
  expect_equal(coef(m), coef(plain), tolerance = 1e-8)
  expect_equal(vcov(m), vcov(plain), tolerance = 1e-8)

  # A separately owned second table with integer keys and no fixed effects.
  z = data.frame(y = rpois(n, 2), x = 1e6 + rnorm(n), dbreg_key = sample.int(n))
  p = dbreg(y ~ x, data = z, conn = con, family = poisson(), row_id = "dbreg_key")
  other = DBI::dbReadTable(con, p$fitted_table)
  expect_false(identical(m$fitted_table, p$fitted_table))
  expect_equal(other$eta[match(z$dbreg_key, other$row_id)], as.numeric(predict(p, z, type = "link")), tolerance = 1e-8)
  DBI::dbRemoveTable(con, p$fitted_table)
  expect_true(DBI::dbExistsTable(con, m$fitted_table))
  DBI::dbRemoveTable(con, m$fitted_table)
  expect_equal(DBI::dbListTables(con), inventory)

  # Adjacent BIGINT keys above 2^53 must round-trip through a SQL join.
  DBI::dbExecute(con, paste("CREATE TEMP TABLE keyed AS SELECT *,",
    "9007199254740992::BIGINT + row_number() OVER () AS row_id FROM observations"))
  big = dbreg(y ~ x + i(b, ref = 1) | a, conn = con, table = "keyed", weights = ~w,
              offset = ~off, family = binomial(), row_id = ~row_id)
  joined = DBI::dbGetQuery(con, paste("SELECT k.x, k.a, k.b, k.off, f.eta FROM keyed k JOIN",
    big$fitted_table, "f USING (row_id)"))
  expect_equal(nrow(joined), big$nobs_orig)
  expect_equal(joined$eta, as.numeric(predict(big, joined, type = "link")), tolerance = 1e-8)
  DBI::dbRemoveTable(con, big$fitted_table)
  DBI::dbRemoveTable(con, "keyed")

  expect_error(fit("a"), "unique")
  expect_error(fit(NA_character_), "column")
  expect_error(fit(c("x", "y")), "column")
  expect_error(fit(~x + y), "column")
  expect_error(fit(y ~ x), "column")
  expect_error(dbreg(y ~ x, data = z, family = poisson(), row_id = "dbreg_key"), "caller-owned")
  expect_error(dbreg(y ~ x, data = z, conn = con, row_id = "dbreg_key"), "family")
  for (bad in list(NA_real_, NaN, 2)) {
    z$id = as.numeric(seq_len(n))
    z$id[1] = bad
    expect_error(dbreg(y ~ x, conn = con, data = z, family = poisson(),
                       row_id = ~id), "unique")
  }
  expect_equal(DBI::dbListTables(con), inventory)
})
