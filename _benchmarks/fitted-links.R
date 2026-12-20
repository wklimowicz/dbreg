# Run from the PR checkout. Compare two ways to return the same SQL relation.
pkgload::load_all(".", export_all = FALSE, quiet = TRUE)
con = DBI::dbConnect(duckdb::duckdb(shared_home = FALSE,
  config = list(threads = "4", memory_limit = "4GB")))
options(warn = 2L)
set.seed(74)
n = as.integer(Sys.getenv("DBREG_N", 1000000))
reps = as.integer(Sys.getenv("DBREG_REPS", 6))
d = data.frame(id = sample.int(n), x = rnorm(n), z = rnorm(n), off = rnorm(n, 0, .2),
  g = sample(max(10L, n %/% 100L), n, TRUE), w = runif(n, .5, 2))
d$y = rbinom(n, 1, plogis(-.6 + .5*d$x + .2*d$z + sin(d$g)/2 + d$off))
d$y[d$g == 1] = 0L
d$w[1] = 0
d$x[2] = NA_real_
DBI::dbWriteTable(con, "obs", d)
run = function(keyed) {
  elapsed = system.time({
    m = dbreg::dbreg(y ~ x + z | g, conn = con, table = "obs", weights = ~w,
      family = binomial(), offset = ~off, row_id = if (keyed) ~id)
    if (keyed) {
      tab = m$fitted_table
    } else {
      # Use the public prediction method, giving it only the necessary columns.
      a = DBI::dbGetQuery(con, "SELECT id, x, z, g, off FROM obs
        WHERE w > 0 AND x IS NOT NULL AND g <> 1")
      eta = as.numeric(predict(m, a, type = "link"))
      out = data.frame(row_id = a$id, eta = eta)
      tab = "via_r"
      DBI::dbWriteTable(con, tab, out[is.finite(eta), ], temporary = TRUE)
    }
  })["elapsed"]
  list(seconds = unname(elapsed), tab = tab, n = m$nobs_orig, coef = coef(m), vcov = vcov(m),
       steps = m$iterations, dev = m$deviance)
}
paired = function(i) {
  order = c(public = FALSE, keyed = TRUE)
  x = lapply(if (i %% 2L == 0L) rev(order) else order, run)
  on.exit(for (fit in x) DBI::dbRemoveTable(con, fit$tab))
  audit = DBI::dbGetQuery(con, paste("SELECT count(*) AS n,
    count(a.eta) AS na_ok, count(b.eta) AS nb_ok, max(abs(a.eta-b.eta)) AS gap
    FROM via_r a FULL JOIN", x$keyed$tab, "b USING (row_id)"))
  stopifnot(audit$n == x$public$n, audit$n == x$keyed$n, audit$n == audit$na_ok,
    audit$n == audit$nb_ok, audit$gap < 1e-8)
  beta_gap = max(abs(x$public$coef - x$keyed$coef))
  cov_gap = max(abs(x$public$vcov - x$keyed$vcov))
  stopifnot(beta_gap < 1e-8, cov_gap < 1e-8, x$public$steps == x$keyed$steps,
            abs(x$public$dev - x$keyed$dev) / audit$n < 1e-10)
  c(public = x$public$seconds, keyed = x$keyed$seconds, n = audit$n, steps = x$public$steps,
    eta_gap = audit$gap, beta_gap = beta_gap, cov_gap = cov_gap)
}
invisible(paired(0L))
times = t(vapply(seq_len(reps), paired, numeric(7)))
print(times)
print(apply(times[, 1:2], 2, median))
DBI::dbDisconnect(con, shutdown = TRUE)
