# Repeat a weighted regression using the previous fit's link as the start.
pkgload::load_all(".", export_all = FALSE, quiet = TRUE)
con = DBI::dbConnect(duckdb::duckdb(shared_home = FALSE,
  config = list(threads = "4", memory_limit = "4GB")))
set.seed(75)
n = as.integer(Sys.getenv("DBREG_N", 350000))
reps = as.integer(Sys.getenv("DBREG_REPS", 6))
d = data.frame(id = seq_len(n), x = rnorm(n), z = rnorm(n),
  g = sample(150, n, TRUE), h = sample(15, n, TRUE))
d$y = rbinom(n, 1, plogis(-1 + .5*d$x - .4*d$z + sin(d$g) + cos(d$h)/3))
d$w = runif(n, .7, 1.3)
DBI::dbWriteTable(con, "obs", d)
# Treat a failure to converge on either uncapped path as a benchmark failure.
options(dbreg.glm_tol = 1e-12, warn = 2L)
prev = dbreg::dbreg(y ~ x + z | g + h, table = "obs", conn = con, family = binomial(),
  row_id = ~id)
DBI::dbExecute(con, paste("CREATE TEMP TABLE refit AS SELECT d.*, a.eta
  FROM obs d JOIN", prev$fitted_table, "a ON d.id = a.row_id"))
DBI::dbRemoveTable(con, prev$fitted_table)
run = function(start) {
  elapsed = system.time(m <- dbreg::dbreg(y ~ x + z | g + h,
    table = "refit", conn = con, weights = ~w, family = binomial(),
    vcov = ~g, etastart = start))["elapsed"]
  stopifnot(m$nobs_orig == n)
  list(sec = unname(elapsed), steps = m$iterations, coef = coef(m), vcov = vcov(m), dev = m$deviance)
}
starts = list(cold = NULL, warm = ~eta)
paired = function(i) {
  fits = lapply(if (i %% 2L == 0L) rev(starts) else starts, run)
  a = fits$cold
  b = fits$warm
  gap = max(abs(a$coef - b$coef))
  vcov_gap = max(abs(a$vcov - b$vcov))
  stopifnot(gap < 1e-6, vcov_gap < 1e-8, abs(a$dev - b$dev)/n < 1e-10)
  c(cold = a$sec, warm = b$sec, cold_steps = a$steps, warm_steps = b$steps,
    gap = gap, vcov_gap = vcov_gap)
}
invisible(paired(0L))
times = t(vapply(seq_len(reps), paired, numeric(6)))
print(times)
print(apply(times, 2, median))
DBI::dbDisconnect(con, shutdown = TRUE)
