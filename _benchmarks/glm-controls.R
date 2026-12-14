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
  glm_control = list(row_id = "id"))
DBI::dbExecute(con, paste("CREATE TEMP TABLE refit AS SELECT d.*, a.eta
  FROM obs d JOIN", prev$fitted_table, "a ON d.id = a.row_id"))
DBI::dbRemoveTable(con, prev$fitted_table)
run = function(control) {
  elapsed = system.time(m <- dbreg::dbreg(y ~ x + z | g + h,
    table = "refit", conn = con, weights = ~w, family = binomial(),
    vcov = ~g, glm_control = control))["elapsed"]
  stopifnot(m$nobs_orig == n)
  list(sec = unname(elapsed), steps = m$iterations, coef = coef(m), se = sqrt(diag(vcov(m))),
    capped = m$max_iter_accepted, dev = m$deviance)
}
controls = list(cold = NULL, warm = list(etastart = "eta"),
  one = list(etastart = "eta", max_iter = 1L, accept_max_iter = TRUE),
  fast = list(etastart = "eta", max_iter = 1L, accept_max_iter = TRUE, compute_vcov = FALSE))
paired = function(i) {
  fits = lapply(if (i %% 2L == 0L) rev(controls) else controls, run)
  a = fits$cold
  b = fits$warm
  gap = max(abs(a$coef - b$coef))
  se_gap = max(abs(a$se - b$se))
  stopifnot(!a$capped, !b$capped, gap < 1e-6, se_gap < 1e-6, abs(a$dev - b$dev)/n < 1e-10,
    fits$one$capped, fits$fast$capped, all(is.finite(fits$one$se)), all(is.na(fits$fast$se)),
    max(abs(fits$one$coef - fits$fast$coef)) < 1e-8)
  c(vapply(fits[names(controls)], function(f) f$sec, numeric(1)),
    cold_steps = a$steps, warm_steps = b$steps, gap = gap, se_gap = se_gap)
}
invisible(paired(0L))
times = t(vapply(seq_len(reps), paired, numeric(8)))
print(times)
print(apply(times[, 1:6], 2, median))
DBI::dbDisconnect(con, shutdown = TRUE)
