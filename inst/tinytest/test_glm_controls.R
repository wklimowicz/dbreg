library(dbreg)

local({
  con = DBI::dbConnect(duckdb::duckdb(config = list(threads = "1")))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  op = options(dbreg.glm_tol = 1e-12, dbreg.glm_max_iter = 40L)
  on.exit(options(op), add = TRUE)
  set.seed(1102)
  n = 1500L
  d = data.frame(id = sample.int(n), x = rnorm(n), a = sample(14, n, TRUE),
                 b = sample(8, n, TRUE), w = runif(n, .25, 2), off = rnorm(n, 0, .1))
  family = binomial("cloglog")
  d$y = rbinom(n, 1, family$linkinv(-.7 + .2 * d$x + sin(d$a) / 3 + d$off))
  d[["initial link"]] = -.8 + .15 * d$x + sin(d$a) / 4 + d$off
  d$w[1] = 0
  d$x[2] = NA_real_
  d$a[3:6] = 15L
  d$y[3:6] = 0L
  d[["initial link"]][1:6] = NA_real_
  d$constant = as.numeric(d$a)
  DBI::dbWriteTable(con, "observations", d)
  inventory = DBI::dbListTables(con)
  run = function(...) dbreg(y ~ x + constant | a + b, conn = con,
    table = "observations", weights = ~w, offset = ~off, vcov = ~a,
    family = family, ...)
  # Only the expected iteration warning may be muffled.
  capped = function(expr) withCallingHandlers(expr,
    dbreg_max_iter = function(w) invokeRestart("muffleWarning"))
  one = list(max_iter = 1L)
  m = capped(run(row_id = ~id, etastart = ~`initial link`, glm_control = one))
  expect_equal(m$iterations, 1L)
  expect_equal(m$step_halvings, 0L)
  expect_true(all(is.finite(vcov(m))))
  expect_identical(rownames(vcov(m)), names(coef(m)))
  expect_equal(getOption("dbreg.glm_max_iter"), 40L)
  expect_identical(unname(m$collin.var), "constant")

  # Independently form one full Fisher step using dummy variables.
  ref = d[-(1:6), ]
  eta = ref[["initial link"]]
  mu = family$linkinv(eta)
  grad = family$mu.eta(eta)
  ref$z = eta + (ref$y - mu) / grad - ref$off
  ref$v = ref$w * grad^2 / family$variance(mu)
  target = lm(z ~ x + factor(a) + factor(b), ref, weights = v)
  out = DBI::dbReadTable(con, m$fitted_table)
  expect_equal(unname(coef(m)), unname(coef(target)["x"]), tolerance = 1e-8)
  expect_equal(out$eta[match(ref$id, out$row_id)], as.numeric(fitted(target) + ref$off), tolerance = 1e-8)
  expect_equal(nrow(out), nrow(ref))
  DBI::dbRemoveTable(con, m$fitted_table)
  expect_warning(run(glm_control = one), "did not converge")
  expect_true(tryCatch({ run(glm_control = one); FALSE }, dbreg_max_iter = function(w) TRUE))
  full = run()
  warm = run(etastart = "initial link")
  expect_equal(coef(warm), coef(full), tolerance = 1e-6)
  expect_equal(vcov(warm), vcov(full), tolerance = 1e-5)
  expect_equal(warm$deviance, full$deviance, tolerance = 1e-10)
  expect_true(all(is.finite(vcov(warm))))
  expect_equal(DBI::dbListTables(con), inventory)

  # Halving must recover coefficients, fixed effects and the original offset.
  ref$start = -3.5 + .1 * ref$x + .1 * sin(ref$a) + ref$off
  damped = capped(dbreg(y ~ x | a + b, conn = con, data = ref, weights = ~w, offset = ~off,
                 family = family, row_id = ~id, etastart = ~start, glm_control = one))
  out = DBI::dbReadTable(con, damped$fitted_table)
  link = out$eta[match(ref$id, out$row_id)]
  loss = function(e) -2 * sum(ref$w * ifelse(ref$y == 1, log(-expm1(-exp(e))), -exp(e)))
  expect_true(damped$step_halvings > 0L)
  expect_true(loss(link) < loss(ref$start))
  expect_equal(damped$deviance, loss(link), tolerance = 1e-9)
  expect_equal(link, as.numeric(predict(damped, ref, type = "link")), tolerance = 1e-8)
  DBI::dbRemoveTable(con, damped$fitted_table)

  # A response-dependent link can fit better than any feasible state.
  # Accepting a capped step must not override a failed line search.
  ref$start = ifelse(ref$y == 1L, 2, -8)
  failure = tryCatch(capped(dbreg(y ~ x | a, conn = con, data = ref, family = family,
    row_id = ~id, etastart = ~start, glm_control = one)), dbreg_step_halving_failed = identity)
  expect_true(inherits(failure, "dbreg_step_halving_failed"))
  expect_equal(DBI::dbListTables(con), inventory)

  # A per-fit limit takes precedence over the option and leaves it intact.
  options(dbreg.glm_max_iter = 1L)
  override = run(glm_control = list(max_iter = 40L))
  expect_true(override$iterations > 1L)
  expect_equal(coef(override), coef(full), tolerance = 1e-8)
  expect_equal(getOption("dbreg.glm_max_iter"), 1L)
  options(dbreg.glm_max_iter = 40L)

  # No FE, a centered regressor, and a stationary warm start.
  z = data.frame(y = rpois(n, 2), x = 1e5 + d$off)
  p = dbreg(y ~ x, conn = con, data = z, family = poisson())
  z$initial = predict(p, z, type = "link")
  p1 = dbreg(y ~ x, conn = con, data = z, family = poisson(), etastart = ~initial, glm_control = one)
  expect_equal(coef(p1), coef(p), tolerance = 1e-6)
  expect_equal(p1$deviance, p$deviance, tolerance = 1e-10)
  z$initial = -3 + .02 * (z$x - 1e5)
  h = capped(dbreg(y ~ x, conn = con, data = z, family = poisson(), etastart = ~initial, glm_control = one))
  expect_true(h$step_halvings > 0L)
  expect_equal(h$deviance, sum(poisson()$dev.resids(z$y, predict(h, z, type = "response"), 1)), tolerance = 1e-8)

  # With iterations left, evaluating the rejected proposal also prepares
  # the next working rows. Halving still starts from the supplied link.
  longer = dbreg(y ~ x, conn = con, data = z, family = poisson(),
                 etastart = ~initial, glm_control = list(max_iter = 25L))
  expect_true(longer$step_halvings > 0L)
  expect_true(longer$deviance < h$deviance)
  expect_equal(predict(longer, z, type = "link"), predict(p, z, type = "link"), tolerance = 1e-7)
  expect_equal(longer$deviance, p$deviance, tolerance = 1e-9)

  for (v in list(NULL, TRUE, 0, Inf, NA_real_, 1.5, c(1, 2), matrix(1L), "2")) {
    expect_error(run(glm_control = list(max_iter = v)), "positive integer")
  }
  for (bad in list(1L, list(1L), data.frame(max_iter = 1L),
                   list(max_iter = 2L, max_iter = 3L), list(etastart = "x"))) {
    expect_error(run(glm_control = bad), "named list")
  }
  expect_error(run(etastart = ""), "column")
  expect_error(run(etastart = ~log(x)), "column")
  expect_error(dbreg(y ~ x, data = d, etastart = ~x), "family")
  expect_error(dbreg(y ~ x, data = d, glm_control = one), "family")
  for (v in list(NA_real_, Inf, -Inf, NaN, "4")) {
    z$initial = v
    expect_error(dbreg(y ~ x, conn = con, data = z, family = poisson(), etastart = ~initial, glm_control = one), "finite and numeric")
  }
  expect_equal(DBI::dbListTables(con), inventory)

  # An extreme non-event can reverse a step after the working mean clips.
  tail = data.frame(id = 1:601, y = rep(c(0, 1, 0, 1, 0), c(95, 5, 50, 450, 1)),
                    x = rep(c(0, 1, 3), c(100, 500, 1)), eta = -1)
  dev = function(e) -2 * sum(ifelse(tail$y == 1, log(-expm1(-exp(e))), -exp(e)))
  update_loss = function(limit) {
    fit = capped(dbreg(y ~ x, data = tail, conn = con, family = family,
      row_id = ~id, etastart = ~eta, glm_control = list(max_iter = limit)))
    on.exit(DBI::dbRemoveTable(con, fit$fitted_table))
    out = DBI::dbReadTable(con, fit$fitted_table)
    actual = dev(out$eta[match(tail$id, out$row_id)])
    expect_equal(fit$deviance, actual, tolerance = 1e-10)
    actual
  }
  expect_true(update_loss(1L) < dev(tail$eta))
  # The second warm step needs more than two halvings even with a cap of two.
  tail$x[601] = 30
  first = update_loss(1L)
  expect_true(update_loss(2L) < first)
  expect_equal(DBI::dbListTables(con), inventory)
})
