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
  run = function(control = NULL) dbreg(y ~ x + constant | a + b, conn = con,
    table = "observations", weights = ~w, offset = ~off, vcov = ~a,
    family = family, glm_control = control)
  one = list(etastart = "initial link", max_iter = 1L, accept_max_iter = TRUE,
             compute_vcov = FALSE, row_id = "id")
  m = run(one)
  expect_true(m$max_iter_accepted)
  expect_equal(m$iterations, 1L)
  expect_equal(m$step_halvings, 0L)
  expect_true(all(is.na(vcov(m))))
  expect_true(all(is.na(m$coeftable[, -1])))
  printed = capture.output(print(m))
  expect_true(any(grepl("Standard Errors: none", printed, fixed = TRUE)))
  expect_true(any(grepl("Iteration limit accepted without convergence", printed, fixed = TRUE)))
  expect_false(any(grepl("Signif. codes", printed, fixed = TRUE)))
  expect_true(all(is.na(confint(m))))
  expect_true(all(is.na(tidy(m, conf.int = TRUE)[, -(1:2)])))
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
  expect_warning(other <- run(list(max_iter = 1L)), "did not converge")
  expect_false(other$max_iter_accepted)
  full = run()
  warm = run(list(etastart = "initial link", accept_max_iter = TRUE))
  expect_false(warm$max_iter_accepted)
  expect_equal(coef(warm), coef(full), tolerance = 1e-6)
  expect_equal(vcov(warm), vcov(full), tolerance = 1e-5)
  expect_equal(warm$deviance, full$deviance, tolerance = 1e-10)
  expect_true(all(is.finite(vcov(warm))))
  expect_equal(DBI::dbListTables(con), inventory)

  # Halving must recover coefficients, fixed effects and the original offset.
  ref$start = -3.5 + .1 * ref$x + .1 * sin(ref$a) + ref$off
  damped = dbreg(y ~ x | a + b, conn = con, data = ref, weights = ~w, offset = ~off,
                 family = family, glm_control = modifyList(one, list(etastart = "start")))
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
  expect_error(dbreg(y ~ x | a, conn = con, data = ref, family = family,
    glm_control = modifyList(one, list(etastart = "start"))), "did not decrease")
  expect_equal(DBI::dbListTables(con), inventory)

  # A per-fit limit takes precedence over the option and leaves it intact.
  options(dbreg.glm_max_iter = 1L)
  override = run(list(max_iter = 40L, compute_vcov = FALSE))
  expect_true(override$iterations > 1L)
  expect_false(override$max_iter_accepted)
  expect_equal(coef(override), coef(full), tolerance = 1e-8)
  expect_equal(getOption("dbreg.glm_max_iter"), 1L)
  options(dbreg.glm_max_iter = 40L)

  # No FE, a centered regressor, and a stationary warm start.
  z = data.frame(y = rpois(n, 2), x = 1e5 + d$off)
  p = dbreg(y ~ x, conn = con, data = z, family = poisson())
  z$initial = predict(p, z, type = "link")
  ctl = list(etastart = "initial", max_iter = 1L, accept_max_iter = TRUE)
  p1 = dbreg(y ~ x, conn = con, data = z, family = poisson(), glm_control = ctl)
  expect_false(p1$max_iter_accepted)
  expect_equal(coef(p1), coef(p), tolerance = 1e-6)
  expect_equal(p1$deviance, p$deviance, tolerance = 1e-10)
  z$initial = -3 + .02 * (z$x - 1e5)
  h = dbreg(y ~ x, conn = con, data = z, family = poisson(), glm_control = ctl)
  expect_true(h$step_halvings > 0L)
  expect_true(h$max_iter_accepted)
  expect_equal(h$deviance, sum(poisson()$dev.resids(z$y, predict(h, z, type = "response"), 1)), tolerance = 1e-8)

  # With iterations left, evaluating the rejected proposal also prepares
  # the next working rows. Halving still starts from the supplied link.
  longer = dbreg(y ~ x, conn = con, data = z, family = poisson(),
                 glm_control = modifyList(ctl, list(max_iter = 25L)))
  expect_true(longer$step_halvings > 0L)
  expect_false(longer$max_iter_accepted)
  expect_true(longer$deviance < h$deviance)
  expect_equal(predict(longer, z, type = "link"), predict(p, z, type = "link"), tolerance = 1e-7)
  expect_equal(longer$deviance, p$deviance, tolerance = 1e-9)

  for (v in list(0, Inf, NA_real_, 1.5, c(1, 2), "2")) {
    expect_error(run(list(max_iter = v)), "positive integer")
  }
  expect_error(run(list(accept_max_iter = NA)), "TRUE or FALSE")
  expect_error(run(list(compute_vcov = 1)), "TRUE or FALSE")
  expect_error(run(list(etastart = "")), "column")
  for (v in list(NA_real_, Inf, -Inf, NaN, "4")) {
    z$initial = v
    expect_error(dbreg(y ~ x, conn = con, data = z, family = poisson(), glm_control = ctl), "finite and numeric")
  }
  expect_equal(DBI::dbListTables(con), inventory)
})
