# Self-contained regression tests for API alignment, decoupling, and correctness fixes
library(tinytest)
library(dbreg)

set.seed(2026)

# 1. dbreg() accepts vcov = "hetero" and formula weights = ~w
df = data.frame(
  y = rnorm(200),
  x1 = rnorm(200),
  x2 = rnorm(200),
  w = runif(200, 0.5, 2.0),
  fe1 = sample(1:10, 200, TRUE),
  fe2 = sample(1:5, 200, TRUE)
)
m_hc1 = dbreg(y ~ x1 + x2 | fe1, data = df, weights = "w", vcov = "hc1")
m_het = dbreg(y ~ x1 + x2 | fe1, data = df, weights = ~w, vcov = "hetero")
expect_equal(coef(m_het), coef(m_hc1), tolerance = 1e-12)
expect_equal(vcov(m_het), vcov(m_hc1), tolerance = 1e-12)
expect_identical(summary(m_het), m_het)

# 2. Formula weights / offset reject transformed or invalid formulas instead of silently stripping
expect_error(dbreg(y ~ x1, data = df, weights = ~log(w)), "not supported")
expect_error(dbglm(abs(y) ~ x1, data = df, family = poisson()), "not supported")
expect_error(dbglm(y ~ x1, data = df, family = gaussian(), offset = ~log(w)), "not supported")
expect_error(dbglm(y ~ x1, data = df, family = gaussian(), offset = ~1), "single column")
expect_error(dbglm(y ~ x1, data = df, family = gaussian(), fixef.rm = "perfect_fit"), "Unused argument")
expect_error(dbglm_control(glm.tol = 1e-10), "Unused control argument")

# 3. Decoupling: setting options(dbreg.ap_tol = 1e-8) does NOT disable local C++ solver
old_op = options(dbreg.ap_tol = 1e-8)
expect_message(
  dbreg(y ~ x1 + x2 | fe1 + fe2, data = df, strategy = "demean", verbose = TRUE),
  "Using local C\\+\\+ HDFE solver"
)
options(old_op)

# 4. compress prefix-regex collision (regressor `f` vs FE `firm`)
df_pref = data.frame(y = rnorm(40), f = rep(0:1, 20), firm = rep(c("A", "B", "C", "D"), each = 10))
m_pref = dbreg(y ~ f | firm, data = df_pref, strategy = "compress")
expect_identical(names(coef(m_pref, fe = FALSE)), "f")

# 5. mundlak with collinear regressor does not crash coef() / print()
df_mun = data.frame(y = rnorm(40), x1 = rep(1:5, 8), x2 = rep(1:5, 8), g = rep(1:4, each = 10))
m_mun = dbreg(y ~ x1 + x2 | g, data = df_mun, strategy = "mundlak")
expect_identical(names(coef(m_mun)), "x1")
expect_true("x2" %in% m_mun[["collin.var"]])

# 6. Response domain validation in dbglm()
df_dom = data.frame(y_neg = c(-1, 0, 1, 2), y_big = c(0, 0.5, 1, 2), x = c(1, 2, 3, 4))
expect_error(dbglm(y_neg ~ x, data = df_dom, family = poisson()), "non-negative")
expect_error(dbglm(y_big ~ x, data = df_dom, family = binomial()), "\\[0, 1\\]")
expect_error(dbglm(y_neg ~ x, data = df_dom, family = poisson(), strategy = "moments"), "non-negative")
expect_error(dbglm(y_big ~ x, data = df_dom, family = binomial(), strategy = "moments"), "\\[0, 1\\]")

# 7. Fractional Binomial deviance & null.deviance match stats::glm in compress & moments
df_frac = data.frame(
  x = rep(c(0, 1, 2, 3), each = 5),
  w = rep(c(10, 20, 15, 25), each = 5)
)
df_frac$y = rbinom(nrow(df_frac), df_frac$w, plogis(-0.5 + 0.4 * df_frac$x)) / df_frac$w
ref_frac = suppressWarnings(glm(y ~ x, data = df_frac, family = binomial(), weights = w))
m_frac_comp = dbglm(y ~ x, data = df_frac, family = binomial(), weights = "w", strategy = "compress")
m_frac_mom = dbglm(y ~ x, data = df_frac, family = binomial(), weights = "w", strategy = "moments")
expect_equal(m_frac_comp[["deviance"]], ref_frac[["deviance"]], tolerance = 1e-6)
expect_equal(m_frac_comp[["null.deviance"]], ref_frac[["null.deviance"]], tolerance = 1e-6)
expect_equal(m_frac_mom[["deviance"]], ref_frac[["deviance"]], tolerance = 1e-6)
expect_equal(m_frac_mom[["null.deviance"]], ref_frac[["null.deviance"]], tolerance = 1e-6)

# 8. C++ null.deviance with offset matches stats::glm
df_off = data.frame(
  x = rnorm(200),
  off = rnorm(200, 0, 1.5)
)
df_off$y_p = rpois(200, exp(0.2 + 0.5 * df_off$x + df_off$off))
df_off$y_b = rbinom(200, 1L, plogis(-0.3 + 0.6 * df_off$x + df_off$off))
ref_p = glm(y_p ~ x + offset(off), data = df_off, family = poisson())
m_p = dbglm(y_p ~ x, data = df_off, family = poisson(), offset = "off")
expect_equal(m_p[["null.deviance"]], ref_p[["null.deviance"]], tolerance = 1e-6)
ref_b = glm(y_b ~ x + offset(off), data = df_off, family = binomial())
m_b = dbglm(y_b ~ x, data = df_off, family = binomial(), offset = "off")
expect_equal(m_b[["null.deviance"]], ref_b[["null.deviance"]], tolerance = 1e-6)

# 9. predict.dbglm(): missing offset errors, NA row preserves alignment, single-row factor works
expect_error(predict(m_p, newdata = data.frame(x = c(0, 1))), "Offset column 'off' not found")
nd_na = data.frame(x = c(NA, 0, 1), off = c(10, 0, 2))
pr_na = predict(m_p, newdata = nd_na)
expect_equal(length(pr_na), 3L)
expect_true(is.na(pr_na[1L]))
expect_equal(pr_na[2:3], unname(predict(ref_p, newdata = nd_na[2:3, ])), tolerance = 1e-6)

df_fac = data.frame(y = rpois(60, 3), grp = rep(c("a", "b", "c"), 20), x = rnorm(60))
m_fac = dbglm(y ~ grp + x, data = df_fac, family = poisson())
ref_fac = glm(y ~ grp + x, data = df_fac, family = poisson())
nd_one = data.frame(grp = "b", x = 0.5)
expect_equal(predict(m_fac, newdata = nd_one), unname(predict(ref_fac, newdata = nd_one)), tolerance = 1e-6)

# 10. gof() S3 dispatch works on dbglm without warning
g_glm = gof(m_fac)
expect_true(all(c("deviance", "null.deviance", "logLik", "AIC", "BIC") %in% names(g_glm)))
expect_true(all(is.finite(g_glm)))

# 11. SQLite compress integer division regression test
if (requireNamespace("RSQLite", quietly = TRUE)) {
  con_sq = DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  df_int = data.frame(y = c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 0L), x = c(0L, 0L, 0L, 0L, 1L, 1L, 1L, 1L))
  DBI::dbWriteTable(con_sq, "t_int", df_int)
  m_sq = dbreg(y ~ x, conn = con_sq, table = "t_int", strategy = "compress")
  expect_equal(unname(coef(m_sq)), unname(coef(lm(y ~ x, data = df_int))), tolerance = 1e-12)
  DBI::dbDisconnect(con_sq)
}
