# Exhaustive fixest parity & regression test matrix for dbglm() and dbreg()
library(tinytest)
library(dbreg)
if (!requireNamespace("fixest", quietly = TRUE)) {
  exit_file("fixest not installed")
}
library(fixest)
fixest::setFixest_nthreads(1L)
old_opt = options(dbreg.threads = 2L)
on.exit(options(old_opt), add = TRUE)

set.seed(2026)

# ---------------------------------------------------------------------------
# 1. P0 #1: Discrete 0-FE HC1 & Cluster SEs in dbglm() vs fixest::feglm()
#    (Must NOT use compressed cell-clustered meat for row-level HC1!)
# ---------------------------------------------------------------------------
n <- 2000L
df_disc <- data.frame(
  x1 = sample(0:3, n, replace = TRUE),
  x2 = sample(c(0, 1), n, replace = TRUE),
  cl = rep(1:40, length.out = n)
)
df_disc$y_bin <- rbinom(n, 1L, 1 / (1 + exp(-(-0.4 + 0.35 * df_disc$x1 - 0.5 * df_disc$x2))))
df_disc$y_pois <- rpois(n, exp(0.2 + 0.3 * df_disc$x1 - 0.25 * df_disc$x2))
df_disc$y_gaus <- 1.5 + 0.8 * df_disc$x1 - 1.2 * df_disc$x2 + rnorm(n, 0, 2.0)

for (fam_spec in list(
  list(y = "y_bin", fam = binomial("logit")),
  list(y = "y_bin", fam = binomial("probit")),
  list(y = "y_bin", fam = binomial("cloglog")),
  list(y = "y_pois", fam = poisson("log")),
  list(y = "y_gaus", fam = gaussian("identity"))
)) {
  fml <- as.formula(paste(fam_spec$y, "~ x1 + x2"))
  for (v in list("iid", "hc1", ~cl)) {
    fx_v <- if (identical(v, "hc1")) "hetero" else v
    fx_ssc <- if (identical(v, "iid")) ssc(K.adj = FALSE) else ssc(K.adj = TRUE)
    fx <- feglm(fml, data = df_disc, family = fam_spec$fam, vcov = fx_v, ssc = fx_ssc, glm.tol = 1e-10)
    db <- dbglm(fml, data = df_disc, family = fam_spec$fam, vcov = v)
    expect_equal(as.numeric(coef(db)), as.numeric(coef(fx)), tolerance = 1e-6)
    expect_equal(as.numeric(sqrt(diag(vcov(db)))), as.numeric(se(fx)), tolerance = 1e-4)
    if (identical(v, "iid")) {
      # P0 #2: Exact row-level logLik, AIC, and deviance across compress / demean / moments
      ref_glm <- glm(fml, data = df_disc, family = fam_spec$fam)
      expect_equal(as.numeric(logLik(db)), as.numeric(logLik(ref_glm)), tolerance = 1e-5)
      expect_equal(AIC(db), AIC(ref_glm), tolerance = 1e-4)
      # P1: confint.dbglm matches normal (non-Gaussian) / t (Gaussian) intervals
      ci_db <- confint(db)
      ci_fx <- as.matrix(confint(fx))
      expect_equal(as.numeric(ci_db), as.numeric(ci_fx), tolerance = 1e-4)
    }
  }
}

# Explicit Poisson moments logLik / AIC parity vs stats::glm
glm_p <- glm(y_pois ~ x1 + x2, data = df_disc, family = poisson())
db_pm <- dbglm(y_pois ~ x1 + x2, data = df_disc, family = poisson(), strategy = "moments")
expect_equal(as.numeric(logLik(db_pm)), as.numeric(logLik(glm_p)), tolerance = 1e-6)
expect_equal(AIC(db_pm), AIC(glm_p), tolerance = 1e-5)

# ---------------------------------------------------------------------------
# 2. P0 #3: execute_1fe_moments_fast (m <= 6) with huge y scale vs 0/1 x
#    (Must NOT falsely drop small-scale regressor!)
# ---------------------------------------------------------------------------
df_scale <- data.frame(
  fe1 = rep(1:50, each = 40),
  x_bin = rep(c(0, 1), times = 1000)
)
df_scale$y <- 1e7 + 5e6 * sin(df_scale$fe1) + 2500 * df_scale$x_bin + rnorm(2000, 0, 1e6)
fx_sc <- feols(y ~ x_bin | fe1, data = df_scale, vcov = "iid")
db_sc <- dbreg(y ~ x_bin | fe1, data = df_scale, vcov = "iid")
expect_equal(length(db_sc$collin.var), 0L)
expect_equal(as.numeric(coef(db_sc)), as.numeric(coef(fx_sc)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(db_sc)))), as.numeric(se(fx_sc)), tolerance = 1e-5)

# ---------------------------------------------------------------------------
# 3. P0 #4: Rare-event non-separated panel under fixef_rm = "perfect_fit"
#    (Must NOT falsely drop valid rare-event rows!)
# ---------------------------------------------------------------------------
df_rare <- data.frame(
  u = rep(1:20, each = 100),
  t = rep(1:10, times = 200),
  x1 = rnorm(2000)
)
# Ensure every FE level has at least 1 event and 1 non-event, with some very small mu_i
df_rare$y <- rbinom(2000, 1L, plogis(-4.5 + 1.5 * df_rare$x1 + 0.5 * sin(df_rare$u)))
for (g in 1:20) {
  idx <- which(df_rare$u == g)
  if (sum(df_rare$y[idx]) == 0) df_rare$y[idx[1]] <- 1L
}
for (tt in 1:10) {
  idx <- which(df_rare$t == tt)
  if (sum(df_rare$y[idx]) == 0) df_rare$y[idx[1]] <- 1L
}
fx_rare <- feglm(y ~ x1 | u + t, data = df_rare, family = binomial("cloglog"), glm.tol = 1e-10)
db_rare <- dbglm(y ~ x1 | u + t, data = df_rare, family = binomial("cloglog"), fixef_rm = "perfect_fit")
expect_equal(nobs(db_rare), fx_rare$nobs)
expect_equal(as.numeric(coef(db_rare)), as.numeric(coef(fx_rare)), tolerance = 1e-5)

# ---------------------------------------------------------------------------
# 4. P0 #5: C++ encode_vector with factor NA / logical FE (no crash / UB)
# ---------------------------------------------------------------------------
df_na_fe <- data.frame(
  y = rnorm(200),
  x1 = rnorm(200),
  fe1 = factor(rep(1:10, each = 20)),
  fe2 = rep(c(TRUE, FALSE), times = 100)
)
df_na_fe$fe1[1:3] <- NA
db_na_ok <- dbreg(y ~ x1 | fe1 + fe2, data = df_na_fe, drop_missings = TRUE)
expect_equal(nobs(db_na_ok), 197)

# ---------------------------------------------------------------------------
# 5. P1: Intercept-only y ~ 1 cleanly rejected by formula parser (matching dbreg)
# ---------------------------------------------------------------------------
expect_error(dbglm(y_bin ~ 1, data = df_disc, family = binomial("logit")), "No regressors")

# ---------------------------------------------------------------------------
# Audit Round 1 Regression Tests
# ---------------------------------------------------------------------------

# 1. Reserved-word offset column ("offset") restored & used in predict.dbglm()
df_off = data.frame(
  y = rpois(200, lambda = exp(0.3 + 0.4 * rnorm(200))),
  x = rnorm(200),
  offset = rnorm(200, 0, 0.2)
)
fit_off = dbglm(y ~ x, data = df_off, family = poisson(), offset = "offset")
ref_off = stats::glm(y ~ x + offset(offset), data = df_off, family = poisson())
expect_equal(fit_off[["offset"]], "offset", info = "reserved-word offset name restored")
expect_equal(
  predict(fit_off, newdata = df_off[1:10, ], type = "link"),
  unname(predict(ref_off, newdata = df_off[1:10, ], type = "link")),
  tolerance = 1e-6,
  info = "predict.dbglm includes reserved-word offset"
)

# 2. logLik.dbglm() must NOT fall back to -0.5 * deviance for Poisson/Gaussian
fake_pois = fit_off
fake_pois[["loglik"]] = NA_real_
expect_true(is.na(as.numeric(logLik(fake_pois))), info = "Poisson logLik returns NA when unavailable")

# 3. Explicit strategy overrides and data_only = TRUE with moments
df_r1 = data.frame(
  y_pois = df_disc$y_pois,
  x1 = df_disc$x1,
  fe1 = rep(1:10, length.out = nrow(df_disc)),
  fe2 = rep(1:8, each = nrow(df_disc) / 8L)
)
expect_error(
  dbglm(y_pois ~ x1 | fe1, data = df_r1, family = poisson(), strategy = "moments"),
  "does not support fixed effects",
  info = "moments with FE errors clearly"
)
expect_error(
  dbglm(y_pois ~ x1, data = df_r1, family = gaussian(), strategy = "compress"),
  "requires an IID non-Gaussian GLM",
  info = "compress with Gaussian errors clearly"
)
expect_error(
  dbglm(y_pois ~ x1, data = df_r1, family = poisson(), strategy = "moments", data_only = TRUE),
  "data_only = TRUE is not supported",
  info = "moments with data_only errors clearly"
)
fit_dem = dbglm(y_pois ~ x1 | fe1, data = df_r1, family = poisson(), strategy = "demean")
expect_equal(fit_dem[["strategy"]], "demean", info = "explicit strategy='demean' does not silently compress")

# 4. dbglm_control() wired & null.deviance populated in strategy = "moments"
fit_mom = dbglm(
  y_pois ~ x1, data = df_r1, family = poisson(), strategy = "moments",
  control = dbglm_control(glm_tol = 1e-9, score_tol = 1e-9, step_max_halvings = 10L)
)
ref_mom = stats::glm(y_pois ~ x1, data = df_r1, family = poisson())
expect_true(is.finite(fit_mom[["null.deviance"]]), info = "moments populates null.deviance")
expect_equal(fit_mom[["null.deviance"]], ref_mom$null.deviance, tolerance = 1e-6, info = "moments null.deviance matches glm")

# 5. verbose = TRUE still uses fast paths on 2-FE DuckDB (no silent slowdown)
expect_message(
  dbreg(y_pois ~ x1 | fe1 + fe2, data = df_r1, strategy = "demean", verbose = TRUE),
  "cell-moments fast path",
  info = "verbose=TRUE uses cell-moments fast path when applicable"
)
expect_message(
  dbreg(y_pois ~ x1 | fe1 + fe2, data = df_r1, strategy = "demean", vcov = "hc1", verbose = TRUE),
  "local C\\+\\+ HDFE solver",
  info = "verbose=TRUE uses local C++ HDFE solver for HC1 2-FE"
)

# ---------------------------------------------------------------------------
# Audit Round 2 Regression Tests
# ---------------------------------------------------------------------------

# 1. Nested/redundant FEs (u nested in g) in C++ Schur-PCG solver
set.seed(2027)
n_nest = 600L
u_nest = sample(1:30, n_nest, replace = TRUE)
g_nest = (u_nest - 1L) %/% 5L + 1L
t_nest = sample(1:10, n_nest, replace = TRUE)
df_nest = data.frame(
  u = u_nest, t = t_nest, g = g_nest,
  x1 = rnorm(n_nest), x2 = rnorm(n_nest),
  w = runif(n_nest, 0.5, 3.0)
)
df_nest$y = 0.5 * df_nest$x1 - 0.35 * df_nest$x2 + sin(df_nest$u) + cos(df_nest$t) + rnorm(n_nest, 0, 0.5)
fit_nest = dbreg(y ~ x1 + x2 | u + t + g, data = df_nest, weights = "w", strategy = "demean", vcov = ~u)
ref_nest = fixest::feols(y ~ x1 + x2 | u + t + g, data = df_nest, weights = ~w, vcov = ~u, fixef.rm = "none")
expect_equal(unname(coef(fit_nest)), unname(coef(ref_nest)), tolerance = 1e-6, info = "Nested 3-FE weighted C++ Schur-PCG coefs")

# 2. FE-collinear regressor dropped in dbglm() and execute_cell_moments_fast()
df_fe_col = df_nest
df_fe_col$x_fe = 2.5 * df_fe_col$u - 1.3 * df_fe_col$t
df_fe_col$yp = rpois(n_nest, exp(0.2 + 0.3 * df_fe_col$x1))
fit_glm_col = dbglm(yp ~ x1 + x_fe | u + t, data = df_fe_col, family = poisson())
expect_true("x_fe" %in% fit_glm_col[["collin.var"]], info = "dbglm drops FE-collinear regressor")
expect_false("x_fe" %in% names(coef(fit_glm_col)), info = "FE-collinear regressor absent from dbglm coef")

df_cm_col = data.frame(
  fe1 = rep(1:10, each = 200),
  fe2 = rep(1:10, times = 200),
  x1 = rnorm(2000)
)
df_cm_col$x_fe = 3.0 * df_cm_col$fe1 - 2.0 * df_cm_col$fe2
df_cm_col$y = 0.5 * df_cm_col$x1 + df_cm_col$fe1 + rnorm(2000)
fit_cm_col = dbreg(y ~ x1 + x_fe | fe1 + fe2, data = df_cm_col, strategy = "demean")
expect_true("x_fe" %in% fit_cm_col[["collin.var"]], info = "cell-moments fast path drops FE-collinear regressor")

# 3. Weighted Gaussian logLik matches stats::glm()
df_wg = data.frame(x = rnorm(200), w = runif(200, 5, 15))
df_wg$y = 1.0 + 0.7 * df_wg$x + rnorm(200, 0, 1.5)
ref_wg = stats::glm(y ~ x, data = df_wg, family = gaussian(), weights = w)
fit_wg_cpp = dbglm(y ~ x, data = df_wg, family = gaussian(), weights = "w")
fit_wg_mom = dbglm(y ~ x, data = df_wg, family = gaussian(), weights = "w", strategy = "moments")
expect_equal(as.numeric(logLik(fit_wg_cpp)), as.numeric(logLik(ref_wg)), tolerance = 1e-6, info = "Weighted Gaussian logLik (C++)")
expect_equal(as.numeric(logLik(fit_wg_mom)), as.numeric(logLik(ref_wg)), tolerance = 1e-6, info = "Weighted Gaussian logLik (moments)")

# 4. Step-halving backtracking in execute_dbglm_sql_moments()
df_bad = data.frame(x = c(rep(0, 100), 100), y = c(rep(1, 100), 1000))
ref_bad = stats::glm(y ~ x, data = df_bad, family = poisson())
fit_bad = dbglm(y ~ x, data = df_bad, family = poisson(), strategy = "moments")
expect_true(fit_bad[["converged"]], info = "SQL moments step-halving converges on steep Poisson")
expect_equal(unname(coef(fit_bad)), unname(coef(ref_bad)), tolerance = 1e-4, info = "SQL moments step-halving matches glm")

# 5. Centered TSS check in execute_1fe_moments_fast() (high-mean regressor not falsely dropped)
df_hm = data.frame(fe1 = rep(1:20, each = 100))
df_hm$x = 1e4 + 100 * sin(df_hm$fe1) + rnorm(2000, 0, 0.01)
df_hm$y = 5.0 * df_hm$x + rnorm(2000, 0, 0.01)
fit_hm = dbreg(y ~ x | fe1, data = df_hm, strategy = "demean")
ref_hm = fixest::feols(y ~ x | fe1, data = df_hm, fixef.rm = "none")
expect_equal(unname(coef(fit_hm)), unname(coef(ref_hm)), tolerance = 1e-5, info = "1-FE moments does not drop high-mean regressor")

# 6. verbose = TRUE emits messages in dbglm()
expect_message(
  dbglm(y_pois ~ x1, data = df_r1, family = poisson(), strategy = "moments", verbose = TRUE),
  "\\[dbglm\\]",
  info = "dbglm verbose=TRUE emits diagnostic messages"
)

# 7. Constant non-zero regressor with FE is dropped cleanly in dbglm() & dbreg()
df_const = df_fe_col
df_const$c1 = 1.0
fit_const_p = dbglm(yp ~ x1 + c1 | u, data = df_const, family = poisson())
expect_true(fit_const_p[["converged"]], info = "Poisson with constant regressor + 1-FE converges")
expect_true("c1" %in% fit_const_p[["collin.var"]], info = "Poisson drops constant regressor with 1-FE")
expect_false("c1" %in% names(coef(fit_const_p)), info = "constant regressor absent from Poisson coef")

# 8. Single-cell 2-FE table does not error on stats::var() NA in execute_cell_moments_fast()
df_1cell = data.frame(fe1 = rep(1L, 1200L), fe2 = rep(1L, 1200L), x1 = rnorm(1200L))
df_1cell$y = 2.0 + 0.5 * df_1cell$x1 + rnorm(1200L)
fit_1cell = dbreg(y ~ x1 | fe1 + fe2, data = df_1cell, strategy = "demean")
ref_1cell = fixest::feols(y ~ x1 | fe1 + fe2, data = df_1cell, fixef.rm = "none")
expect_equal(unname(coef(fit_1cell)), unname(coef(ref_1cell)), tolerance = 1e-6, info = "1-cell 2-FE table matches fixest")

# 9. Balanced orthogonal regressor with 2-FE Poisson must converge FEs (not exit at it = 1)
g_bal = expand.grid(u = 1:10, t = 1:10, x = c(-1, 1))
g_bal$y = rpois(nrow(g_bal), exp(0.5 * sin(g_bal$u) + 0.8 * cos(g_bal$t)))
fit_bal = dbglm(y ~ x | u + t, data = g_bal, family = poisson(), ssc = "none")
ref_bal = fixest::fepois(y ~ x | u + t, data = g_bal, fixef.rm = "none", ssc = fixest::ssc(K.adj = FALSE, K.fixef = "full"))
expect_equal(fit_bal[["deviance"]], ref_bal[["deviance"]], tolerance = 1e-4, info = "Balanced 2-FE Poisson deviance matches fixest")
expect_equal(unname(sqrt(diag(vcov(fit_bal)))), unname(sqrt(diag(vcov(ref_bal)))), tolerance = 1e-4, info = "Balanced 2-FE Poisson SE matches fixest")

# 10. Constant non-power-of-2 regressor (0.3) dropped cleanly in dbreg_fe_demean_cpp
df_c03 = df_nest
df_c03$c03 = 0.3
fit_c03 = dbreg(y ~ x1 + c03 | u + t, data = df_c03, strategy = "demean", vcov = "hc1")
expect_true("c03" %in% fit_c03[["collin.var"]], info = "C++ HDFE solver drops constant 0.3 regressor")
expect_false("c03" %in% names(coef(fit_c03)), info = "constant 0.3 regressor absent from coef")

# 11. SQL Server sql_limit() does not wrap WITH CTE inside derived table
q_cte = "WITH base AS (SELECT 1 AS a) SELECT a FROM base"
q_lim = dbreg:::sql_limit(q_cte, 10L, "sqlserver")
expect_true(grepl("^WITH base AS \\(SELECT 1 AS a\\) SELECT TOP 10 a FROM base$", q_lim), info = "SQL Server sql_limit injects TOP into outer SELECT")
expect_true(
  grepl("^SELECT DISTINCT TOP 10 a, b FROM tbl$", dbreg:::sql_limit("SELECT DISTINCT a, b FROM tbl", 10L, "sqlserver")),
  info = "SQL Server sql_limit places TOP after DISTINCT"
)

# 12. High-offset regressor (Unix timestamp scale 1.7e9 + sd=100) is NOT falsely dropped
df_ts = df_nest
df_ts$ts = 1.7e9 + rnorm(nrow(df_ts), 0, 100)
df_ts$y_ts = 0.02 * (df_ts$ts - 1.7e9) + sin(df_ts$u) + cos(df_ts$t) + rnorm(nrow(df_ts))
fit_ts = dbreg(y_ts ~ ts | u + t, data = df_ts, strategy = "demean", vcov = "hc1")
ref_ts = fixest::feols(y_ts ~ ts | u + t, data = df_ts, vcov = "hetero", fixef.rm = "none")
expect_equal(unname(coef(fit_ts)), unname(coef(ref_ts)), tolerance = 1e-5, info = "High-offset Unix timestamp regressor kept and accurate")

# 13. High-offset integer regressor in 1-FE dbreg() triggers has_extreme_offset and is NOT dropped
df_its = data.frame(u = rep(1:10, each = 100L), x_int = as.integer(1700000000L + round(rnorm(1000L, 0, 100))), x_n = rnorm(1000L))
df_its$y = 0.01 * (df_its$x_int - 1700000000) + 0.5 * df_its$x_n + sin(df_its$u) + rnorm(1000L)
fit_its = dbreg(y ~ x_int + x_n | u, data = df_its, strategy = "demean")
ref_its = fixest::feols(y ~ x_int + x_n | u, data = df_its, fixef.rm = "none")
expect_equal(unname(coef(fit_its)), unname(coef(ref_its)), tolerance = 1e-5, info = "High-offset integer regressor kept in 1-FE dbreg")

# 14. Sorted high-offset 1-FE table where first 256 rows are constant falls back cleanly
df_sort_ho = data.frame(
  u = c(rep(1L, 300L), rep(2:10, each = 100L)),
  x1 = c(rep(1e8, 300L), 1e8 + rnorm(900L)),
  x2 = rnorm(1200L)
)
df_sort_ho$y = 2.0 * (df_sort_ho$x1 - 1e8) - 1.2 * df_sort_ho$x2 + sin(df_sort_ho$u) + rnorm(1200L)
fit_sort_ho = dbreg(y ~ x1 + x2 | u, data = df_sort_ho, strategy = "demean")
ref_sort_ho = fixest::feols(y ~ x1 + x2 | u, data = df_sort_ho, fixef.rm = "none")
expect_equal(unname(coef(fit_sort_ho)), unname(coef(ref_sort_ho)), tolerance = 1e-5, info = "Sorted high-offset 1-FE falls back cleanly")

# 15. Weighted high-offset 1-FE and 2-FE cell-moments fall back cleanly
df_sort_ho$w = runif(nrow(df_sort_ho), 0.5, 2.5)
fit_sort_how = dbreg(y ~ x1 + x2 | u, data = df_sort_ho, weights = "w", strategy = "demean")
ref_sort_how = fixest::feols(y ~ x1 + x2 | u, data = df_sort_ho, weights = ~w, fixef.rm = "none")
expect_equal(unname(coef(fit_sort_how)), unname(coef(ref_sort_how)), tolerance = 1e-5, info = "Weighted sorted high-offset 1-FE falls back cleanly")
