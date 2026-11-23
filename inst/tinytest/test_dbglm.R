library(tinytest)
library(dbreg)
library(fixest)

set.seed(42)

# 1. Two-way FE Poisson (repeated cells -> compress strategy) vs fixest::fepois
n <- 2000L
unit_id <- sample(1:20, n, replace = TRUE)
period_id <- sample(1:5, n, replace = TRUE)
x1 <- ((unit_id * 3L + period_id) %% 7L) * 0.2
x2 <- ((unit_id + period_id * 2L) %% 4L) * 0.5
mu <- exp(0.3 + 0.4 * x1 - 0.25 * x2 + 0.2 * sin(unit_id) - 0.1 * cos(period_id))
y <- rpois(n, mu)
df_pois <- data.frame(y = y, x1 = x1, x2 = x2, unit_id = unit_id, period_id = period_id)

fit_fx_pois <- fepois(
  y ~ x1 + x2 | unit_id + period_id,
  data = df_pois,
  vcov = "iid",
  ssc = ssc(K.fixef = "full", K.adj = FALSE),
  fixef.rm = "none"
)
fit_db_pois <- dbglm(
  y ~ x1 + x2 | unit_id + period_id,
  data = df_pois,
  family = poisson(),
  vcov = "iid",
  ssc = list(K.adj = FALSE, K.fixef = "full"),
  fixef_rm = "none"
)

expect_equal(as.numeric(coef(fit_db_pois)), as.numeric(coef(fit_fx_pois)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(fit_db_pois)))), as.numeric(se(fit_fx_pois)), tolerance = 1e-5)
expect_equal(nobs(fit_db_pois), nrow(df_pois))
expect_equal(fit_db_pois$strategy, "compress")

# 2. Continuous two-way FE Poisson (row-level demean strategy) with IID, HC1, and Cluster SEs
df_cont <- data.frame(
  unit_id = rep(1:40, each = 25),
  period_id = rep(1:25, times = 40),
  x1 = rnorm(1000),
  x2 = rnorm(1000)
)
df_cont$y <- rpois(1000, exp(0.5 + 0.3 * df_cont$x1 - 0.4 * df_cont$x2 + 0.3 * sin(df_cont$unit_id) + 0.2 * cos(df_cont$period_id)))

for (v in list("iid", "hc1", ~unit_id)) {
  fx_v <- if (identical(v, "hc1")) "hetero" else v
  fx_m <- fepois(y ~ x1 + x2 | unit_id + period_id, data = df_cont, vcov = fx_v, fixef.rm = "none")
  db_m <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_cont, family = "poisson", vcov = v, fixef_rm = "none")
  expect_equal(as.numeric(coef(db_m)), as.numeric(coef(fx_m)), tolerance = 1e-6)
  expect_equal(as.numeric(sqrt(diag(vcov(db_m)))), as.numeric(se(fx_m)), tolerance = 1e-4)
}

# 3. 0-FE Binomial Logit (both compress and moments strategies) vs stats::glm
df_bin <- data.frame(
  x1 = sample(0:4, 3000, replace = TRUE),
  x2 = sample(c(0, 1), 3000, replace = TRUE)
)
p_bin <- 1 / (1 + exp(-(-0.5 + 0.35 * df_bin$x1 - 0.6 * df_bin$x2)))
df_bin$y <- rbinom(3000, 1, p_bin)

fit_glm_bin <- glm(y ~ x1 + x2, data = df_bin, family = binomial())
fit_db_bin_comp <- dbglm(y ~ x1 + x2, data = df_bin, family = binomial(), strategy = "compress")
fit_db_bin_mom <- dbglm(y ~ x1 + x2, data = df_bin, family = binomial(), strategy = "moments")

expect_equal(as.numeric(coef(fit_db_bin_comp)), as.numeric(coef(fit_glm_bin)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(fit_db_bin_comp)))), as.numeric(sqrt(diag(vcov(fit_glm_bin)))), tolerance = 1e-5)
expect_equal(as.numeric(coef(fit_db_bin_mom)), as.numeric(coef(fit_glm_bin)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(fit_db_bin_mom)))), as.numeric(sqrt(diag(vcov(fit_glm_bin)))), tolerance = 1e-5)

# 4. Gaussian family with FE vs dbreg()
fit_ols_reg <- dbreg(y ~ x1 + x2 | unit_id + period_id, data = df_cont)
fit_ols_glm <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_cont, family = gaussian())
expect_equal(as.numeric(coef(fit_ols_glm)), as.numeric(coef(fit_ols_reg)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(fit_ols_glm)))), as.numeric(sqrt(diag(vcov(fit_ols_reg)))), tolerance = 1e-5)

# 5. Separation trimming (fixef_rm = "perfect_fit") when a unit has all-zero counts
df_sep <- df_cont
df_sep$y[df_sep$unit_id == 1L] <- 0L
fit_fx_sep <- suppressMessages(fepois(y ~ x1 + x2 | unit_id + period_id, data = df_sep))
fit_db_sep <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_sep, family = poisson(), fixef_rm = "perfect_fit")
expect_equal(as.numeric(coef(fit_db_sep)), as.numeric(coef(fit_fx_sep)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(fit_db_sep)))), as.numeric(se(fit_fx_sep)), tolerance = 1e-4)

# 6. Weights and offset in Poisson FE
df_cont$w <- runif(nrow(df_cont), 0.5, 2.0)
df_cont$off <- rnorm(nrow(df_cont), 0, 0.2)
fit_fx_wo <- fepois(y ~ x1 + x2 | unit_id + period_id, data = df_cont, weights = ~w, offset = ~off, fixef.rm = "none")
fit_db_wo <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_cont, family = poisson(), weights = "w", offset = "off", fixef_rm = "none")
expect_equal(as.numeric(coef(fit_db_wo)), as.numeric(coef(fit_fx_wo)), tolerance = 1e-6)
expect_equal(as.numeric(sqrt(diag(vcov(fit_db_wo)))), as.numeric(se(fit_fx_wo)), tolerance = 1e-4)

# 7. Binomial Probit and Cloglog (0-FE compress + moments vs stats::glm)
for (lnk in c("logit", "probit", "cloglog")) {
  fam <- binomial(link = lnk)
  ref_g <- glm(y ~ x1 + x2, data = df_bin, family = fam)
  db_comp <- dbglm(y ~ x1 + x2, data = df_bin, family = fam, strategy = "compress")
  db_mom <- dbglm(y ~ x1 + x2, data = df_bin, family = fam, strategy = "moments")

  expect_equal(as.numeric(coef(db_comp)), as.numeric(coef(ref_g)), tolerance = 1e-6)
  expect_equal(as.numeric(sqrt(diag(vcov(db_comp)))), as.numeric(sqrt(diag(vcov(ref_g)))), tolerance = 1e-5)
  expect_equal(as.numeric(coef(db_mom)), as.numeric(coef(ref_g)), tolerance = 1e-6)
  expect_equal(as.numeric(sqrt(diag(vcov(db_mom)))), as.numeric(sqrt(diag(vcov(ref_g)))), tolerance = 1e-5)

  # Exact logLik, AIC, BIC, and link/response predictions
  expect_equal(as.numeric(logLik(db_comp)), as.numeric(logLik(ref_g)), tolerance = 1e-6)
  expect_equal(AIC(db_comp), AIC(ref_g), tolerance = 1e-5)
  expect_equal(BIC(db_comp), BIC(ref_g), tolerance = 1e-5)
  expect_equal(predict(db_comp, newdata = df_bin[1:20, ], type = "link"),
               as.numeric(predict(ref_g, newdata = df_bin[1:20, ], type = "link")), tolerance = 1e-6)
  expect_equal(predict(db_comp, newdata = df_bin[1:20, ], type = "response"),
               as.numeric(predict(ref_g, newdata = df_bin[1:20, ], type = "response")), tolerance = 1e-6)
}

# 8. Two-way FE Binomial Logit, Probit, and Cloglog vs fixest::feglm (row-level demean)
df_bin_fe <- data.frame(
  unit_id = rep(1:20, each = 40),
  period_id = rep(1:10, times = 80),
  x1 = rnorm(800),
  x2 = rnorm(800)
)
eta_fe <- 0.4 * df_bin_fe$x1 - 0.35 * df_bin_fe$x2 + 0.3 * sin(df_bin_fe$unit_id) - 0.2 * cos(df_bin_fe$period_id)
df_bin_fe$y <- rbinom(800, 1, 1 / (1 + exp(-eta_fe)))

for (lnk in c("logit", "probit", "cloglog")) {
  fam <- binomial(link = lnk)
  fx_fe <- feglm(y ~ x1 + x2 | unit_id + period_id, data = df_bin_fe, family = fam, fixef.rm = "none", glm.tol = 1e-10)
  db_fe <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_bin_fe, family = fam, fixef_rm = "none")
  expect_equal(as.numeric(coef(db_fe)), as.numeric(coef(fx_fe)), tolerance = 1e-5)
  expect_equal(as.numeric(sqrt(diag(vcov(db_fe)))), as.numeric(se(fx_fe)), tolerance = 1e-4)
  expect_equal(as.numeric(logLik(db_fe)), as.numeric(logLik(fx_fe)), tolerance = 1e-5)
}

# 9. S3 methods: print, summary, tidy, glance (no warnings, correct labels)
expect_silent(out_txt <- capture.output(print(fit_db_pois)))
expect_true(any(grepl("GLM estimation", out_txt)))
expect_true(any(grepl("z value", out_txt)))
expect_true(any(grepl("Deviance:", out_txt)))

sum_obj <- summary(fit_db_pois)
expect_inherits(sum_obj, "dbglm")

td <- tidy(fit_db_pois, conf.int = TRUE)
expect_equal(nrow(td), 2L)
expect_true(all(c("term", "estimate", "std.error", "conf.low", "conf.high") %in% names(td)))

expect_silent(gl <- glance(fit_db_pois))
expect_equal(nrow(gl), 1L)
expect_true(all(c("deviance", "null.deviance", "logLik", "AIC", "BIC", "nobs", "converged") %in% names(gl)))


