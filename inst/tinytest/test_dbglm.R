library(tinytest)
library(dbreg)
if (!requireNamespace("fixest", quietly = TRUE)) {
  exit_file("fixest not installed")
}
library(fixest)
fixest::setFixest_nthreads(1L)
old_opt = options(dbreg.threads = 2L)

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
  fx_v = if (identical(v, "hc1")) "hetero" else v
  fx_m = fepois(y ~ x1 + x2 | unit_id + period_id, data = df_cont, vcov = fx_v, fixef.rm = "none")
  db_m = dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_cont, family = "poisson", vcov = v, ssc = "nested", fixef_rm = "none")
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

# 10. moments strategy with HC1 and Cluster SEs across logit, probit, cloglog, poisson
df_bin$cl <- rep(1:30, length.out = nrow(df_bin))
for (lnk in c("logit", "probit", "cloglog")) {
  fam <- binomial(link = lnk)
  fx_hc1 <- feglm(y ~ x1 + x2, data = df_bin, family = fam, vcov = "hetero")
  db_hc1 <- dbglm(y ~ x1 + x2, data = df_bin, family = fam, strategy = "moments", vcov = "hc1")
  expect_equal(as.numeric(coef(db_hc1)), as.numeric(coef(fx_hc1)), tolerance = 1e-6)
  expect_equal(as.numeric(sqrt(diag(vcov(db_hc1)))), as.numeric(se(fx_hc1)), tolerance = 1e-4)

  fx_cl <- feglm(y ~ x1 + x2, data = df_bin, family = fam, vcov = ~cl)
  db_cl <- dbglm(y ~ x1 + x2, data = df_bin, family = fam, strategy = "moments", vcov = ~cl)
  expect_equal(as.numeric(sqrt(diag(vcov(db_cl)))), as.numeric(se(fx_cl)), tolerance = 1e-4)
}

# 11. 2-FE Binomial HC1 & Cluster SEs
for (lnk in c("logit", "probit", "cloglog")) {
  fam <- binomial(link = lnk)
  fx_hc1 <- feglm(y ~ x1 + x2 | unit_id + period_id, data = df_bin_fe, family = fam, vcov = "hetero", fixef.rm = "none", glm.tol = 1e-10)
  db_hc1 <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_bin_fe, family = fam, vcov = "hc1", fixef_rm = "none")
  expect_equal(as.numeric(sqrt(diag(vcov(db_hc1)))), as.numeric(se(fx_hc1)), tolerance = 1e-4)

  fx_cl = feglm(y ~ x1 + x2 | unit_id + period_id, data = df_bin_fe, family = fam, vcov = ~unit_id, fixef.rm = "none", glm.tol = 1e-10)
  db_cl = dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_bin_fe, family = fam, vcov = ~unit_id, ssc = "nested", fixef_rm = "none")
  expect_equal(as.numeric(sqrt(diag(vcov(db_cl)))), as.numeric(se(fx_cl)), tolerance = 1e-4)
}

# 12. Collinearity detection, NA handling, factors/interactions, sql_only & data_only
df_edge <- df_bin
df_edge$x_collin <- 2 * df_edge$x1 - df_edge$x2
df_edge$grp <- factor(rep(c("a", "b", "c"), length.out = nrow(df_edge)))
df_edge$y[1:5] <- NA
df_edge$x1[6:10] <- NA

fx_edge <- suppressMessages(feglm(y ~ x1 + x2 + x_collin + grp, data = df_edge, family = binomial("logit")))
db_edge <- dbglm(y ~ x1 + x2 + x_collin + grp, data = df_edge, family = binomial("logit"), drop_missings = TRUE)
expect_equal(nobs(db_edge), fx_edge$nobs)
expect_true("x_collin" %in% db_edge$collin.var)
expect_equal(as.numeric(coef(db_edge)), as.numeric(coef(fx_edge)), tolerance = 1e-6)

sql_str <- dbglm(y ~ x1 + x2, data = df_bin, family = binomial("logit"), sql_only = TRUE)
expect_true(is.character(sql_str) && nzchar(sql_str))
comp_df <- dbglm(y ~ x1 + x2, data = df_bin, family = binomial("logit"), data_only = TRUE)
expect_true(is.data.frame(comp_df) && nrow(comp_df) < nrow(df_bin))

# 13. Binomial separation trimming (both all-0 and all-1 FE groups)
df_bsep <- df_bin_fe
df_bsep$y[df_bsep$unit_id == 1L] <- 0
df_bsep$y[df_bsep$unit_id == 2L] <- 1
fx_bsep <- suppressMessages(feglm(y ~ x1 + x2 | unit_id + period_id, data = df_bsep, family = binomial("cloglog"), glm.tol = 1e-10))
db_bsep <- dbglm(y ~ x1 + x2 | unit_id + period_id, data = df_bsep, family = binomial("cloglog"), fixef_rm = "perfect_fit")
expect_equal(nobs(db_bsep), fx_bsep$nobs)
expect_equal(as.numeric(coef(db_bsep)), as.numeric(coef(fx_bsep)), tolerance = 1e-5)

# 14. Binomial models with moderate/large offsets (null.deviance + convergence)
set.seed(14)
df_off <- data.frame(
  x = rnorm(200),
  off_p = 8.0,
  off_c = 5.0,
  y = rbinom(200, 1, 0.5)
)
for (cfg in list(list(fam = binomial("probit"), off = "off_p"), list(fam = binomial("cloglog"), off = "off_c"))) {
  g_ref <- glm(y ~ x + offset(df_off[[cfg$off]]), data = df_off, family = cfg$fam)
  g_db <- dbglm(y ~ x, data = df_off, family = cfg$fam, offset = cfg$off, strategy = "demean")
  expect_true(g_db$converged)
  expect_equal(as.numeric(coef(g_db)), as.numeric(coef(g_ref)), tolerance = 1e-5)
  expect_equal(g_db$null.deviance, g_ref$null.deviance, tolerance = 1e-4)
}

# 15. predict.dbglm() on 1-row newdata with non-syntactic factor column name
df_ns <- data.frame(y = rpois(60, 3), "my.grp" = rep(c("A", "B", "C"), 20), check.names = FALSE)
fit_ns <- dbglm(y ~ my.grp, data = df_ns, family = poisson())
expect_true("my.grp" %in% names(fit_ns$factor_levels))
pred_ns <- predict(fit_ns, newdata = data.frame("my.grp" = "A", check.names = FALSE), type = "response")
expect_true(is.numeric(pred_ns) && length(pred_ns) == 1L && is.finite(pred_ns))

# 16. Sparse continuous:factor interactions + multi-way FE + clustered cloglog (GH #1)
set.seed(16)
n16 <- 6000L
S16 <- factor(sprintf("s%02d", sample.int(8L, n16, replace = TRUE)))
T16 <- factor(sample.int(4L, n16, replace = TRUE))
cl16 <- sample.int(30L, n16, replace = TRUE)
G16 <- factor(paste0(cl16, "_", sample.int(3L, n16, replace = TRUE)))
A16 <- factor(sample.int(3L, n16, replace = TRUE))
B16 <- factor(sample(0:1, n16, replace = TRUE))
X1_16 <- rnorm(n16)
X2_16 <- rnorm(n16)
eta16 <- -2.2 + 0.3 * X1_16 - 0.2 * X2_16 + 0.3 * sin(as.integer(G16)) + 0.2 * cos(as.integer(S16))
df16 <- data.frame(
  Y = rbinom(n16, 1, 1 - exp(-exp(eta16))),
  X1 = X1_16, X2 = X2_16, S = S16, T = T16, G = G16, A = A16, B = B16, cl = cl16
)
fx16 <- suppressMessages(feglm(
  Y ~ X1:S + X2:S | T + G + S + A + B, data = df16,
  family = binomial("cloglog"), vcov = ~cl, glm.tol = 1e-9,
  ssc = ssc(K.adj = FALSE, K.fixef = "full")
))
db16 <- dbglm(
  Y ~ X1:S + X2:S | T + G + S + A + B, data = df16,
  family = binomial("cloglog"), vcov = ~cl, fixef_rm = "perfect_fit",
  tol = 1e-9, ssc = list(K.adj = FALSE, K.fixef = "full")
)
expect_true(db16$converged)
expect_equal(nobs(db16), fx16$nobs)
expect_equal(db16$deviance, fx16$deviance, tolerance = 1e-5)
expect_equal(as.numeric(coef(db16)), as.numeric(coef(fx16)), tolerance = 1e-5)
expect_equal(as.numeric(sqrt(diag(vcov(db16)))), as.numeric(sqrt(diag(vcov(fx16)))), tolerance = 1e-4)

options(old_opt)



