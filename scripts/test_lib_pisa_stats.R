#!/usr/bin/env Rscript
# ==============================================================================
# scripts/test_lib_pisa_stats.R
# Rigorous unit tests + runtime benchmark for scripts/lib_pisa_stats.R
# Verifies every function against exact base R lm() / glm() and manual
# Rubin's Rules + Fay-BRR formulas.
# ==============================================================================

source("scripts/lib_pisa_stats.R")
options(warn = 2)

assert_close <- function(a, b, tol = 1e-10, label = "") {
  diff_val <- max(abs(a - b), na.rm = TRUE)
  if (is.na(diff_val) || diff_val > tol) {
    stop(sprintf("FAIL [%s]: max abs diff = %.3e (tol = %.1e)", label, diff_val, tol))
  }
  cat(sprintf("  PASS [%-42s] max_diff = %.2e\n", label, diff_val))
}

set.seed(202501)

# ------------------------------------------------------------------------------
# Generate synthetic clustered PISA-like dataset (N = 1,200, 60 schools + 3 singletons)
# ------------------------------------------------------------------------------
n_sch <- 60L
n_per_sch <- 20L
n_main <- n_sch * n_per_sch
n_sing <- 3L
N <- n_main + n_sing

sch_id <- c(rep(seq_len(n_sch), each = n_per_sch), seq(n_sch + 1L, n_sch + n_sing))
cnt_id <- ifelse(sch_id <= 30L, "AAA", "BBB")
sch_fe <- rnorm(n_sch + n_sing, 0, 25)[sch_id]

escs <- rnorm(N, 0, 1)
male <- rbinom(N, 1, 0.5)
srl <- 0.3 * escs + rnorm(N, 0, 1)
ai_qual <- 0.4 * escs + 0.3 * srl + rnorm(N, 0, 1)

# Binary group (e.g. High vs Low ESCS) and binary outcome (Augmentation-Dominant)
grp <- as.integer(escs > median(escs))
p_bin <- plogis(-0.3 + 0.6 * ai_qual + 0.5 * srl + 0.2 * male + 0.4 * grp)
y_bin <- rbinom(N, 1, p_bin)

# Generate 10 PVs for outcome SCIE and 10 PVs for prior knowledge CPPK
dt <- data.table(
  CNT = cnt_id,
  CNTSCHID = sch_id,
  escs = escs,
  male = male,
  srl = srl,
  ai_qual = ai_qual,
  grp = grp,
  y_bin = y_bin
)

true_cppk <- 500 + 30 * escs + 0.5 * sch_fe + rnorm(N, 0, 40)
true_scie <- 480 + 18 * ai_qual + 12 * escs - 5 * male + 0.35 * (true_cppk - 500) + sch_fe + rnorm(N, 0, 35)
for (m in 1:10) {
  dt[, (paste0("PV", m, "CPPK")) := true_cppk + rnorm(N, 0, 15)]
  dt[, (paste0("PV", m, "SCIE")) := true_scie + rnorm(N, 0, 20)]
}

# Main weight + 80 Fay-BRR (k = 0.5) school-clustered replicate weights
w_sch <- runif(n_sch + n_sing, 5, 25)
dt[, W_FSTUWT := w_sch[CNTSCHID] * runif(N, 0.8, 1.2)]
for (r in 1:80) {
  # Fay-BRR multiplies each school cluster by 0.5 or 1.5
  fay_mult <- ifelse(rbinom(n_sch + n_sing, 1, 0.5) == 1L, 1.5, 0.5)
  dt[, (paste0("W_FSTURWT", r)) := W_FSTUWT * fay_mult[CNTSCHID]]
}

# Inject a few NAs to test missing-value handling
dt[c(5L, 50L), ai_qual := NA_real_]
dt[10L, PV1SCIE := NA_real_]

cat("=== Test 1: pisa_brr_mean ===\n")
res_m <- pisa_brr_mean(dt, "ai_qual")
sub1 <- dt[!is.na(ai_qual)]
th0 <- weighted.mean(sub1$ai_qual, sub1$W_FSTUWT)
thr <- vapply(1:80, function(r) weighted.mean(sub1$ai_qual, sub1[[paste0("W_FSTURWT", r)]]), numeric(1))
se_manual <- sqrt(mean((thr - th0)^2) / (1 - 0.5)^2)
assert_close(res_m$mean, th0, 1e-12, "pisa_brr_mean point estimate")
assert_close(res_m$se, se_manual, 1e-12, "pisa_brr_mean Fay-BRR SE")

# Grouped + senate-scaled check
res_m_by <- pisa_brr_mean(dt, "ai_qual", by = "CNT")
stopifnot(nrow(res_m_by) == 2L)
res_m_sen <- pisa_brr_mean(dt, "ai_qual", senate_cnt_col = "CNT")
stopifnot(abs(res_m_sen$sum_w - 10000) < 1e-6)
# Test SENWT + W_FSTURWT auto-scaling guard (simulate 10x population weight difference across CNT)
dt[, SENWT := W_FSTUWT * (5000 / sum(W_FSTUWT)), by = CNT]
res_m_senwt_auto <- pisa_brr_mean(dt, "ai_qual", w_col = "SENWT", rep_prefix = "W_FSTURWT")
sub1_s <- dt[!is.na(ai_qual)]
th0_s <- weighted.mean(sub1_s$ai_qual, sub1_s$SENWT)
thr_s <- vapply(1:80, function(r) weighted.mean(sub1_s$ai_qual, sub1_s[[paste0("W_FSTURWT", r)]] * (sub1_s$SENWT / sub1_s$W_FSTUWT)), numeric(1))
se_s_man <- sqrt(mean((thr_s - th0_s)^2) / 0.25)
assert_close(res_m_senwt_auto$mean, th0_s, 1e-12, "SENWT auto-scale mean vs manual")
assert_close(res_m_senwt_auto$se, se_s_man, 1e-12, "SENWT auto-scale SE vs manual")

cat("\n=== Test 2: pisa_pv_brr_fe (Within-School FE + 10 PVs + 80 Fay-BRR) ===\n")
x_cols <- c("ai_qual", "escs", "male")
res_fe <- pisa_pv_brr_fe(dt, "SCIE", x_cols, fe_col = "CNTSCHID")

# Exact manual verification via base R lm(y ~ x + factor(CNTSCHID))
pv_cols <- paste0("PV", 1:10, "SCIE")
keep <- complete.cases(dt[, c(pv_cols, x_cols, "W_FSTUWT", "CNTSCHID"), with = FALSE])
sub_fe <- dt[keep]
cnt_fe <- sub_fe[, .N, by = CNTSCHID]
sub_fe <- sub_fe[CNTSCHID %in% cnt_fe[N >= 2L, CNTSCHID]]
stopifnot(res_fe$n_obs == nrow(sub_fe), res_fe$n_fe == uniqueN(sub_fe$CNTSCHID))

b0_man <- matrix(NA_real_, 3L, 10L)
br_man <- array(NA_real_, c(3L, 10L, 80L))
r2_man <- numeric(10L)
for (m in 1:10) {
  fml <- as.formula(paste0("PV", m, "SCIE ~ ai_qual + escs + male + factor(CNTSCHID)"))
  fit0 <- lm(fml, data = sub_fe, weights = W_FSTUWT)
  b0_man[, m] <- coef(fit0)[x_cols]

  # Manual within-FE R^2 via weighted demeaning
  w <- sub_fe$W_FSTUWT
  yv <- sub_fe[[paste0("PV", m, "SCIE")]]
  gmeans <- tapply(yv * w, sub_fe$CNTSCHID, sum) / tapply(w, sub_fe$CNTSCHID, sum)
  yd <- yv - as.numeric(gmeans[as.character(sub_fe$CNTSCHID)])
  r2_man[m] <- 1 - sum(w * residuals(fit0)^2) / sum(w * yd^2)

  for (r in 1:80) {
    fitr <- lm(fml, data = sub_fe, weights = sub_fe[[paste0("W_FSTURWT", r)]])
    br_man[, m, r] <- coef(fitr)[x_cols]
  }
}
beta_man <- rowMeans(b0_man)
vimp_man <- apply(b0_man, 1L, var)
vsamp_man <- vapply(1:3, function(j) {
  mean(vapply(1:10, function(m) mean((br_man[j, m, ] - b0_man[j, m])^2) / 0.25, numeric(1)))
}, numeric(1))
se_man <- sqrt(vsamp_man + (1 + 1 / 10) * vimp_man)

assert_close(res_fe$beta, beta_man, 1e-10, "pisa_pv_brr_fe beta vs base lm()")
assert_close(res_fe$se_samp, sqrt(vsamp_man), 1e-10, "pisa_pv_brr_fe se_samp vs manual BRR")
assert_close(res_fe$se_imp, sqrt(vimp_man), 1e-10, "pisa_pv_brr_fe se_imp vs manual Rubin")
assert_close(res_fe$se, se_man, 1e-10, "pisa_pv_brr_fe total se vs manual")
assert_close(res_fe$r2_within[1], mean(r2_man), 1e-10, "pisa_pv_brr_fe r2_within vs manual")

cat("\n=== Test 2b: pisa_pv_brr_fe with PV-paired covariate (PV{pv}CPPK) ===\n")
res_fe_cppk <- pisa_pv_brr_fe(dt, "SCIE", c("ai_qual", "PV{pv}CPPK", "escs"), fe_col = "CNTSCHID")
b0_cppk <- matrix(NA_real_, 3L, 10L)
for (m in 1:10) {
  fml <- as.formula(paste0("PV", m, "SCIE ~ ai_qual + PV", m, "CPPK + escs + factor(CNTSCHID)"))
  fit0 <- lm(fml, data = sub_fe, weights = W_FSTUWT)
  b0_cppk[, m] <- coef(fit0)[c("ai_qual", paste0("PV", m, "CPPK"), "escs")]
}
assert_close(res_fe_cppk$beta, rowMeans(b0_cppk), 1e-10, "pisa_pv_brr_fe PV{pv}CPPK beta vs lm()")

cat("\n=== Test 2c: pisa_pv_brr_fe with fe_col = NULL (weighted OLS) ===\n")
res_ols <- pisa_pv_brr_fe(dt, "SCIE", x_cols, fe_col = NULL)
sub_ols <- dt[keep]
b0_ols <- sapply(1:10, function(m) coef(lm(as.formula(paste0("PV", m, "SCIE ~ ai_qual + escs + male")), data = sub_ols, weights = W_FSTUWT))[x_cols])
assert_close(res_ols$beta, rowMeans(b0_ols), 1e-10, "pisa_pv_brr_fe (fe_col=NULL) vs lm()")

cat("\n=== Test 3: pisa_oaxaca_blinder ===\n")
x_blocks <- list(
  SES_Demo = c("escs", "male"),
  SRL = c("srl")
)
res_ob <- pisa_oaxaca_blinder(dt, "ai_qual", "grp", x_blocks)

# Manual verification via lm()
sub_ob <- dt[complete.cases(dt[, .(ai_qual, grp, escs, male, srl, W_FSTUWT)])]
fit_pool <- lm(ai_qual ~ escs + male + srl + grp, data = sub_ob, weights = W_FSTUWT)
b_p <- coef(fit_pool)
y1_m <- weighted.mean(sub_ob[grp == 1, ai_qual], sub_ob[grp == 1, W_FSTUWT])
y0_m <- weighted.mean(sub_ob[grp == 0, ai_qual], sub_ob[grp == 0, W_FSTUWT])
dx_m <- vapply(c("escs", "male", "srl"), function(v) {
  weighted.mean(sub_ob[grp == 1][[v]], sub_ob[grp == 1, W_FSTUWT]) -
    weighted.mean(sub_ob[grp == 0][[v]], sub_ob[grp == 0, W_FSTUWT])
}, numeric(1))
exp_ses <- sum(dx_m[c("escs", "male")] * b_p[c("escs", "male")])
exp_srl <- dx_m["srl"] * b_p["srl"]
exp_tot <- exp_ses + exp_srl
unexp_tot <- (y1_m - y0_m) - exp_tot

assert_close(res_ob[component == "raw_gap", estimate], y1_m - y0_m, 1e-12, "Oaxaca raw_gap")
assert_close(res_ob[component == "explained_total", estimate], exp_tot, 1e-12, "Oaxaca explained_total")
assert_close(res_ob[component == "unexplained_total", estimate], unexp_tot, 1e-12, "Oaxaca unexplained_total (== gamma)")
assert_close(res_ob[component == "unexplained_total", estimate], b_p[["grp"]], 1e-10, "Oaxaca unexplained == pooled grp coef")
assert_close(res_ob[component == "SES_Demo", estimate], exp_ses, 1e-12, "Oaxaca SES_Demo block")
assert_close(res_ob[component == "SRL", estimate], exp_srl, 1e-12, "Oaxaca SRL block")
stopifnot(nrow(res_ob) == length(x_blocks) + 5L)
stopifnot(is.na(res_ob[component == "mean_g1", share_of_gap]), is.na(res_ob[component == "mean_g0", share_of_gap]))
# Manual Fay-BRR SE check for Oaxaca unexplained_total (== pooled grp coef)
grp_rep <- vapply(1:80, function(r) {
  coef(lm(ai_qual ~ escs + male + srl + grp, data = sub_ob, weights = sub_ob[[paste0("W_FSTURWT", r)]]))[["grp"]]
}, numeric(1))
se_unexp_man <- sqrt(mean((grp_rep - b_p[["grp"]])^2) / 0.25)
assert_close(res_ob[component == "unexplained_total", se], se_unexp_man, 1e-12, "Oaxaca unexplained Fay-BRR SE vs lm()")

cat("\n=== Test 4: pisa_fairlie ===\n")
res_fl <- pisa_fairlie(dt, "y_bin", "grp", x_blocks, n_orderings = 10L, n_quantiles = 500L)
sub_fl <- dt[complete.cases(dt[, .(y_bin, grp, escs, male, srl, W_FSTUWT)])]
w_n <- sub_fl$W_FSTUWT / mean(sub_fl$W_FSTUWT)
fit_glm <- suppressWarnings(glm(y_bin ~ escs + male + srl + grp, data = sub_fl, weights = w_n, family = binomial()))
cf <- coef(fit_glm)
lp1_m <- cf[1] + as.matrix(sub_fl[grp == 1, .(escs, male, srl)]) %*% cf[2:4]
lp0_m <- cf[1] + as.matrix(sub_fl[grp == 0, .(escs, male, srl)]) %*% cf[2:4]
exp_fl_m <- weighted.mean(plogis(lp1_m), sub_fl[grp == 1, W_FSTUWT]) -
  weighted.mean(plogis(lp0_m), sub_fl[grp == 0, W_FSTUWT])
raw_fl_m <- weighted.mean(sub_fl[grp == 1, y_bin], sub_fl[grp == 1, W_FSTUWT]) -
  weighted.mean(sub_fl[grp == 0, y_bin], sub_fl[grp == 0, W_FSTUWT])

assert_close(res_fl[component == "raw_gap", estimate], raw_fl_m, 1e-12, "Fairlie raw_gap")
assert_close(res_fl[component == "explained_total", estimate], exp_fl_m, 1e-10, "Fairlie explained_total vs glm()")
assert_close(
  res_fl[component == "SES_Demo", estimate] + res_fl[component == "SRL", estimate],
  res_fl[component == "explained_total", estimate],
  1e-12,
  "Fairlie block sum == explained_total"
)
stopifnot(nrow(res_fl) == length(x_blocks) + 5L, all(res_fl$se > 0))
cat("  PASS [Fairlie nrow & positive Fay-BRR SEs      ] ok\n")

cat("\n=== Test 5: oster_delta ===\n")
od <- oster_delta(beta_short = 10, r2_short = 0.10, beta_long = 8, r2_long = 0.30, r2_max_mult = 1.3)
# Rmax = 0.39; dR_obs = 0.20; dR_unobs = 0.09; dbeta = 2
# delta = (8 * 0.20) / (2 * 0.09) = 1.60 / 0.18 = 8.888888...
# beta_star = 8 - 2 * (0.09 / 0.20) = 7.10
assert_close(od$r2_max, 0.39, 1e-12, "oster_delta r2_max")
assert_close(od$delta, 1.60 / 0.18, 1e-12, "oster_delta exact delta")
assert_close(od$beta_star_d1, 7.10, 1e-12, "oster_delta exact beta* (delta=1)")

# Cap at Rmax = 1.0
od_cap <- oster_delta(beta_short = 10, r2_short = 0.50, beta_long = 8, r2_long = 0.85, r2_max_mult = 1.3)
assert_close(od_cap$r2_max, 1.0, 1e-12, "oster_delta Rmax capped at 1.0")

# ------------------------------------------------------------------------------
# Runtime Benchmark: 100,000 students x 3,500 schools x 10 PVs x 80 BRR reps
# ------------------------------------------------------------------------------
cat("\n=== Runtime Benchmark (N = 100,000; 3,500 schools; 10 PVs; 80 BRR reps) ===\n")
N_b <- 100000L
G_b <- 3500L
dt_b <- data.table(
  CNTSCHID = sample.int(G_b, N_b, replace = TRUE),
  x1 = rnorm(N_b), x2 = rnorm(N_b), x3 = rnorm(N_b), x4 = rnorm(N_b), x5 = rnorm(N_b),
  W_FSTUWT = runif(N_b, 5, 25)
)
for (m in 1:10) dt_b[, (paste0("PV", m, "SCIE")) := 500 + 10 * x1 + rnorm(N_b, 0, 50)]
for (r in 1:80) dt_b[, (paste0("W_FSTURWT", r)) := W_FSTUWT * ifelse(runif(N_b) > 0.5, 1.5, 0.5)]

t0 <- proc.time()
res_b <- pisa_pv_brr_fe(dt_b, "SCIE", c("x1", "x2", "x3", "x4", "x5"), fe_col = "CNTSCHID")
elapsed_fe <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("  pisa_pv_brr_fe (100k obs, 3.5k schools, 5 X, 10 PV, 80 BRR): %.2f sec\n", elapsed_fe))

t1 <- proc.time()
res_bm <- pisa_brr_mean(dt_b, "x1")
elapsed_mean <- (proc.time() - t1)[["elapsed"]]
cat(sprintf("  pisa_brr_mean  (100k obs, 80 BRR):                           %.2f sec\n", elapsed_mean))

cat("\nALL UNIT TESTS PASSED.\n")
