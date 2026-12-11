#!/usr/bin/env Rscript
# ==============================================================================
# scripts/15_modB_multi_estimator.R
# Deep-Dive Module B: Multi-Estimator Identification Comparison
#   1. Within-Student Cross-Domain Fixed Effects (z_READ - z_MATH, z_SCIE - z_MATH,
#      z_CMPS - z_MATH, z_READ - z_SCIE; 10-PV + 80 Fay-BRR + School FE)
#   2. Science Subscales Within-School FE (SEPS, SEDE, SEID, SENV; 10-PV + 80 BRR)
#   3. Overlap-Weighted Doubly Robust AIPW (Li, Morgan & Zaslavsky 2018 ATO)
#      with exact covariate balance diagnostics (SMD before vs. after ATO)
#   4. Head-to-Head 5-Estimator Comparison across SCIE, MATH, READ, CMPS
#      (Raw OLS -> CntFE+Demo -> School FE -> School FE+CPPK -> Overlap DR-AIPW)
#
# Outputs (outputs/deep_dive/modB/):
#   - modB_within_student_fe.csv
#   - modB_science_subscales.csv
#   - modB_balance_diagnostics.csv
#   - modB_estimator_comparison.csv
# ==============================================================================

t_start_all <- proc.time()
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(haven)
})

base_dir <- "."
out_dir  <- file.path(base_dir, "outputs", "deep_dive", "modB")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(base_dir, "scripts", "lib_pisa_stats.R"))

message("=== Loading pisa2025_analytic.rds ===")
dt_raw <- readRDS(file.path(base_dir, "data", "processed", "pisa2025_analytic.rds"))
if (!is.data.table(dt_raw)) setDT(dt_raw)
keep_init <- c(
  "CNT", "CNTSCHID", "CNTSTUID", "Option_LDW",
  "W_FSTUWT", "SENWT", paste0("W_FSTURWT", 1:80),
  "ESCS", "MALE", "immig_any", "LANG_OTHER",
  "sch_escs", "DIGPREP", "SELFREG", "GOALSET",
  "ai_typology", "ai_is_off_dom", "ai_is_bal_hvy", "ai_is_aug_dom", "ai_is_nonrare",
  "ai_qual_idx", "ai_any_wk", "ai_eval_often",
  "ST438Q01DA", "ST438Q03DA", "ST438Q04DA",
  unlist(lapply(c("SCIE", "MATH", "READ", "CMPS", "CPPK"), function(d) paste0("PV", 1:10, d)))
)
dt <- copy(dt_raw[, ..keep_init])
rm(dt_raw); gc()
setalloccol(dt, n = ncol(dt) + 120L)

# Helper: exact complete-case + non-singleton FE mask matching pisa_pv_brr_fe()
get_analytic_mask <- function(dat, pv_prefix, x_cols, fe_col = "CNTSCHID",
                              w_col = "W_FSTUWT", n_pv = 10L) {
  if (n_pv == 1L && pv_prefix %in% names(dat)) {
    pv_cols <- pv_prefix
  } else {
    pv_cols <- paste0("PV", seq_len(n_pv), pv_prefix)
  }
  all_x <- unique(unlist(lapply(x_cols, function(xc) {
    if (grepl("\\{pv\\}", xc)) vapply(seq_len(n_pv), function(m) sub("\\{pv\\}", m, xc), character(1)) else xc
  })))
  check_cols <- unique(c(pv_cols, all_x, w_col, fe_col))
  keep <- complete.cases(dat[, ..check_cols]) & (as.numeric(dat[[w_col]]) > 0)
  if (!is.null(fe_col)) {
    fe_tab <- dat[keep, .N, by = fe_col]
    valid_fe <- fe_tab[N >= 2L][[fe_col]]
    keep <- keep & (dat[[fe_col]] %in% valid_fe)
  }
  keep
}

run_pisa_fe <- function(dat, pv_prefix, x_cols, fe_col = "CNTSCHID",
                        n_pv = 10L, n_rep = 80L, senate_cnt_col = "CNT",
                        meta = list()) {
  t0 <- proc.time()
  # Subset ONLY required columns before calling pisa_pv_brr_fe() to avoid copying unused columns
  pv_cols <- if (n_pv == 1L && pv_prefix %in% names(dat)) pv_prefix else paste0("PV", seq_len(n_pv), pv_prefix)
  all_x <- unique(unlist(lapply(x_cols, function(xc) {
    if (grepl("\\{pv\\}", xc)) vapply(seq_len(n_pv), function(m) sub("\\{pv\\}", m, xc), character(1)) else xc
  })))
  slim_cols <- unique(c(pv_cols, all_x, "W_FSTUWT", paste0("W_FSTURWT", seq_len(n_rep)), fe_col, senate_cnt_col, "CNT"))
  dat_slim <- dat[, ..slim_cols]

  res <- pisa_pv_brr_fe(
    dt = dat_slim, pv_prefix = pv_prefix, x_cols = x_cols,
    fe_col = fe_col, w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
    n_pv = n_pv, n_rep = n_rep, fay = 0.5, senate_cnt_col = senate_cnt_col
  )
  keep <- get_analytic_mask(dat_slim, pv_prefix, x_cols, fe_col = fe_col, n_pv = n_pv)
  n_cnt <- uniqueN(dat_slim$CNT[keep])
  res[, n_cnt := n_cnt]
  for (nm in rev(names(meta))) res[, (nm) := meta[[nm]]]
  setcolorder(res, c(names(meta), setdiff(names(res), names(meta))))
  lbl <- paste(unlist(meta), collapse = " | ")
  message(sprintf("  [%5.1fs] %-52s N=%6d, FE=%5d, CNT=%2d",
                  round((proc.time() - t0)[3], 1), lbl, res$n_obs[1], res$n_fe[1], n_cnt))
  res
}

ctrl_cols   <- c("ESCS", "MALE", "immig_any", "LANG_OTHER")
typ_cols    <- c("ai_is_off_dom", "ai_is_bal_hvy", "ai_is_aug_dom")
typ_ref_off <- c("ai_is_nonrare", "ai_is_bal_hvy", "ai_is_aug_dom")
item_cols   <- c("ST438Q03DA", "ST438Q01DA", "ST438Q04DA")
cont_cols   <- c("ai_qual_idx", "ai_any_wk", "ai_eval_often")

# ==============================================================================
# TASK 1A: Within-Student Cross-Domain Fixed Effects (True Student FE)
# ==============================================================================
message("\n=== TASK 1A: Within-Student Cross-Domain Fixed Effects (10-PV + 80-BRR) ===")
# Standardize each PV domain within the pooled CBT sample (senate-weighted, all 4 domains present)
ok_4dom <- dt$Option_LDW == 1L & !is.na(dt$PV1READ) & !is.na(dt$PV1SCIE) &
           !is.na(dt$PV1MATH) & !is.na(dt$PV1CMPS) & !is.na(dt$W_FSTUWT) & dt$W_FSTUWT > 0
w_sen_tmp <- rep(0, nrow(dt))
w_sen_tmp[ok_4dom] <- dt$SENWT[ok_4dom]
sw_tot <- sum(w_sen_tmp[ok_4dom])

for (m in 1:10) {
  for (d in c("READ", "SCIE", "MATH", "CMPS")) {
    col <- paste0("PV", m, d)
    x <- dt[[col]]
    mu <- sum(w_sen_tmp[ok_4dom] * x[ok_4dom]) / sw_tot
    sd_w <- sqrt(sum(w_sen_tmp[ok_4dom] * (x[ok_4dom] - mu)^2) / sw_tot)
    set(dt, j = paste0("zPV", m, d), value = (x - mu) / sd_w)
  }
  set(dt, j = paste0("PV", m, "D_READ_MATH"), value = dt[[paste0("zPV", m, "READ")]] - dt[[paste0("zPV", m, "MATH")]])
  set(dt, j = paste0("PV", m, "D_SCIE_MATH"), value = dt[[paste0("zPV", m, "SCIE")]] - dt[[paste0("zPV", m, "MATH")]])
  set(dt, j = paste0("PV", m, "D_CMPS_MATH"), value = dt[[paste0("zPV", m, "CMPS")]] - dt[[paste0("zPV", m, "MATH")]])
  set(dt, j = paste0("PV", m, "D_READ_SCIE"), value = dt[[paste0("zPV", m, "READ")]] - dt[[paste0("zPV", m, "SCIE")]])
}
# Remove temporary zPV columns to save RAM
z_rm <- unlist(lapply(c("READ", "SCIE", "MATH", "CMPS"), function(d) paste0("zPV", 1:10, d)))
dt[, (z_rm) := NULL]

ws_contrasts <- c("D_READ_MATH", "D_SCIE_MATH", "D_CMPS_MATH", "D_READ_SCIE")
ws_list <- list()

for (dc in ws_contrasts) {
  # Spec 1: AI typology (ref = Non/Rare) + School FE + demographics
  ws_list[[length(ws_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dc, x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(contrast = dc, spec = "WithinStudent_Typology_SchFE")
  )
  # Spec 1b: Exact Aug - Off contrast (ref = Offloading-Dominant)
  r_c <- run_pisa_fe(
    dt, pv_prefix = dc, x_cols = c(typ_ref_off, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(contrast = dc, spec = "WithinStudent_Contrast_AugVsOff")
  )[term == "ai_is_aug_dom"]
  r_c[, term := "aug_minus_off_contrast"]
  ws_list[[length(ws_list) + 1L]] <- r_c

  # Spec 2: Individual AI items (drafting Q03, summarizing Q01, learning Q04) + School FE + demographics
  ws_list[[length(ws_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dc, x_cols = c(item_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(contrast = dc, spec = "WithinStudent_Items_SchFE")
  )
}

ws_dt <- rbindlist(ws_list, use.names = TRUE, fill = TRUE)
fwrite(ws_dt, file.path(out_dir, "modB_within_student_fe.csv"))
message("Saved outputs/deep_dive/modB/modB_within_student_fe.csv")

# Clean temporary difference PV columns
d_rm <- unlist(lapply(ws_contrasts, function(d) paste0("PV", 1:10, d)))
dt[, (d_rm) := NULL]
gc()

# ==============================================================================
# TASK 1B: Science Subscales Within-School FE (SEPS, SEDE, SEID, SENV)
# ==============================================================================
message("\n=== TASK 1B: Science Subscales (SEPS, SEDE, SEID, SENV) Within-School FE ===")
sci_sub_domains <- c("SEPS", "SEDE", "SEID", "SENV")
sci_pv_cols <- unlist(lapply(sci_sub_domains, function(d) paste0("PV", 1:10, d)))
stu_sub <- read_sav(
  file.path(base_dir, "data", "interim", "CY09_MS_STU_PUF.sav"),
  col_select = all_of(c("CNTSTUID", sci_pv_cols))
)
sub_dt_sci <- data.table(CNTSTUID = as.numeric(haven::zap_labels(stu_sub$CNTSTUID)))
for (col in sci_pv_cols) set(sub_dt_sci, j = col, value = as.numeric(haven::zap_labels(stu_sub[[col]])))
rm(stu_sub); gc()

# Fast keyed join onto dt in memory
idx_m <- match(dt$CNTSTUID, sub_dt_sci$CNTSTUID)
for (col in sci_pv_cols) set(dt, j = col, value = sub_dt_sci[[col]][idx_m])
rm(sub_dt_sci, idx_m); gc()

sci_sub_labels <- c(
  SEPS = "Explain Phenomena Scientifically",
  SEDE = "Evaluate Designs for Scientific Enquiry",
  SEID = "Evaluate Scientific Info for Decision Making",
  SENV = "Environmental Science"
)

sci_list <- list()
for (sd in sci_sub_domains) {
  sci_list[[length(sci_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = sd, x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(subscale = sd, subscale_label = sci_sub_labels[sd], spec = "Spec_A_Typology")
  )
  r_sc <- run_pisa_fe(
    dt, pv_prefix = sd, x_cols = c(typ_ref_off, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(subscale = sd, subscale_label = sci_sub_labels[sd], spec = "Spec_A_Contrast_AugVsOff")
  )[term == "ai_is_aug_dom"]
  r_sc[, term := "aug_minus_off_contrast"]
  sci_list[[length(sci_list) + 1L]] <- r_sc

  sci_list[[length(sci_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = sd, x_cols = c(cont_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(subscale = sd, subscale_label = sci_sub_labels[sd], spec = "Spec_B_Continuous")
  )
  sci_list[[length(sci_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = sd, x_cols = c(typ_cols, ctrl_cols, "PV{pv}CPPK"),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(subscale = sd, subscale_label = sci_sub_labels[sd], spec = "Spec_C_Typology_CPPK")
  )
}

sci_out <- rbindlist(sci_list, use.names = TRUE, fill = TRUE)
fwrite(sci_out, file.path(out_dir, "modB_science_subscales.csv"))
message("Saved outputs/deep_dive/modB/modB_science_subscales.csv")

# Free Science subscale PVs to keep memory lean
dt[, (sci_pv_cols) := NULL]
gc()

# ==============================================================================
# TASK 2 & 3: Overlap-Weighted Doubly Robust AIPW (ATO) + 5-Estimator Comparison
# ==============================================================================
message("\n=== TASK 2 & 3: Overlap-Weighted DR-AIPW & 5-Estimator Comparison ===")

bal_covs <- c("ESCS", "MALE", "immig_any", "LANG_OTHER",
              "sch_escs", "DIGPREP", "SELFREG", "GOALSET", "PV1CPPK")
comp_domains <- c("SCIE", "MATH", "READ", "CMPS")
all_y_cols <- unlist(lapply(comp_domains, function(d) paste0("PV", 1:10, d)))
cppk_cols  <- paste0("PV", 1:10, "CPPK")
rep_cols   <- paste0("W_FSTURWT", 1:80)

# Helper: weighted SMD between A==1 and A==0
calc_smd <- function(x, a, w) {
  i1 <- (a == 1L); i0 <- (a == 0L)
  w1 <- w[i1]; w0 <- w[i0]
  m1 <- sum(w1 * x[i1]) / sum(w1)
  m0 <- sum(w0 * x[i0]) / sum(w0)
  v1 <- sum(w1 * (x[i1] - m1)^2) / sum(w1)
  v0 <- sum(w0 * (x[i0] - m0)^2) / sum(w0)
  sd_pool <- sqrt(0.5 * (v1 + v0))
  list(mean_1 = m1, mean_0 = m0, smd = ifelse(sd_pool > 1e-12, (m1 - m0) / sd_pool, 0))
}

# Fast vectorized Overlap-Weighted Doubly Robust AIPW (Li, Morgan & Zaslavsky 2018)
# Estimates ALL 4 domains x 10 PVs simultaneously with 80 Fay-BRR replicates!
run_overlap_dr_aipw <- function(sub_dt, contrast_name) {
  t0 <- proc.time()
  n <- nrow(sub_dt)
  a <- as.integer(sub_dt$treat_A)
  idx1 <- which(a == 1L)
  idx0 <- which(a == 0L)
  n_cnt <- uniqueN(sub_dt$CNT)
  n_sch <- uniqueN(sub_dt$CNTSCHID)

  # Exact senate-scaled weights (main + 80 BRR)
  wm <- .get_weight_matrices(sub_dt, "W_FSTUWT", "W_FSTURWT", 80L, senate_cnt_col = "CNT")
  w0   <- wm$w0
  Wrep <- wm$Wrep

  # Design matrix: intercept + standardized continuous covs + binary covs + CNT dummies
  # Standardizing continuous covariates improves glm.fit speed & conditioning (invariance preserved)
  X_cov <- as.matrix(sub_dt[, ..bal_covs])
  storage.mode(X_cov) <- "double"
  X_cov_std <- scale(X_cov)
  cnt_fac <- factor(sub_dt$CNT)
  C_mat <- stats::model.matrix(~ cnt_fac)[, -1L, drop = FALSE]
  X_ps <- cbind(1, X_cov_std, C_mat)

  # Outcome matrix: n x 40 (4 domains x 10 PVs)
  Y_all <- as.matrix(sub_dt[, ..all_y_cols])
  storage.mode(Y_all) <- "double"

  # Main propensity score fit (senate-weighted logistic regression)
  w0_norm <- w0 / mean(w0)
  fit_ps0 <- suppressWarnings(stats::glm.fit(
    x = X_ps, y = a, weights = w0_norm, family = stats::binomial()
  ))
  eta0 <- fit_ps0$linear.predictors
  e0   <- pmin(pmax(fit_ps0$fitted.values, 1e-6), 1 - 1e-6)

  # Covariate balance diagnostics (before vs. after Overlap Weighting)
  w_ato0 <- ifelse(a == 1L, w0 * (1 - e0), w0 * e0)
  bal_rows <- lapply(bal_covs, function(cv) {
    xv <- as.numeric(sub_dt[[cv]])
    pre  <- calc_smd(xv, a, w0)
    post <- calc_smd(xv, a, w_ato0)
    data.table(
      contrast = contrast_name,
      covariate = cv,
      mean_treat_pre  = pre$mean_1,
      mean_ctrl_pre   = pre$mean_0,
      smd_pre         = pre$smd,
      mean_treat_post = post$mean_1,
      mean_ctrl_post  = post$mean_0,
      smd_post        = post$smd,
      n_obs = n,
      n_treat = length(idx1),
      n_ctrl  = length(idx0),
      n_cnt = n_cnt
    )
  })
  bal_dt <- rbindlist(bal_rows)

  # Helper: compute ATO-DR estimate vector (length 40) for a given weight vector w
  ato_dr_one <- function(w, etastart_vec = NULL) {
    w_n <- w / mean(w)
    fps <- suppressWarnings(stats::glm.fit(
      x = X_ps, y = a, weights = w_n, family = stats::binomial(),
      etastart = etastart_vec, control = list(epsilon = 1e-6, maxit = 15)
    ))
    ehat <- pmin(pmax(fps$fitted.values, 1e-6), 1 - 1e-6)

    # Overlap weights: w*(1-e) for treated, w*e for control; tilting weight h(e) = e*(1-e)
    w1_ato <- w[idx1] * (1 - ehat[idx1])
    w0_ato <- w[idx0] * ehat[idx0]
    wh_all <- w * ehat * (1 - ehat)

    # Outcome regressions mu_1(X) and mu_0(X) fitted with ATO weights (simultaneously across all 40 Y cols!)
    X1 <- X_ps[idx1, , drop = FALSE]
    X0 <- X_ps[idx0, , drop = FALSE]
    Y1 <- Y_all[idx1, , drop = FALSE]
    Y0 <- Y_all[idx0, , drop = FALSE]

    b1 <- .safe_solve(crossprod(X1, X1 * w1_ato), crossprod(X1, Y1 * w1_ato))
    b0 <- .safe_solve(crossprod(X0, X0 * w0_ato), crossprod(X0, Y0 * w0_ato))

    mu1_all <- X_ps %*% b1
    mu0_all <- X_ps %*% b0

    # Doubly Robust ATO-AIPW estimator
    term_reg <- as.numeric(crossprod(wh_all, mu1_all - mu0_all)) / sum(wh_all)
    term_r1  <- as.numeric(crossprod(w1_ato, Y1 - mu1_all[idx1, , drop = FALSE])) / sum(w1_ato)
    term_r0  <- as.numeric(crossprod(w0_ato, Y0 - mu0_all[idx0, , drop = FALSE])) / sum(w0_ato)
    term_reg + term_r1 - term_r0
  }

  tau0 <- ato_dr_one(w0, etastart_vec = eta0)
  tau_rep <- matrix(NA_real_, nrow = length(tau0), ncol = 80L)
  for (r in 1:80) {
    tau_rep[, r] <- ato_dr_one(Wrep[, r], etastart_vec = eta0)
  }

  # Combine 10 PVs via exact Rubin's Rules + 80 Fay-BRR (fay = 0.5) per domain
  res_list <- list()
  denom_fay <- (1 - 0.5)^2
  for (di in seq_along(comp_domains)) {
    dom <- comp_domains[di]
    cols_idx <- ((di - 1L) * 10L + 1L):(di * 10L)
    t0_d <- tau0[cols_idx]
    tr_d <- tau_rep[cols_idx, , drop = FALSE]

    beta_bar <- mean(t0_d)
    v_imp    <- stats::var(t0_d)
    v_samp_m <- vapply(1:10, function(m) mean((tr_d[m, ] - t0_d[m])^2) / denom_fay, numeric(1))
    v_samp   <- mean(v_samp_m)
    se_tot   <- sqrt(v_samp + 1.1 * v_imp)
    t_stat   <- beta_bar / se_tot
    p_val    <- 2 * stats::pnorm(-abs(t_stat))

    res_list[[di]] <- data.table(
      domain    = dom,
      contrast  = contrast_name,
      estimator = "E5_Overlap_DR_AIPW",
      term      = "treat_A",
      beta      = beta_bar,
      se        = se_tot,
      se_samp   = sqrt(v_samp),
      se_imp    = sqrt(v_imp),
      t         = t_stat,
      p         = p_val,
      n_obs     = n,
      n_fe      = n_cnt,
      r2_within = NA_real_,
      n_cnt     = n_cnt
    )
  }
  elapsed <- round((proc.time() - t0)[3], 1)
  message(sprintf("  [%5.1fs] Overlap DR-AIPW %-16s N=%6d, CNT=%2d | max|SMD_post|=%.2e",
                  elapsed, contrast_name, n, n_cnt, max(abs(bal_dt$smd_post))))
  list(est = rbindlist(res_list), bal = bal_dt)
}

# Define the 3 binary contrasts and run ALL 5 estimators on the exact common sample per contrast!
contrast_defs <- list(
  Aug_vs_Off     = list(t1 = "Augmentation-Dominant", t0 = "Offloading-Dominant"),
  Off_vs_NonRare = list(t1 = "Offloading-Dominant",   t0 = "Non/Rare"),
  Aug_vs_NonRare = list(t1 = "Augmentation-Dominant", t0 = "Non/Rare")
)

est_comp_list <- list()
bal_all_list  <- list()

# Common complete-case columns required for all 5 estimators + 4 domains
req_common <- unique(c(all_y_cols, cppk_cols, bal_covs, "CNTSCHID", "CNT", "W_FSTUWT", "ai_typology"))

for (cname in names(contrast_defs)) {
  cd <- contrast_defs[[cname]]
  message(sprintf("\n--- Contrast: %s (%s vs. %s) ---", cname, cd$t1, cd$t0))

  sub_c <- dt[ai_typology %in% c(cd$t1, cd$t0)]
  keep_c <- complete.cases(sub_c[, ..req_common]) & (sub_c$W_FSTUWT > 0)
  sub_c <- sub_c[keep_c]
  # Drop singleton schools so E1..E5 share the EXACT same analytic sample
  sch_n <- sub_c[, .N, by = CNTSCHID]
  sub_c <- sub_c[CNTSCHID %in% sch_n[N >= 2L, CNTSCHID]]
  sub_c[, treat_A := as.integer(ai_typology == cd$t1)]

  # E1..E4 via exact pisa_pv_brr_fe across SCIE, MATH, READ, CMPS
  for (dom in comp_domains) {
    est_comp_list[[length(est_comp_list) + 1L]] <- run_pisa_fe(
      sub_c, pv_prefix = dom, x_cols = "treat_A",
      fe_col = NULL, n_pv = 10L, n_rep = 80L,
      meta = list(domain = dom, contrast = cname, estimator = "E1_Raw_Pooled_OLS")
    )[term == "treat_A"]

    est_comp_list[[length(est_comp_list) + 1L]] <- run_pisa_fe(
      sub_c, pv_prefix = dom, x_cols = c("treat_A", ctrl_cols),
      fe_col = "CNT", n_pv = 10L, n_rep = 80L,
      meta = list(domain = dom, contrast = cname, estimator = "E2_CntFE_Demo_OLS")
    )[term == "treat_A"]

    est_comp_list[[length(est_comp_list) + 1L]] <- run_pisa_fe(
      sub_c, pv_prefix = dom, x_cols = c("treat_A", ctrl_cols),
      fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
      meta = list(domain = dom, contrast = cname, estimator = "E3_WithinSchool_FE")
    )[term == "treat_A"]

    est_comp_list[[length(est_comp_list) + 1L]] <- run_pisa_fe(
      sub_c, pv_prefix = dom, x_cols = c("treat_A", ctrl_cols, "PV{pv}CPPK"),
      fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
      meta = list(domain = dom, contrast = cname, estimator = "E4_WithinSchool_FE_CPPK")
    )[term == "treat_A"]
  }

  # E5: Overlap-Weighted Doubly Robust AIPW (all 4 domains x 10 PVs x 80 BRR)
  dr_res <- run_overlap_dr_aipw(sub_c, cname)
  est_comp_list[[length(est_comp_list) + 1L]] <- dr_res$est
  bal_all_list[[length(bal_all_list) + 1L]]   <- dr_res$bal

  rm(sub_c); gc()
}

est_comp_dt <- rbindlist(est_comp_list, use.names = TRUE, fill = TRUE)
bal_all_dt  <- rbindlist(bal_all_list, use.names = TRUE, fill = TRUE)

fwrite(est_comp_dt, file.path(out_dir, "modB_estimator_comparison.csv"))
fwrite(bal_all_dt,  file.path(out_dir, "modB_balance_diagnostics.csv"))
message("Saved outputs/deep_dive/modB/modB_estimator_comparison.csv & modB_balance_diagnostics.csv")

total_min <- round((proc.time() - t_start_all)[3] / 60, 2)
message(sprintf("\n=== MODULE B COMPLETED in %.2f minutes ===", total_min))
