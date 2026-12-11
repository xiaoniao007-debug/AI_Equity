#!/usr/bin/env Rscript
# ==============================================================================
# scripts/06_rq2_achievement_ldw_fe.R
# Phase 3 — RQ2: Achievement & 2025 LDW Within-School Fixed Effects,
#   Oster (2019) Selection-on-Unobservables Bounds,
#   Metacognitive Laziness / SRL Mechanism,
#   Equity Heterogeneity, and Leave-One-Out School Peer AI Check.
#
# Uses:
#   - scripts/lib_pisa_stats.R (exact 10-PV Rubin's Rules + 80 Fay-BRR + SENWT)
#   - data/processed/pisa2025_analytic.rds
#
# Outputs (outputs/rq2/):
#   - rq2_main_fe_6domains.csv
#   - rq2_oster_bounds.csv
#   - rq2_srl_mechanism.csv
#   - rq2_heterogeneity.csv
#   - rq2_peer_ai_check.csv
#   - rq2_summary.md (generated after inspection or by this script)
# ==============================================================================

t_start_all <- proc.time()
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

base_dir <- "."
out_dir  <- file.path(base_dir, "outputs", "rq2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(base_dir, "scripts", "lib_pisa_stats.R"))

message("=== Loading data/processed/pisa2025_analytic.rds ===")
dt <- readRDS(file.path(base_dir, "data", "processed", "pisa2025_analytic.rds"))
if (!is.data.table(dt)) setDT(dt)
message(sprintf("Loaded %d students x %d cols across %d CNTs",
                nrow(dt), ncol(dt), uniqueN(dt$CNT)))

# ------------------------------------------------------------------------------
# Pre-compute interaction terms and Leave-One-Out (LOO) school peer AI variables
# ------------------------------------------------------------------------------
dt[, `:=`(
  off_x_escs  = ai_is_off_dom * ESCS,
  bal_x_escs  = ai_is_bal_hvy * ESCS,
  aug_x_escs  = ai_is_aug_dom * ESCS,
  off_x_male  = ai_is_off_dom * MALE,
  bal_x_male  = ai_is_bal_hvy * MALE,
  aug_x_male  = ai_is_aug_dom * MALE,
  off_x_immig = ai_is_off_dom * immig_any,
  bal_x_immig = ai_is_bal_hvy * immig_any,
  aug_x_immig = ai_is_aug_dom * immig_any
)]

# Weighted Leave-One-Out (LOO) school peer AI quality & offloading share
# Computed within CNTSCHID among students with valid ai_qual_idx / ai_is_off_dom and W_FSTUWT > 0
dt[, `:=`(
  peer_ai_qual_loo = NA_real_,
  peer_ai_off_loo  = NA_real_,
  sch_ai_qual_mean = NA_real_
)]

# Compute LOO efficiently via grouped sums
ok_q <- !is.na(dt$CNTSCHID) & !is.na(dt$ai_qual_idx) & !is.na(dt$W_FSTUWT) & dt$W_FSTUWT > 0
dt[ok_q, `:=`(
  .sw_q   = sum(W_FSTUWT),
  .swq    = sum(W_FSTUWT * ai_qual_idx),
  .n_q    = .N
), by = CNTSCHID]
dt[ok_q & .n_q >= 2L & (.sw_q - W_FSTUWT) > 0, `:=`(
  peer_ai_qual_loo = (.swq - W_FSTUWT * ai_qual_idx) / (.sw_q - W_FSTUWT),
  sch_ai_qual_mean = .swq / .sw_q
)]
dt[, c(".sw_q", ".swq", ".n_q") := NULL]

ok_o <- !is.na(dt$CNTSCHID) & !is.na(dt$ai_is_off_dom) & !is.na(dt$W_FSTUWT) & dt$W_FSTUWT > 0
dt[ok_o, `:=`(
  .sw_o   = sum(W_FSTUWT),
  .swo    = sum(W_FSTUWT * ai_is_off_dom),
  .n_o    = .N
), by = CNTSCHID]
dt[ok_o & .n_o >= 2L & (.sw_o - W_FSTUWT) > 0,
   peer_ai_off_loo := (.swo - W_FSTUWT * ai_is_off_dom) / (.sw_o - W_FSTUWT)]
dt[, c(".sw_o", ".swo", ".n_o") := NULL]

# Interaction of individual ai_qual_idx with school-mean ai_qual_idx (avoids mechanical LOO bias inside School FE)
dt[, qual_x_sch_qual := ai_qual_idx * sch_ai_qual_mean]

# ------------------------------------------------------------------------------
# Helper wrappers
# ------------------------------------------------------------------------------
# Exact complete-case + non-singleton FE mask matching pisa_pv_brr_fe()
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

# Wrapper around pisa_pv_brr_fe that adds exact n_cnt and metadata columns
run_pisa_fe <- function(dat, pv_prefix, x_cols, fe_col = "CNTSCHID",
                        n_pv = 10L, n_rep = 80L, senate_cnt_col = "CNT",
                        meta = list()) {
  t0 <- proc.time()
  res <- pisa_pv_brr_fe(
    dt = dat,
    pv_prefix = pv_prefix,
    x_cols = x_cols,
    fe_col = fe_col,
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_pv = n_pv,
    n_rep = n_rep,
    fay = 0.5,
    senate_cnt_col = senate_cnt_col
  )
  keep <- get_analytic_mask(dat, pv_prefix, x_cols, fe_col = fe_col, n_pv = n_pv)
  n_cnt <- uniqueN(dat$CNT[keep])
  res[, n_cnt := n_cnt]
  for (nm in rev(names(meta))) {
    res[, (nm) := meta[[nm]]]
  }
  # Put meta columns first
  col_order <- c(names(meta), setdiff(names(res), names(meta)))
  setcolorder(res, col_order)
  elapsed <- round((proc.time() - t0)[3], 1)
  lbl <- paste(unlist(meta), collapse = " | ")
  message(sprintf("  [%5.1fs] %-48s N=%6d, FE=%5d, CNT=%2d, R2w=%.4f",
                  elapsed, lbl, res$n_obs[1], res$n_fe[1], n_cnt, res$r2_within[1]))
  res
}

# Exact total weighted R^2 (including FE variance explained) averaged over 10 PVs
# Uses exact senate-scaled main weights w0 matching pisa_pv_brr_fe()
calc_total_r2_pv <- function(dat, pv_prefix, x_cols, fe_col = "CNTSCHID",
                             n_pv = 10L, senate_cnt_col = "CNT") {
  keep <- get_analytic_mask(dat, pv_prefix, x_cols, fe_col = fe_col, n_pv = n_pv)
  sub <- dat[keep]
  n_obs <- nrow(sub)
  # Senate-scale w0 by country (target 5000 per country)
  w0 <- as.numeric(sub$W_FSTUWT)
  if (!is.null(senate_cnt_col)) {
    cnt_fac <- match(sub[[senate_cnt_col]], unique(sub[[senate_cnt_col]]))
    G <- max(cnt_fac)
    S_cnt <- sparseMatrix(i = cnt_fac, j = seq_len(n_obs), x = 1, dims = c(G, n_obs))
    s0 <- as.numeric(S_cnt %*% w0)
    w0 <- w0 * (5000 / s0)[cnt_fac]
  }
  sw0_tot <- sum(w0)
  pv_cols <- paste0("PV", seq_len(n_pv), pv_prefix)
  Y_raw <- as.matrix(sub[, ..pv_cols])
  storage.mode(Y_raw) <- "double"
  y_gmean <- as.numeric(crossprod(w0, Y_raw)) / sw0_tot
  Y <- sweep(Y_raw, 2L, y_gmean, "-")
  tss_total <- colSums((Y^2) * w0)

  if (is.null(fe_col)) {
    # Total R^2 == OLS R^2
    r2_vec <- numeric(n_pv)
    for (m in seq_len(n_pv)) {
      xm_cols <- vapply(x_cols, function(xc) if (grepl("\\{pv\\}", xc)) sub("\\{pv\\}", m, xc) else xc, character(1))
      X_raw <- as.matrix(sub[, ..xm_cols])
      storage.mode(X_raw) <- "double"
      Xd <- cbind(1, X_raw)
      XW <- Xd * w0
      Ym <- Y[, m, drop = FALSE]
      XtWY <- crossprod(Xd, Ym * w0)
      b <- solve(crossprod(Xd, XW), XtWY)
      ess <- sum(b * XtWY)
      r2_vec[m] <- ess / tss_total[m]
    }
    return(list(r2_total = mean(r2_vec), r2_within = mean(r2_vec)))
  } else {
    fe_idx <- match(sub[[fe_col]], unique(sub[[fe_col]]))
    n_fe <- max(fe_idx)
    S <- sparseMatrix(i = fe_idx, j = seq_len(n_obs), x = 1, dims = c(n_fe, n_obs))
    sw_g <- as.numeric(S %*% w0)
    inv_sw <- ifelse(sw_g > 0, 1 / sw_g, 0)

    r2_tot_vec <- numeric(n_pv)
    r2_w_vec   <- numeric(n_pv)
    for (m in seq_len(n_pv)) {
      xm_cols <- vapply(x_cols, function(xc) if (grepl("\\{pv\\}", xc)) sub("\\{pv\\}", m, xc) else xc, character(1))
      X_raw <- as.matrix(sub[, ..xm_cols])
      storage.mode(X_raw) <- "double"
      x_gmean <- as.numeric(crossprod(w0, X_raw)) / sw0_tot
      X <- sweep(X_raw, 2L, x_gmean, "-")
      Ym <- Y[, m, drop = FALSE]

      XW <- X * w0
      YW <- Ym * w0
      muX <- as.matrix(S %*% XW) * inv_sw
      muY <- as.matrix(S %*% YW) * inv_sw
      XtWX <- crossprod(X, XW) - crossprod(muX, muX * sw_g)
      XtWY <- crossprod(X, YW) - crossprod(muX, muY * sw_g)
      b <- solve(XtWX, XtWY)

      tss_w <- sum(Ym * YW) - sum(muY * (muY * sw_g))
      ess_w <- sum(b * XtWY)
      ssr   <- tss_w - ess_w
      r2_w_vec[m]   <- ess_w / tss_w
      r2_tot_vec[m] <- 1 - (ssr / tss_total[m])
    }
    return(list(r2_total = mean(r2_tot_vec), r2_within = mean(r2_w_vec)))
  }
}

# ==============================================================================
# TASK 1: Main Within-School FE Models across all 6 Objective Domains
# ==============================================================================
message("\n=== TASK 1: Main Within-School FE Models (6 Domains, 10-PV + 80-BRR) ===")
domains_6 <- c("SCIE", "MATH", "READ", "CMPS", "CMOD", "CPRO")
ctrl_cols <- c("ESCS", "MALE", "immig_any", "LANG_OTHER")
typ_cols  <- c("ai_is_off_dom", "ai_is_bal_hvy", "ai_is_aug_dom")
typ_ref_off <- c("ai_is_nonrare", "ai_is_bal_hvy", "ai_is_aug_dom")
cont_cols <- c("ai_qual_idx", "ai_any_wk", "ai_eval_often")

main_list <- list()

for (dom in domains_6) {
  # Spec A: 4-category AI typology (ref = Non/Rare) + demographics
  res_a <- run_pisa_fe(
    dt, pv_prefix = dom, x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Spec_A_Typology")
  )
  main_list[[length(main_list) + 1L]] <- res_a

  # Spec A contrast: exact Augmentation-Dominant vs. Offloading-Dominant (ref = Offloading-Dominant)
  res_ac <- run_pisa_fe(
    dt, pv_prefix = dom, x_cols = c(typ_ref_off, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Spec_A_Contrast_AugVsOff")
  )
  res_ac_row <- res_ac[term == "ai_is_aug_dom"]
  res_ac_row[, term := "aug_minus_off_contrast"]
  main_list[[length(main_list) + 1L]] <- res_ac_row

  # Spec B: Continuous ai_qual_idx + ai_any_wk + ai_eval_often + demographics
  res_b <- run_pisa_fe(
    dt, pv_prefix = dom, x_cols = c(cont_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Spec_B_Continuous")
  )
  main_list[[length(main_list) + 1L]] <- res_b

  # Spec C: Typology + demographics + PV{pv}CPPK (baseline LDW prior knowledge)
  res_c <- run_pisa_fe(
    dt, pv_prefix = dom, x_cols = c(typ_cols, ctrl_cols, "PV{pv}CPPK"),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Spec_C_Typology_CPPK")
  )
  main_list[[length(main_list) + 1L]] <- res_c

  # Spec C (Continuous): Continuous AI + demographics + PV{pv}CPPK
  res_cc <- run_pisa_fe(
    dt, pv_prefix = dom, x_cols = c(cont_cols, ctrl_cols, "PV{pv}CPPK"),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Spec_C_Continuous_CPPK")
  )
  main_list[[length(main_list) + 1L]] <- res_cc
}

main_fe_dt <- rbindlist(main_list, use.names = TRUE, fill = TRUE)
fwrite(main_fe_dt, file.path(out_dir, "rq2_main_fe_6domains.csv"))
message("Saved outputs/rq2/rq2_main_fe_6domains.csv")

# ==============================================================================
# TASK 2: Oster (2019) Selection-on-Unobservables Bounds (SCIE, MATH, READ, CMPS)
# ==============================================================================
message("\n=== TASK 2: Oster (2019) Selection-on-Unobservables Bounds ===")
oster_domains <- c("SCIE", "MATH", "READ", "CMPS")
oster_list <- list()

for (dom in oster_domains) {
  # Restrict to the EXACT common non-singleton sample of the Full FE + CPPK model
  x_long <- c(typ_cols, ctrl_cols, "PV{pv}CPPK")
  keep_common <- get_analytic_mask(dt, pv_prefix = dom, x_cols = x_long, fe_col = "CNTSCHID", n_pv = 10L)
  sub_o <- dt[keep_common]
  n_obs_o <- nrow(sub_o)
  n_fe_o  <- uniqueN(sub_o$CNTSCHID)
  n_cnt_o <- uniqueN(sub_o$CNT)

  # 1. Short OLS (uncontrolled, no FE) on exact common sample
  res_ols_short <- run_pisa_fe(
    sub_o, pv_prefix = dom, x_cols = typ_cols,
    fe_col = NULL, n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Oster_Short_OLS")
  )
  r2_ols_short <- calc_total_r2_pv(sub_o, dom, typ_cols, fe_col = NULL, n_pv = 10L)

  # 2. Short Within-School FE (AI typology only, no controls/CPPK) on exact common sample
  res_fe_short <- run_pisa_fe(
    sub_o, pv_prefix = dom, x_cols = typ_cols,
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "Oster_Short_FE")
  )
  r2_fe_short <- calc_total_r2_pv(sub_o, dom, typ_cols, fe_col = "CNTSCHID", n_pv = 10L)

  # 3. Long Within-School FE + Controls + CPPK (pull exact betas from Spec C, compute exact total R^2)
  res_long <- main_fe_dt[domain == dom & spec == "Spec_C_Typology_CPPK"]
  r2_long  <- calc_total_r2_pv(sub_o, dom, x_long, fe_col = "CNTSCHID", n_pv = 10L)

  for (trm in c("ai_is_aug_dom", "ai_is_off_dom")) {
    b_ols_s <- res_ols_short[term == trm, beta]
    b_fe_s  <- res_fe_short[term == trm, beta]
    b_l     <- res_long[term == trm, beta]
    se_l    <- res_long[term == trm, se]

    for (mult in c(1.3, 1.5)) {
      # Comparison A: Uncontrolled OLS -> Full Within-School FE + Controls + CPPK (exact total R^2)
      od_tot <- oster_delta(
        beta_short = b_ols_s, r2_short = r2_ols_short$r2_total,
        beta_long  = b_l,     r2_long  = r2_long$r2_total,
        r2_max_mult = mult, beta_target = 0
      )
      oster_list[[length(oster_list) + 1L]] <- data.table(
        domain = dom,
        term = trm,
        comparison = "OLS_Uncontrolled_to_FullFE_CPPK",
        r2_scale = "total_R2",
        r2_max_mult = mult,
        beta_short = od_tot$beta_short,
        r2_short = od_tot$r2_short,
        beta_long = od_tot$beta_long,
        se_long = se_l,
        r2_long = od_tot$r2_long,
        r2_max = od_tot$r2_max,
        delta = od_tot$delta,
        beta_star_d1 = od_tot$beta_star_d1,
        n_obs = n_obs_o,
        n_fe = n_fe_o,
        n_cnt = n_cnt_o
      )

      # Comparison B: Within-School FE (AI only) -> Full Within-School FE + Controls + CPPK (within R^2)
      od_w <- oster_delta(
        beta_short = b_fe_s, r2_short = r2_fe_short$r2_within,
        beta_long  = b_l,    r2_long  = r2_long$r2_within,
        r2_max_mult = mult, beta_target = 0
      )
      oster_list[[length(oster_list) + 1L]] <- data.table(
        domain = dom,
        term = trm,
        comparison = "WithinFE_Short_to_FullFE_CPPK",
        r2_scale = "within_R2",
        r2_max_mult = mult,
        beta_short = od_w$beta_short,
        r2_short = od_w$r2_short,
        beta_long = od_w$beta_long,
        se_long = se_l,
        r2_long = od_w$r2_long,
        r2_max = od_w$r2_max,
        delta = od_w$delta,
        beta_star_d1 = od_w$beta_star_d1,
        n_obs = n_obs_o,
        n_fe = n_fe_o,
        n_cnt = n_cnt_o
      )
    }
  }
  rm(sub_o)
}

oster_dt <- rbindlist(oster_list, use.names = TRUE)
fwrite(oster_dt, file.path(out_dir, "rq2_oster_bounds.csv"))
message("Saved outputs/rq2/rq2_oster_bounds.csv")

# ==============================================================================
# TASK 3: Metacognitive Laziness / SRL Mechanism Test
# ==============================================================================
message("\n=== TASK 3: Metacognitive Laziness / SRL Mechanism Test ===")
srl_list <- list()

# Part 3a: AI typology & continuous AI -> SRL outcomes (Within-School FE, n_pv = 1L, 80-BRR)
for (srl_y in c("SELFREG", "GOALSET", "ST433Q06DA_rev")) {
  res_srl_a <- run_pisa_fe(
    dt, pv_prefix = srl_y, x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 1L, n_rep = 80L,
    meta = list(analysis_part = "3a_AI_to_SRL", outcome = srl_y, spec = "Typology_FE")
  )
  srl_list[[length(srl_list) + 1L]] <- res_srl_a

  res_srl_b <- run_pisa_fe(
    dt, pv_prefix = srl_y, x_cols = c(cont_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 1L, n_rep = 80L,
    meta = list(analysis_part = "3a_AI_to_SRL", outcome = srl_y, spec = "Continuous_FE")
  )
  srl_list[[length(srl_list) + 1L]] <- res_srl_b
}

# Part 3b: Attenuation of Augmentation vs. Offloading gap in SCIE and CMPS when adding SELFREG + ST433Q06DA_rev
# Evaluated on the EXACT common non-singleton sample with non-missing SELFREG and ST433Q06DA_rev
srl_controls <- c("SELFREG", "ST433Q06DA_rev")
for (dom in c("SCIE", "CMPS")) {
  keep_srl <- get_analytic_mask(dt, pv_prefix = dom, x_cols = c(typ_cols, ctrl_cols, srl_controls),
                                fe_col = "CNTSCHID", n_pv = 10L)
  sub_srl <- dt[keep_srl]

  # Base model on common SRL sample (ref = Non/Rare)
  res_base <- run_pisa_fe(
    sub_srl, pv_prefix = dom, x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(analysis_part = "3b_SRL_Attenuation", outcome = dom, spec = "Base_CommonSRLSample")
  )
  # Base model contrast (ref = Offloading-Dominant)
  res_base_c <- run_pisa_fe(
    sub_srl, pv_prefix = dom, x_cols = c(typ_ref_off, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(analysis_part = "3b_SRL_Attenuation", outcome = dom, spec = "Base_CommonSRLSample")
  )[term == "ai_is_aug_dom"]
  res_base_c[, term := "aug_minus_off_contrast"]

  # SRL-adjusted model (ref = Non/Rare)
  res_adj <- run_pisa_fe(
    sub_srl, pv_prefix = dom, x_cols = c(typ_cols, ctrl_cols, srl_controls),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(analysis_part = "3b_SRL_Attenuation", outcome = dom, spec = "Plus_SELFREG_TryOwn")
  )
  # SRL-adjusted contrast (ref = Offloading-Dominant)
  res_adj_c <- run_pisa_fe(
    sub_srl, pv_prefix = dom, x_cols = c(typ_ref_off, ctrl_cols, srl_controls),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(analysis_part = "3b_SRL_Attenuation", outcome = dom, spec = "Plus_SELFREG_TryOwn")
  )[term == "ai_is_aug_dom"]
  res_adj_c[, term := "aug_minus_off_contrast"]

  srl_list[[length(srl_list) + 1L]] <- rbindlist(list(res_base, res_base_c, res_adj, res_adj_c), use.names = TRUE)
  rm(sub_srl)
}

srl_dt <- rbindlist(srl_list, use.names = TRUE, fill = TRUE)
fwrite(srl_dt, file.path(out_dir, "rq2_srl_mechanism.csv"))
message("Saved outputs/rq2/rq2_srl_mechanism.csv")

# ==============================================================================
# TASK 4: Equity Heterogeneity (SCIE & CMPS, Within-School FE, 10-PV + 80-BRR)
# ==============================================================================
message("\n=== TASK 4: Equity Heterogeneity (Interactions & Stratified Splits) ===")
het_list <- list()

for (dom in c("SCIE", "CMPS")) {
  # 4a. Interactions within schools
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols, "off_x_escs", "bal_x_escs", "aug_x_escs"),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Interaction", stratum = "AI_x_ESCS")
  )
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols, "off_x_male", "bal_x_male", "aug_x_male"),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Interaction", stratum = "AI_x_MALE")
  )
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols, "off_x_immig", "bal_x_immig", "aug_x_immig"),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Interaction", stratum = "AI_x_IMMIG")
  )

  # 4b. Stratified splits: Rural vs. City, OECD vs. Partner
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt[sch_urban == "Rural"], pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Stratified_Urbanicity", stratum = "Rural")
  )
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt[sch_urban == "City"], pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Stratified_Urbanicity", stratum = "City")
  )
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt[OECD == 1L], pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Stratified_OECD", stratum = "OECD")
  )
  het_list[[length(het_list) + 1L]] <- run_pisa_fe(
    dt[OECD == 0L], pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, het_type = "Stratified_OECD", stratum = "Partner")
  )
}

het_dt <- rbindlist(het_list, use.names = TRUE, fill = TRUE)
fwrite(het_dt, file.path(out_dir, "rq2_heterogeneity.csv"))
message("Saved outputs/rq2/rq2_heterogeneity.csv")

# ==============================================================================
# TASK 5: Leave-One-Out (LOO) School Peer AI Context Sensitivity Check
# ==============================================================================
message("\n=== TASK 5: Leave-One-Out School Peer AI Context Check ===")
peer_list <- list()

for (dom in c("SCIE", "CMPS")) {
  # Country FE (controlling for sch_escs) to identify genuine peer-context associations
  # without mechanical within-school LOO exclusion bias (Angrist 2014)
  peer_list[[length(peer_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c("ai_qual_idx", ctrl_cols, "sch_escs"),
    fe_col = "CNT", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "CntFE_Base_Qual")
  )
  peer_list[[length(peer_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c("ai_qual_idx", "peer_ai_qual_loo", ctrl_cols, "sch_escs"),
    fe_col = "CNT", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "CntFE_Plus_PeerQualLOO")
  )
  peer_list[[length(peer_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c(typ_cols, "peer_ai_off_loo", ctrl_cols, "sch_escs"),
    fe_col = "CNT", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "CntFE_Typology_Plus_PeerOffLOO")
  )
  # Within-School FE interaction with school peer AI quality context (main peer effect absorbed by School FE)
  peer_list[[length(peer_list) + 1L]] <- run_pisa_fe(
    dt, pv_prefix = dom,
    x_cols = c("ai_qual_idx", "qual_x_sch_qual", ctrl_cols),
    fe_col = "CNTSCHID", n_pv = 10L, n_rep = 80L,
    meta = list(domain = dom, spec = "SchFE_Qual_x_SchPeerQual")
  )
}

peer_dt <- rbindlist(peer_list, use.names = TRUE, fill = TRUE)
fwrite(peer_dt, file.path(out_dir, "rq2_peer_ai_check.csv"))
message("Saved outputs/rq2/rq2_peer_ai_check.csv")

total_min <- round((proc.time() - t_start_all)[3] / 60, 2)
message(sprintf("\n=== ALL RQ2 MODELS COMPLETED in %.2f minutes ===", total_min))
