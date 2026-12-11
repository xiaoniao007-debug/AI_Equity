#!/usr/bin/env Rscript
# ==============================================================================
# scripts/08_rq4_talis_pisa_linkage.R
# Phase 3 — RQ4: Cross-Survey Linkage (TALIS 2024 Teachers x PISA 2025 Students
# + World Bank WDI Macro Controls)
#
# Outputs (under outputs/rq4/):
#   - rq4_country_linkage_48sys.csv
#   - rq4_country_regressions.csv
#   - rq4_crosslevel_interactions.csv
#   - rq4_summary.md (written after inspecting results)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

ROOT <- "."
OUT_DIR <- file.path(ROOT, "outputs", "rq4")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(ROOT, "scripts", "lib_pisa_stats.R"))

t0 <- proc.time()[3]
cat("=== RQ4: TALIS 2024 x PISA 2025 Cross-Survey Linkage ===\n")

# ==============================================================================
# PART 1: COUNTRY-LEVEL CROSS-SURVEY ANALYSIS (48 OVERLAPPING NATIONAL SYSTEMS)
# ==============================================================================
pisa_cnt <- fread(file.path(ROOT, "outputs", "baseline", "country_ai_summary.csv"))
talis    <- fread(file.path(ROOT, "data", "external", "talis2024_country_summary.csv"))
wdi      <- fread(file.path(ROOT, "data", "external", "worldbank_wdi_macro.csv"))

# Exclude subnational TALIS participants (CAB, CSH); map XKX -> KSV for PISA match
talis_nat <- talis[is_subnational == 0L]
talis_nat[, CNT := fifelse(CNTRY == "XKX", "KSV", CNTRY)]

wdi_map <- copy(wdi)
wdi_map[, CNT := fifelse(iso3 == "XKX", "KSV", iso3)]

# Prefix TALIS & WDI columns cleanly for the 48-system merged table
talis_keep <- c(
  "CNT", "CNTRY", "iso3_wdi", "n_teachers", "n_schools", "n_valid_ai",
  "ai_use_pct", "ai_use_se", "ai_pl_pct", "ai_pl_se", "ai_pl_elig_pct",
  "ai_need_pct", "bar_infra_pct", "bar_infra_se", "bar_skill_pct", "bar_skill_se",
  "bar_ban_pct", "paired_si_pp", "paired_si_se", "pos_belief_mean",
  "risk_belief_mean", "opt_nonadopter_pct"
)
talis_sub <- talis_nat[, ..talis_keep]
setnames(
  talis_sub,
  old = setdiff(talis_keep, c("CNT", "CNTRY", "iso3_wdi")),
  new = paste0("talis_", setdiff(talis_keep, c("CNT", "CNTRY", "iso3_wdi")))
)

wdi_keep <- c(
  "CNT", "wb_region", "wb_income_level",
  "gdp_pcap_ppp_const2021", "log_gdp_pcap_ppp_const2021",
  "internet_users_pct", "gov_edu_exp_gdp_pct", "gov_edu_exp_gdp_pct_ext2015",
  "gini_index", "gini_index_ext2015"
)
wdi_sub <- wdi_map[, ..wdi_keep]

df48 <- merge(pisa_cnt, talis_sub, by = "CNT", all = FALSE)
df48 <- merge(df48, wdi_sub, by = "CNT", all.x = TRUE)
setorder(df48, CNT)

cat(sprintf("[Part 1] Matched national systems: N = %d (OECD = %d, Partner = %d)\n",
            nrow(df48), sum(df48$OECD == 1L), sum(df48$OECD == 0L)))
stopifnot(nrow(df48) == 48L)

fwrite(df48, file.path(OUT_DIR, "rq4_country_linkage_48sys.csv"))

# Helper: run OLS + standardized beta + partial r + LOO stability
run_country_reg <- function(dat, y_col, x_col, controls = character(0), spec_name = "bivariate") {
  cols <- c("CNT", y_col, x_col, controls)
  sub <- dat[complete.cases(dat[, ..cols])]
  n <- nrow(sub)
  if (n < 10L) return(NULL)

  # Unstandardized model
  f_raw <- as.formula(paste(y_col, "~", paste(c(x_col, controls), collapse = " + ")))
  fit_raw <- lm(f_raw, data = sub)
  sm_raw <- summary(fit_raw)$coefficients
  beta_raw <- sm_raw[x_col, "Estimate"]
  se_raw   <- sm_raw[x_col, "Std. Error"]
  t_val    <- sm_raw[x_col, "t value"]
  p_val    <- sm_raw[x_col, "Pr(>|t|)"]
  r2_adj   <- summary(fit_raw)$adj.r.squared

  # Standardized model (z-scored y and x)
  sub_z <- copy(sub)
  for (cc in c(y_col, x_col, controls)) {
    v <- sub_z[[cc]]
    sub_z[, (cc) := (v - mean(v)) / sd(v)]
  }
  fit_z <- lm(f_raw, data = sub_z)
  sm_z <- summary(fit_z)$coefficients
  beta_std <- sm_z[x_col, "Estimate"]
  se_std   <- sm_z[x_col, "Std. Error"]

  # Partial correlation (or Pearson r if bivariate)
  if (length(controls) == 0L) {
    r_part <- cor(sub[[y_col]], sub[[x_col]])
  } else {
    f_ctrl_y <- as.formula(paste(y_col, "~", paste(controls, collapse = " + ")))
    f_ctrl_x <- as.formula(paste(x_col, "~", paste(controls, collapse = " + ")))
    r_part <- cor(resid(lm(f_ctrl_y, data = sub)), resid(lm(f_ctrl_x, data = sub)))
  }

  # Leave-one-country-out (LOO) jackknife on standardized beta & p-value
  loo_betas <- numeric(n)
  loo_ps    <- numeric(n)
  for (i in seq_len(n)) {
    fi <- lm(f_raw, data = sub_z[-i])
    si <- summary(fi)$coefficients
    loo_betas[i] <- si[x_col, "Estimate"]
    loo_ps[i]    <- si[x_col, "Pr(>|t|)"]
  }

  data.table(
    spec = spec_name,
    outcome = y_col,
    predictor = x_col,
    n_cnt = n,
    r_or_partial_r = round(r_part, 4),
    beta_raw = round(beta_raw, 5),
    se_raw = round(se_raw, 5),
    beta_std = round(beta_std, 4),
    se_std = round(se_std, 4),
    t_val = round(t_val, 3),
    p_val = signif(p_val, 4),
    adj_r2 = round(r2_adj, 4),
    loo_beta_min = round(min(loo_betas), 4),
    loo_beta_max = round(max(loo_betas), 4),
    loo_p_max = signif(max(loo_ps), 4)
  )
}

talis_preds <- c(
  "talis_ai_use_pct", "talis_ai_pl_pct", "talis_bar_skill_pct",
  "talis_bar_ban_pct", "talis_bar_infra_pct", "talis_paired_si_pp",
  "talis_pos_belief_mean", "talis_risk_belief_mean"
)

pisa_outs <- c(
  "ai_any_wk_pct", "ai_qual_idx_mean", "typ_aug_dom_pct",
  "typ_off_dom_pct", "ai_eval_often_pct", "escs_q4_q1_qual_diff",
  "escs_q4_q1_aug_pp", "escs_q4_q1_eval_pp"
)

specs <- list(
  bivariate       = character(0),
  wdi_gdp_only    = c("log_gdp_pcap_ppp_const2021"),
  wdi_adj         = c("log_gdp_pcap_ppp_const2021", "internet_users_pct"),
  wdi_plus_eduexp = c("log_gdp_pcap_ppp_const2021", "internet_users_pct", "gov_edu_exp_gdp_pct_ext2015")
)

reg_list <- list()
idx <- 1L
for (sp_name in names(specs)) {
  ctrls <- specs[[sp_name]]
  for (y_col in pisa_outs) {
    for (x_col in talis_preds) {
      res <- run_country_reg(df48, y_col, x_col, controls = ctrls, spec_name = sp_name)
      if (!is.null(res)) {
        reg_list[[idx]] <- res
        idx <- idx + 1L
      }
    }
  }
}
cnt_regs <- rbindlist(reg_list)
fwrite(cnt_regs, file.path(OUT_DIR, "rq4_country_regressions.csv"))
cat(sprintf("[Part 1] Saved %d country-level regression rows to rq4_country_regressions.csv\n", nrow(cnt_regs)))

# Print top significant WDI-adjusted associations
cat("\n--- Top WDI-adjusted country-level associations (p < 0.05) ---\n")
top_sig <- cnt_regs[spec == "wdi_adj" & p_val < 0.05][order(p_val)]
print(top_sig[, .(outcome, predictor, n_cnt, r_or_partial_r, beta_std, p_val, loo_p_max)])

# ==============================================================================
# PART 2: STUDENT-LEVEL CROSS-LEVEL INTERACTIONS (47-48 SYSTEMS, SENWT + 80 BRR
#         + COUNTRY-CLUSTERED CR1 SE CHECK)
# ==============================================================================
cat("\n[Part 2] Loading pisa2025_analytic.rds for student-level cross-level models...\n")
dt_all <- readRDS(file.path(ROOT, "data", "processed", "pisa2025_analytic.rds"))
if (!is.data.table(dt_all)) setDT(dt_all)

# Subset to the 48 overlapping TALIS national systems
dt48 <- dt_all[CNT %in% df48$CNT]
cat(sprintf("[Part 2] Subset to 48 TALIS-overlapping CNTs: N = %d students across %d CNTs\n",
            nrow(dt48), uniqueN(dt48$CNT)))
rm(dt_all); gc(verbose = FALSE)

# Standardize Level-3 TALIS & WDI predictors across the 48 systems (1 SD = 1 country-level SD)
l3_stats <- df48[, .(
  CNT,
  z_talis_ai_pl     = as.numeric(scale(talis_ai_pl_pct)),
  z_talis_bar_skill = as.numeric(scale(talis_bar_skill_pct)),
  z_talis_bar_ban   = as.numeric(scale(talis_bar_ban_pct)),
  z_talis_ai_use    = as.numeric(scale(talis_ai_use_pct)),
  z_log_gdp         = as.numeric(scale(log_gdp_pcap_ppp_const2021)),
  z_internet        = as.numeric(scale(internet_users_pct))
)]
dt48 <- merge(dt48, l3_stats, by = "CNT", all.x = TRUE)

# Helper: country-clustered CR1 SEs for weighted OLS or country-FE model
# Supports 1 outcome or M=10 PVs (Rubin's Rules combining CR1 sampling var + imputation var)
calc_cluster_cr1 <- function(sub_dt, pv_cols, x_cols, fe_col = NULL, cluster_col = "CNT",
                             w_col = "W_FSTUWT", senate_cnt_col = "CNT", senate_target = 5000) {
  n <- nrow(sub_dt)
  M <- length(pv_cols)
  p <- length(x_cols)

  # Compute exact senate weight vector matching .get_weight_matrices
  w0 <- as.numeric(sub_dt[[w_col]])
  cnt_vec <- sub_dt[[senate_cnt_col]]
  cnt_fac <- match(cnt_vec, unique(cnt_vec))
  G_sen <- max(cnt_fac)
  s0 <- as.numeric(rowsum(w0, cnt_fac, reorder = TRUE))
  w0 <- w0 * (senate_target / s0)[cnt_fac]

  X_raw <- as.matrix(sub_dt[, ..x_cols])
  storage.mode(X_raw) <- "double"
  Y_raw <- as.matrix(sub_dt[, ..pv_cols])
  storage.mode(Y_raw) <- "double"

  use_fe <- !is.null(fe_col)
  if (use_fe) {
    fe_fac <- match(sub_dt[[fe_col]], unique(sub_dt[[fe_col]]))
    n_fe <- max(fe_fac)
    S <- sparseMatrix(i = fe_fac, j = seq_len(n), x = 1, dims = c(n_fe, n))
    sw_g <- as.numeric(S %*% w0)
    inv_sw <- ifelse(sw_g > 0, 1 / sw_g, 0)
    muX <- as.matrix(S %*% (X_raw * w0)) * inv_sw
    muY <- as.matrix(S %*% (Y_raw * w0)) * inv_sw
    Xd <- X_raw - muX[fe_fac, , drop = FALSE]
    Yd <- Y_raw - muY[fe_fac, , drop = FALSE]
    XtWX <- crossprod(Xd, Xd * w0)
    bread <- .safe_solve(XtWX, diag(p))
    beta_mat <- bread %*% crossprod(Xd, Yd * w0)
    resid_mat <- Yd - Xd %*% beta_mat
    x_idx <- seq_len(p)
  } else {
    Xd <- cbind(1, X_raw)
    XtWX <- crossprod(Xd, Xd * w0)
    bread <- .safe_solve(XtWX, diag(p + 1L))
    beta_full <- bread %*% crossprod(Xd, Y_raw * w0)
    resid_mat <- Y_raw - Xd %*% beta_full
    beta_mat <- beta_full[-1L, , drop = FALSE]
    x_idx <- seq_len(p) + 1L
  }

  # Cluster-robust sandwich (CR1 small-sample correction G/(G-1) * (N-1)/(N-K))
  cl_fac <- match(sub_dt[[cluster_col]], unique(sub_dt[[cluster_col]]))
  G <- max(cl_fac)
  S_cl <- sparseMatrix(i = cl_fac, j = seq_len(n), x = 1, dims = c(G, n))
  K_df <- if (use_fe) (p + n_fe) else (p + 1L)
  c_adj <- (G / (G - 1)) * ((n - 1) / max(1, n - K_df))

  var_cl_pvs <- matrix(NA_real_, nrow = p, ncol = M)
  for (m in seq_len(M)) {
    # Score matrix: n x ncol(Xd)
    U <- Xd * (w0 * resid_mat[, m])
    U_g <- as.matrix(S_cl %*% U) # G x ncol(Xd)
    meat <- crossprod(U_g)
    V_cr1 <- c_adj * (bread %*% meat %*% bread)
    var_cl_pvs[, m] <- diag(V_cr1)[x_idx]
  }

  beta_mean <- rowMeans(beta_mat)
  v_samp <- rowMeans(var_cl_pvs)
  v_imp  <- if (M > 1L) apply(beta_mat, 1L, var) else rep(0, p)
  se_cl  <- sqrt(v_samp + (1 + 1 / M) * v_imp)
  t_cl   <- beta_mean / se_cl
  p_cl   <- 2 * pt(-abs(t_cl), df = G - 1L)

  data.table(
    term = x_cols,
    n_clusters = G,
    se_cluster_cnt = se_cl,
    t_cluster_cnt = t_cl,
    p_cluster_cnt = p_cl
  )
}

# Wrapper to run both Fay-BRR (lib_pisa_stats.R) and Country-Clustered CR1 on identical sample
run_crosslevel_model <- function(dt, model_id, outcome_label, pv_prefix, n_pv,
                                 x_cols, fe_col, focal_mod_name, interaction_terms) {
  pv_cols <- if (n_pv == 1L) pv_prefix else paste0("PV", seq_len(n_pv), pv_prefix)
  req_cols <- unique(c(pv_cols, x_cols, "W_FSTUWT", "CNT", fe_col))
  keep <- complete.cases(dt[, ..req_cols]) & (as.numeric(dt$W_FSTUWT) > 0)
  sub <- dt[keep]

  # Drop singleton FE if needed
  if (!is.null(fe_col)) {
    fe_cnt <- sub[, .N, by = fe_col]
    sub <- sub[get(fe_col) %in% fe_cnt[N >= 2L][[fe_col]]]
  }

  brr_res <- pisa_pv_brr_fe(
    dt = sub,
    pv_prefix = pv_prefix,
    x_cols = x_cols,
    fe_col = fe_col,
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_pv = n_pv,
    n_rep = 80L,
    fay = 0.5,
    senate_cnt_col = "CNT"
  )

  cl_res <- calc_cluster_cr1(
    sub_dt = sub,
    pv_cols = pv_cols,
    x_cols = x_cols,
    fe_col = fe_col,
    cluster_col = "CNT",
    w_col = "W_FSTUWT",
    senate_cnt_col = "CNT"
  )

  out <- merge(brr_res, cl_res, by = "term", sort = FALSE)
  out[, `:=`(
    model_id = model_id,
    outcome = outcome_label,
    n_pv = n_pv,
    fe_spec = if (is.null(fe_col)) "Pooled_MacroCtrl" else paste0("FE_", fe_col),
    focal_moderator = focal_mod_name
  )]
  # Keep focal terms (ESCS, moderator, interactions, GDP interaction)
  keep_terms <- unique(c("ESCS", focal_mod_name, interaction_terms, "z_log_gdp", "z_internet", "ai_qual_idx"))
  out <- out[term %in% keep_terms]
  setcolorder(out, c(
    "model_id", "outcome", "n_pv", "fe_spec", "focal_moderator", "term",
    "beta", "se", "t", "p", "se_cluster_cnt", "t_cluster_cnt", "p_cluster_cnt",
    "se_samp", "se_imp", "n_obs", "n_clusters", "n_fe", "r2_within"
  ))
  out
}

# Precompute interaction columns in dt48
dt48[, `:=`(
  escs_x_talis_pl     = ESCS * z_talis_ai_pl,
  escs_x_talis_skill  = ESCS * z_talis_bar_skill,
  escs_x_talis_ban    = ESCS * z_talis_bar_ban,
  escs_x_log_gdp      = ESCS * z_log_gdp,
  qual_x_talis_pl     = ai_qual_idx * z_talis_ai_pl,
  qual_x_talis_skill  = ai_qual_idx * z_talis_bar_skill,
  qual_x_talis_ban    = ai_qual_idx * z_talis_bar_ban,
  qual_x_log_gdp      = ai_qual_idx * z_log_gdp
)]

cl_results <- list()
k <- 1L

ai_outcomes <- c("ai_qual_idx", "ai_is_aug_dom", "ai_is_off_dom", "ai_eval_often")
talis_mods <- list(
  list(mod = "z_talis_ai_pl",     inter = "escs_x_talis_pl",    label = "TALIS_ai_pl_pct"),
  list(mod = "z_talis_bar_skill", inter = "escs_x_talis_skill", label = "TALIS_bar_skill_pct"),
  list(mod = "z_talis_bar_ban",   inter = "escs_x_talis_ban",   label = "TALIS_bar_ban_pct")
)

cat("[Part 2A] Running Student AI Outcomes x TALIS Moderators (Pooled Macro + Country FE)...\n")
for (y_col in ai_outcomes) {
  for (tm in talis_mods) {
    # Model A: Pooled with macro controls (identifies main effect + cross-level interaction)
    x_pooled <- c(
      "ESCS", tm$mod, tm$inter, "z_log_gdp", "escs_x_log_gdp", "z_internet",
      "MALE", "immig_any", "sch_escs"
    )
    cl_results[[k]] <- run_crosslevel_model(
      dt = dt48,
      model_id = paste0("AI_", y_col, "_", tm$label, "_Pooled"),
      outcome_label = y_col,
      pv_prefix = y_col,
      n_pv = 1L,
      x_cols = x_pooled,
      fe_col = NULL,
      focal_mod_name = tm$mod,
      interaction_terms = c(tm$inter, "escs_x_log_gdp")
    )
    k <- k + 1L

    # Model B: Country FE (absorbs all country unobservables; cleanly identifies ESCS x TALIS net of ESCS x GDP)
    x_fe <- c("ESCS", tm$inter, "escs_x_log_gdp", "MALE", "immig_any", "sch_escs")
    cl_results[[k]] <- run_crosslevel_model(
      dt = dt48,
      model_id = paste0("AI_", y_col, "_", tm$label, "_CntFE"),
      outcome_label = y_col,
      pv_prefix = y_col,
      n_pv = 1L,
      x_cols = x_fe,
      fe_col = "CNT",
      focal_mod_name = tm$mod,
      interaction_terms = c(tm$inter, "escs_x_log_gdp")
    )
    k <- k + 1L
  }
}

cat("[Part 2B] Running 10-PV Cognitive (SCIE & CMPS LDW) x TALIS Cross-Level Models...\n")
pv_domains <- c("SCIE", "CMPS")
pv_mods <- list(
  list(mod = "z_talis_ai_pl",     escs_int = "escs_x_talis_pl",    qual_int = "qual_x_talis_pl",    label = "TALIS_ai_pl_pct"),
  list(mod = "z_talis_bar_skill", escs_int = "escs_x_talis_skill", qual_int = "qual_x_talis_skill", label = "TALIS_bar_skill_pct")
)

for (dom in pv_domains) {
  for (pm in pv_mods) {
    # 1. ESCS x TALIS + AI_qual x TALIS under Country FE (controlling for ESCS x GDP & AI_qual x GDP)
    x_pv_fe <- c(
      "ESCS", pm$escs_int, "escs_x_log_gdp",
      "ai_qual_idx", pm$qual_int, "qual_x_log_gdp",
      "AIUSESCH", "MALE", "immig_any", "sch_escs"
    )
    cl_results[[k]] <- run_crosslevel_model(
      dt = dt48,
      model_id = paste0("PV_", dom, "_", pm$label, "_CntFE"),
      outcome_label = dom,
      pv_prefix = dom,
      n_pv = 10L,
      x_cols = x_pv_fe,
      fe_col = "CNT",
      focal_mod_name = pm$mod,
      interaction_terms = c(pm$escs_int, "escs_x_log_gdp", pm$qual_int, "qual_x_log_gdp")
    )
    k <- k + 1L
  }
}

cl_all <- rbindlist(cl_results, use.names = TRUE, fill = TRUE)
# Round numeric columns cleanly for CSV
num_cols <- c("beta", "se", "t", "se_cluster_cnt", "t_cluster_cnt", "se_samp", "se_imp", "r2_within")
for (nc in num_cols) cl_all[, (nc) := round(get(nc), 5)]
cl_all[, `:=`(p = signif(p, 4), p_cluster_cnt = signif(p_cluster_cnt, 4))]

fwrite(cl_all, file.path(OUT_DIR, "rq4_crosslevel_interactions.csv"))
cat(sprintf("[Part 2] Saved %d cross-level interaction rows to rq4_crosslevel_interactions.csv\n", nrow(cl_all)))

cat("\n--- Key Cross-Level Interaction Terms (Country FE) ---\n")
print(cl_all[
  fe_spec == "FE_CNT" & grepl("^(escs_x_talis|qual_x_talis)", term),
  .(outcome, term, beta, se_brr = se, p_brr = p, se_cl = se_cluster_cnt, p_cl = p_cluster_cnt, n_obs, n_clusters)
])

cat(sprintf("\n=== RQ4 complete in %.1f sec ===\n", proc.time()[3] - t0))
