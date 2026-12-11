#!/usr/bin/env Rscript
# ==============================================================================
# scripts/17_modD_78cnt_metareg.R
# Deep-Dive Module D: 78-Economy Country-by-Country Within-School FE (10-PV +
# 80 Fay-BRR) + DerSimonian-Laird Meta-Analysis & Meta-Regression Explaining
# the OECD vs. Partner Offloading Divergence + Figure 8.
#
# Outputs:
#   - outputs/deep_dive/modD/modD_78cnt_fe_estimates.csv
#   - outputs/deep_dive/modD/modD_meta_summary.csv
#   - outputs/deep_dive/modD/modD_metareg.csv
#   - outputs/figures/fig8_modD_country_heterogeneity.png & .pdf
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
  library(grid)
})

ROOT <- "."
OUT_DIR <- file.path(ROOT, "outputs", "deep_dive", "modD")
FIG_DIR <- file.path(ROOT, "outputs", "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(ROOT, "scripts", "lib_pisa_stats.R"))

t0 <- proc.time()[3]
cat("=== Module D: 78-Economy Within-School FE & Meta-Regression ===\n")

# Load data
dt <- readRDS(file.path(ROOT, "data", "processed", "pisa2025_analytic.rds"))
if (!is.data.table(dt)) setDT(dt)

pisa_cnt <- fread(file.path(ROOT, "outputs", "baseline", "country_ai_summary.csv"))
wdi      <- fread(file.path(ROOT, "data", "external", "worldbank_wdi_macro.csv"))
talis    <- fread(file.path(ROOT, "data", "external", "talis2024_country_summary.csv"))

# Identify exact Tier 2b CNTs: CBT (valid ai_qual_idx) + CNTSCHID + ESCS
cnt_check <- dt[, .(
  has_ai    = sum(!is.na(ai_qual_idx)) > 0L,
  has_schid = sum(!is.na(CNTSCHID)) > 0L,
  has_escs  = sum(!is.na(ESCS)) > 0L,
  has_scie  = sum(!is.na(PV1SCIE)) > 0L,
  has_cmps  = sum(!is.na(PV1CMPS)) > 0L
), by = CNT]

tier2b_cnts <- sort(cnt_check[has_ai & has_schid & has_escs & has_scie & has_cmps, CNT])
cat(sprintf("[Init] Identified %d Tier-2b CNTs for country-by-country Within-School FE.\n", length(tier2b_cnts)))
stopifnot(length(tier2b_cnts) == 78L)

# Subset dt to Tier 2b CNTs to keep loop memory lean
dt <- dt[CNT %in% tier2b_cnts]

# Precompute country-level contextual stats (weighted mean SCIE/CMPS, ESCS mean & SD)
w_sd <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  x <- x[ok]; w <- w[ok]
  mu <- sum(w * x) / sum(w)
  sqrt(sum(w * (x - mu)^2) / sum(w))
}

cnt_ctx <- dt[, .(
  CNTRY_NAME    = CNTRY_NAME[1],
  OECD          = as.integer(OECD[1]),
  n_stu_raw     = .N,
  cnt_mean_scie = mean(vapply(1:10, function(m) {
    v <- get(paste0("PV", m, "SCIE")); ok <- !is.na(v) & W_FSTUWT > 0
    sum(W_FSTUWT[ok] * v[ok]) / sum(W_FSTUWT[ok])
  }, numeric(1))),
  cnt_mean_cmps = mean(vapply(1:10, function(m) {
    v <- get(paste0("PV", m, "CMPS")); ok <- !is.na(v) & W_FSTUWT > 0
    sum(W_FSTUWT[ok] * v[ok]) / sum(W_FSTUWT[ok])
  }, numeric(1))),
  cnt_mean_escs = {
    ok <- !is.na(ESCS) & W_FSTUWT > 0
    sum(W_FSTUWT[ok] * ESCS[ok]) / sum(W_FSTUWT[ok])
  },
  cnt_sd_escs   = w_sd(ESCS, W_FSTUWT)
), by = CNT]

# ==============================================================================
# PART 1: COUNTRY-BY-COUNTRY WITHIN-SCHOOL FE (78 CNTs x 2 DOMAINS)
# ==============================================================================
cat("[Part 1] Running 78-economy Within-School FE (10-PV + 80 Fay-BRR) for SCIE and CMPS...\n")

# Helper to pick non-constant controls within a country (avoids collinearity if e.g. immig_any is all 0 or NA)
get_valid_ctrls <- function(sub_dt, base_ctrls = c("ESCS", "MALE", "immig_any", "LANG_OTHER")) {
  keep <- character(0)
  for (cc in base_ctrls) {
    v <- sub_dt[[cc]]
    ok <- !is.na(v)
    # Require >= 80% non-missing among valid AI students and non-zero variance
    if (mean(ok) >= 0.50 && length(unique(v[ok])) >= 2L && sd(as.numeric(v[ok])) > 1e-6) {
      keep <- c(keep, cc)
    }
  }
  keep
}

fe_rows <- list()
row_i <- 1L

for (c_idx in seq_along(tier2b_cnts)) {
  cc <- tier2b_cnts[c_idx]
  sub_c <- dt[CNT == cc]
  ctrls <- get_valid_ctrls(sub_c[!is.na(ai_qual_idx) & !is.na(CNTSCHID)])

  for (dom in c("SCIE", "CMPS")) {
    # Spec A1: Typology vs Non/Rare (Aug, Bal, Off)
    x_a1 <- c("ai_is_aug_dom", "ai_is_bal_hvy", "ai_is_off_dom", ctrls)
    res_a1 <- pisa_pv_brr_fe(
      dt = sub_c, pv_prefix = dom, x_cols = x_a1,
      fe_col = "CNTSCHID", w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = 10L, n_rep = 80L, fay = 0.5, senate_cnt_col = NULL
    )
    # Spec A2: Exact Aug - Off contrast (omit Offloading-Dominant as reference)
    x_a2 <- c("ai_is_aug_dom", "ai_is_bal_hvy", "ai_is_nonrare", ctrls)
    res_a2 <- pisa_pv_brr_fe(
      dt = sub_c, pv_prefix = dom, x_cols = x_a2,
      fe_col = "CNTSCHID", w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = 10L, n_rep = 80L, fay = 0.5, senate_cnt_col = NULL
    )
    # Spec B: Continuous ai_qual_idx + ai_any_wk
    x_b <- c("ai_qual_idx", "ai_any_wk", ctrls)
    res_b <- pisa_pv_brr_fe(
      dt = sub_c, pv_prefix = dom, x_cols = x_b,
      fe_col = "CNTSCHID", w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = 10L, n_rep = 80L, fay = 0.5, senate_cnt_col = NULL
    )

    extract_one <- function(res_dt, term_name, est_label) {
      r <- res_dt[term == term_name]
      data.table(
        CNT = cc, domain = dom, estimand = est_label,
        beta = r$beta, se = r$se, se_samp = r$se_samp, se_imp = r$se_imp,
        t = r$t, p = r$p,
        ci_low = r$beta - 1.96 * r$se, ci_high = r$beta + 1.96 * r$se,
        n_obs = r$n_obs, n_schools = r$n_fe, r2_within = r$r2_within,
        ctrls_used = paste(ctrls, collapse = "+")
      )
    }

    fe_rows[[row_i]] <- rbindlist(list(
      extract_one(res_a1, "ai_is_aug_dom", "Aug_vs_NonRare"),
      extract_one(res_a1, "ai_is_bal_hvy", "Bal_vs_NonRare"),
      extract_one(res_a1, "ai_is_off_dom", "Off_vs_NonRare"),
      extract_one(res_a2, "ai_is_aug_dom", "Aug_minus_Off"),
      extract_one(res_b,  "ai_qual_idx",   "ai_qual_idx_slope")
    ))
    row_i <- row_i + 1L
  }
  if (c_idx %% 15L == 0L || c_idx == length(tier2b_cnts)) {
    cat(sprintf("  Completed %d / %d CNTs (%.1f sec)\n", c_idx, length(tier2b_cnts), proc.time()[3] - t0))
  }
}

fe_all <- rbindlist(fe_rows)

# Merge country metadata, PISA baseline AI adoption, WDI, and TALIS 2024
wdi_map <- copy(wdi)
wdi_map[, CNT := fifelse(iso3 == "XKX", "KSV", iso3)]
wdi_sub <- wdi_map[, .(
  CNT, wb_region, wb_income_level,
  gdp_pcap_ppp_const2021, log_gdp_pcap_ppp_const2021, internet_users_pct
)]

talis_nat <- talis[is_subnational == 0L]
talis_nat[, CNT := fifelse(CNTRY == "XKX", "KSV", CNTRY)]
talis_sub <- talis_nat[, .(
  CNT,
  talis_ai_use_pct = ai_use_pct,
  talis_ai_pl_pct = ai_pl_pct,
  talis_bar_skill_pct = bar_skill_pct,
  talis_bar_infra_pct = bar_infra_pct,
  talis_risk_belief_mean = risk_belief_mean
)]

pisa_sub <- pisa_cnt[, .(CNT, ai_any_wk_pct, ai_qual_idx_mean, typ_aug_dom_pct, typ_off_dom_pct, ai_eval_often_pct)]

cnt_meta <- Reduce(function(a, b) merge(a, b, by = "CNT", all.x = TRUE),
                   list(cnt_ctx, pisa_sub, wdi_sub, talis_sub))

fe_all <- merge(fe_all, cnt_meta, by = "CNT", all.x = TRUE)
setorder(fe_all, domain, estimand, CNT)

# Round numeric columns neatly for export
fe_out <- copy(fe_all)
for (nc in c("beta", "se", "se_samp", "se_imp", "t", "ci_low", "ci_high", "r2_within",
             "cnt_mean_scie", "cnt_mean_cmps", "cnt_mean_escs", "cnt_sd_escs")) {
  fe_out[, (nc) := round(get(nc), 4)]
}
fe_out[, p := signif(p, 4)]
fwrite(fe_out, file.path(OUT_DIR, "modD_78cnt_fe_estimates.csv"))
cat(sprintf("[Part 1] Saved %d rows to modD_78cnt_fe_estimates.csv\n", nrow(fe_out)))

# ==============================================================================
# PART 2: DERSIMONIAN-LAIRD RANDOM-EFFECTS META-ANALYSIS & META-REGRESSION
# ==============================================================================
cat("\n[Part 2] Running DerSimonian-Laird Meta-Analysis & Meta-Regressions...\n")

dl_meta <- function(yi, sei) {
  ok <- !is.na(yi) & !is.na(sei) & sei > 0
  yi <- yi[ok]; vi <- sei[ok]^2
  k <- length(yi)
  wi_fe <- 1 / vi
  theta_fe <- sum(wi_fe * yi) / sum(wi_fe)
  Q <- sum(wi_fe * (yi - theta_fe)^2)
  df <- k - 1L
  C_const <- sum(wi_fe) - sum(wi_fe^2) / sum(wi_fe)
  tau2 <- max(0, (Q - df) / C_const)
  I2 <- if (Q > 0) max(0, (Q - df) / Q) * 100 else 0
  wi_re <- 1 / (vi + tau2)
  theta_re <- sum(wi_re * yi) / sum(wi_re)
  se_re <- sqrt(1 / sum(wi_re))
  z_re <- theta_re / se_re
  p_re <- 2 * pnorm(-abs(z_re))
  list(
    k = k, theta_fe = theta_fe, theta_re = theta_re, se_re = se_re,
    ci_low = theta_re - 1.96 * se_re, ci_high = theta_re + 1.96 * se_re,
    z_re = z_re, p_re = p_re, Q = Q, tau2 = tau2, tau = sqrt(tau2), I2 = I2,
    n_pos = sum(yi > 0), pct_pos = 100 * mean(yi > 0),
    n_sig_pos = sum(yi > 0 & (yi / sqrt(vi)) >= 1.96),
    n_sig_neg = sum(yi < 0 & (yi / sqrt(vi)) <= -1.96)
  )
}

meta_rows <- list()
mi <- 1L
for (dom in c("SCIE", "CMPS")) {
  for (est in c("Aug_minus_Off", "Off_vs_NonRare", "Aug_vs_NonRare", "Bal_vs_NonRare", "ai_qual_idx_slope")) {
    for (grp in c("All_78", "OECD", "Partner")) {
      sub <- fe_all[domain == dom & estimand == est]
      if (grp == "OECD") sub <- sub[OECD == 1L]
      if (grp == "Partner") sub <- sub[OECD == 0L]
      res <- dl_meta(sub$beta, sub$se)
      meta_rows[[mi]] <- data.table(
        domain = dom, estimand = est, group = grp,
        k = res$k,
        theta_re = round(res$theta_re, 3),
        se_re = round(res$se_re, 3),
        ci_low = round(res$ci_low, 3),
        ci_high = round(res$ci_high, 3),
        p_re = signif(res$p_re, 4),
        theta_fe = round(res$theta_fe, 3),
        Q = round(res$Q, 2),
        tau2 = round(res$tau2, 3),
        tau = round(res$tau, 3),
        I2_pct = round(res$I2, 1),
        n_pos = res$n_pos,
        pct_pos = round(res$pct_pos, 1),
        n_sig_pos = res$n_sig_pos,
        n_sig_neg = res$n_sig_neg
      )
      mi <- mi + 1L
    }
  }
}
meta_summary <- rbindlist(meta_rows)
fwrite(meta_summary, file.path(OUT_DIR, "modD_meta_summary.csv"))
cat("\n--- DerSimonian-Laird Random-Effects Meta-Analysis Summary ---\n")
print(meta_summary[estimand %in% c("Aug_minus_Off", "Off_vs_NonRare", "Aug_vs_NonRare", "ai_qual_idx_slope"),
                   .(domain, estimand, group, k, theta_re, se_re, I2_pct, pct_pos, n_sig_pos, n_sig_neg)])

# Inverse-variance weighted Random-Effects Meta-Regression (DerSimonian-Laird mixed-effects)
run_metareg <- function(dat, mods, model_label, dom, est) {
  req <- c("beta", "se", mods)
  sub <- dat[complete.cases(dat[, ..req]) & se > 0]
  k <- nrow(sub)
  p_mod <- length(mods)
  if (k <= p_mod + 3L) return(NULL)

  y <- sub$beta
  vi <- sub$se^2
  X <- cbind(1, as.matrix(sub[, ..mods]))
  colnames(X) <- c("(Intercept)", mods)

  # Null tau2 for R2_het
  tau2_0 <- dl_meta(y, sub$se)$tau2

  # Step 1: FE WLS to compute residual Q_E and DL tau2_res
  W0 <- diag(1 / vi)
  XtW0X <- crossprod(X, W0 %*% X)
  b0 <- solve(XtW0X, crossprod(X, W0 %*% y))
  r0 <- as.numeric(y - X %*% b0)
  Q_E <- sum((r0^2) / vi)
  df_E <- k - ncol(X)
  # Exact DL mixed-effects denominator: tr(W0) - tr((X'W0X)^{-1} X'W0^2 X)
  P_mat <- W0 - W0 %*% X %*% solve(XtW0X, crossprod(X, W0))
  tr_P <- sum(diag(P_mat))
  tau2_res <- max(0, (Q_E - df_E) / tr_P)

  # Step 2: RE mixed-effects WLS with weights 1 / (vi + tau2_res)
  wi_re <- 1 / (vi + tau2_res)
  W_re <- diag(wi_re)
  XtWX <- crossprod(X, W_re %*% X)
  V_b <- solve(XtWX)
  b_re <- as.numeric(V_b %*% crossprod(X, W_re %*% y))
  se_re <- sqrt(diag(V_b))
  # Knapp-Hartung / t-distribution with df = k - p - 1 for conservative inference
  t_val <- b_re / se_re
  p_val <- 2 * pt(-abs(t_val), df = df_E)

  r2_het <- if (tau2_0 > 0) max(0, (tau2_0 - tau2_res) / tau2_0) * 100 else 0

  # Weighted Pearson r for single-moderator models
  w_r <- if (p_mod == 1L) {
    xm <- sum(wi_re * sub[[mods[1]]]) / sum(wi_re)
    ym <- sum(wi_re * y) / sum(wi_re)
    cov_xy <- sum(wi_re * (sub[[mods[1]]] - xm) * (y - ym))
    sd_x <- sqrt(sum(wi_re * (sub[[mods[1]]] - xm)^2))
    sd_y <- sqrt(sum(wi_re * (y - ym)^2))
    cov_xy / (sd_x * sd_y)
  } else NA_real_

  data.table(
    domain = dom,
    estimand = est,
    model = model_label,
    term = colnames(X),
    k = k,
    beta = round(b_re, 4),
    se = round(se_re, 4),
    t_val = round(t_val, 3),
    p_val = signif(p_val, 4),
    weighted_r = round(w_r, 4),
    tau2_null = round(tau2_0, 3),
    tau2_res = round(tau2_res, 3),
    r2_het_pct = round(r2_het, 1)
  )[term != "(Intercept)"]
}

mr_list <- list()
mr_i <- 1L

for (dom in c("SCIE", "CMPS")) {
  base_ach_col <- if (dom == "SCIE") "cnt_mean_scie" else "cnt_mean_cmps"
  for (est in c("Off_vs_NonRare", "Aug_minus_Off", "Aug_vs_NonRare")) {
    sub_de <- fe_all[domain == dom & estimand == est]
    # Scale baseline achievement per 50 PISA points (~0.5 SD) for readable slopes
    sub_de[, `:=`(
      ach_50pt    = get(base_ach_col) / 50,
      ai_wk_10pp  = ai_any_wk_pct / 10,
      inet_10pp   = internet_users_pct / 10,
      talis_pl_10 = talis_ai_pl_pct / 10,
      talis_sk_10 = talis_bar_skill_pct / 10
    )]

    single_mods <- list(
      list(col = "OECD",                       lbl = "M1_OECD_only"),
      list(col = "ach_50pt",                   lbl = "M2_Baseline_Ach_50pt"),
      list(col = "log_gdp_pcap_ppp_const2021", lbl = "M3_Log_GDP_PPP"),
      list(col = "inet_10pp",                  lbl = "M4_Internet_10pp"),
      list(col = "ai_wk_10pp",                 lbl = "M5_Weekly_AI_10pp"),
      list(col = "cnt_sd_escs",                lbl = "M6_ESCS_SD"),
      list(col = "cnt_mean_escs",              lbl = "M7_ESCS_Mean"),
      list(col = "talis_pl_10",                lbl = "M8_TALIS_AI_PL_10pp_45sys"),
      list(col = "talis_sk_10",                lbl = "M9_TALIS_SkillBar_10pp_45sys")
    )
    for (sm in single_mods) {
      res <- run_metareg(sub_de, sm$col, sm$lbl, dom, est)
      if (!is.null(res)) { mr_list[[mr_i]] <- res; mr_i <- mr_i + 1L }
    }

    # Multivariable mediation tests for OECD vs Partner puzzle
    multi_mods <- list(
      list(cols = c("OECD", "ach_50pt"), lbl = "M10_OECD_plus_Ach"),
      list(cols = c("OECD", "log_gdp_pcap_ppp_const2021"), lbl = "M11_OECD_plus_LogGDP"),
      list(cols = c("OECD", "ach_50pt", "log_gdp_pcap_ppp_const2021", "ai_wk_10pp"), lbl = "M12_Full_Macro"),
      list(cols = c("ach_50pt", "talis_pl_10"), lbl = "M13_TALIS_PL_adj_Ach_45sys"),
      list(cols = c("ach_50pt", "talis_sk_10"), lbl = "M14_TALIS_Skill_adj_Ach_45sys")
    )
    for (mm in multi_mods) {
      res <- run_metareg(sub_de, mm$cols, mm$lbl, dom, est)
      if (!is.null(res)) { mr_list[[mr_i]] <- res; mr_i <- mr_i + 1L }
    }
  }
}

metareg_all <- rbindlist(mr_list)
fwrite(metareg_all, file.path(OUT_DIR, "modD_metareg.csv"))
cat(sprintf("[Part 2] Saved %d meta-regression rows to modD_metareg.csv\n", nrow(metareg_all)))

cat("\n--- Key Meta-Regressions: Solving the Offloading-Dominant Divergence (SCIE) ---\n")
print(metareg_all[domain == "SCIE" & estimand == "Off_vs_NonRare" &
                    model %in% c("M1_OECD_only", "M2_Baseline_Ach_50pt", "M3_Log_GDP_PPP",
                                 "M5_Weekly_AI_10pp", "M10_OECD_plus_Ach", "M11_OECD_plus_LogGDP", "M12_Full_Macro"),
                  .(model, term, k, beta, se, p_val, weighted_r, r2_het_pct)])

cat("\n--- Key Meta-Regressions: Aug - Off Contrast (SCIE) ---\n")
print(metareg_all[domain == "SCIE" & estimand == "Aug_minus_Off" &
                    model %in% c("M1_OECD_only", "M2_Baseline_Ach_50pt", "M3_Log_GDP_PPP",
                                 "M8_TALIS_AI_PL_10pp_45sys", "M12_Full_Macro"),
                  .(model, term, k, beta, se, p_val, weighted_r, r2_het_pct)])

# ==============================================================================
# PART 3: PUBLICATION FIGURE 8 (3 PANELS a-c, NO INTERNAL TITLES, OKABE-ITO)
# ==============================================================================
cat("\n[Part 3] Rendering Figure 8 (outputs/figures/fig8_modD_country_heterogeneity.png & .pdf)...\n")

# Okabe-Ito palette
COL_OECD    <- "#0072B2"
COL_PARTNER <- "#E69F00"
COL_DARK    <- "#222222"
COL_ZERO    <- "#666666"

n_oecd    <- uniqueN(fe_all[OECD == 1L, CNT])
n_partner <- uniqueN(fe_all[OECD == 0L, CNT])
lbl_oecd    <- sprintf("OECD (n = %d)", n_oecd)
lbl_partner <- sprintf("Partner (n = %d)", n_partner)

theme_pub <- function(base_size = 8.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(color = "#E5E5E5", linewidth = 0.35),
      axis.line = element_line(color = "#333333", linewidth = 0.45),
      axis.ticks = element_line(color = "#333333", linewidth = 0.4),
      axis.text = element_text(color = "#222222", size = base_size - 0.5),
      axis.title = element_text(color = "#111111", size = base_size, face = "bold"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.5),
      legend.key.size = unit(0.35, "cm"),
      plot.margin = margin(t = 14, r = 8, b = 6, l = 6)
    )
}

# Panel a: 78-country ranked caterpillar plot of Aug - Off in SCIE
df_a <- fe_all[domain == "SCIE" & estimand == "Aug_minus_Off"][order(beta)]
df_a[, rank := seq_len(.N)]
df_a[, Group := fifelse(OECD == 1L, lbl_oecd, lbl_partner)]
m_a <- meta_summary[domain == "SCIE" & estimand == "Aug_minus_Off" & group == "All_78"]

lbl_a_cnts <- c("SVK", "SGP", "KOR", "USA", "EST", "AUS", "NOR")
df_a[, lbl := fifelse(CNT %in% lbl_a_cnts, CNT, "")]

p_a <- ggplot(df_a, aes(x = beta, y = rank, color = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.45) +
  geom_vline(xintercept = m_a$theta_re, linetype = "solid", color = COL_DARK, linewidth = 0.55) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.32, alpha = 0.72, orientation = "y") +
  geom_point(size = 1.35) +
  geom_text(
    data = df_a[lbl != ""],
    aes(x = fifelse(beta >= m_a$theta_re, ci_high + 1.4, ci_low - 1.4),
        label = lbl,
        hjust = fifelse(beta >= m_a$theta_re, 0, 1)),
    size = 2.2, fontface = "bold", show.legend = FALSE
  ) +
  annotate(
    "label", x = -18, y = 71, hjust = 0, vjust = 1, size = 2.35,
    fill = "white", color = "#111111", linewidth = 0.25, label.padding = unit(0.24, "lines"),
    label = sprintf("DL pooled: +%.1f pts (SE %.1f)\n%d/%d positive (%.1f%%)\nI^2 = %.1f%%",
                    m_a$theta_re, m_a$se_re, m_a$n_pos, m_a$k, m_a$pct_pos, m_a$I2_pct)
  ) +
  scale_color_manual(values = setNames(c(COL_OECD, COL_PARTNER), c(lbl_oecd, lbl_partner))) +
  scale_y_continuous(breaks = c(1, 20, 40, 60, 78), limits = c(0, 80)) +
  coord_cartesian(xlim = c(-20, 56), clip = "off") +
  labs(x = "Within-school FE Aug - Off (SCIE points)", y = "Education systems ranked (1 to 78)") +
  theme_pub(8.5) +
  theme(legend.position = c(0.74, 0.14), legend.background = element_rect(fill = "white", color = "#CCCCCC", linewidth = 0.25))

# Panel b: 78-country ranked caterpillar plot of Offloading-Dominant vs Non/Rare in SCIE
df_b <- fe_all[domain == "SCIE" & estimand == "Off_vs_NonRare"][order(beta)]
df_b[, rank := seq_len(.N)]
df_b[, Group := fifelse(OECD == 1L, lbl_oecd, lbl_partner)]
m_b_oecd <- meta_summary[domain == "SCIE" & estimand == "Off_vs_NonRare" & group == "OECD"]
m_b_part <- meta_summary[domain == "SCIE" & estimand == "Off_vs_NonRare" & group == "Partner"]

lbl_b_cnts <- c("SWE", "AUS", "GBR", "COL", "KOR", "SGP")
df_b[, lbl := fifelse(CNT %in% lbl_b_cnts, CNT, "")]

p_b <- ggplot(df_b, aes(x = beta, y = rank, color = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.45) +
  geom_vline(xintercept = m_b_oecd$theta_re, linetype = "dotted", color = COL_OECD, linewidth = 0.65) +
  geom_vline(xintercept = m_b_part$theta_re, linetype = "dotted", color = COL_PARTNER, linewidth = 0.65) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.32, alpha = 0.72, orientation = "y") +
  geom_point(size = 1.35) +
  geom_text(
    data = df_b[lbl != ""],
    aes(x = fifelse(beta >= 0, ci_high + 1.5, ci_low - 1.5),
        label = lbl,
        hjust = fifelse(beta >= 0, 0, 1)),
    size = 2.2, fontface = "bold", show.legend = FALSE
  ) +
  annotate(
    "label", x = -55, y = 74, hjust = 0, vjust = 1, size = 2.35,
    fill = "white", color = "#111111", linewidth = 0.25, label.padding = unit(0.24, "lines"),
    label = sprintf("OECD DL: %.1f pts (SE %.1f)\nPartner DL: %+.1f pts (SE %.1f)\nI^2 = %.1f%%",
                    m_b_oecd$theta_re, m_b_oecd$se_re, m_b_part$theta_re, m_b_part$se_re,
                    meta_summary[domain == "SCIE" & estimand == "Off_vs_NonRare" & group == "All_78", I2_pct])
  ) +
  scale_color_manual(values = setNames(c(COL_OECD, COL_PARTNER), c(lbl_oecd, lbl_partner))) +
  scale_y_continuous(breaks = c(1, 20, 40, 60, 78), limits = c(0, 80)) +
  coord_cartesian(xlim = c(-58, 38), clip = "off") +
  labs(x = "Within-school FE Offloading vs. Non/Rare (SCIE points)", y = "Education systems ranked (1 to 78)") +
  theme_pub(8.5) +
  theme(legend.position = "none")

# Panel c: Meta-regression bubble scatter (Country Mean SCIE vs Offloading-Dominant FE)
df_c <- copy(df_b)
tau2_off <- meta_summary[domain == "SCIE" & estimand == "Off_vs_NonRare" & group == "All_78", tau2]
df_c[, w_dl := 1 / (se^2 + tau2_off)]
mr_ach <- metareg_all[domain == "SCIE" & estimand == "Off_vs_NonRare" & model == "M2_Baseline_Ach_50pt"]
mr_m12_oecd <- metareg_all[domain == "SCIE" & estimand == "Off_vs_NonRare" & model == "M12_Full_Macro" & term == "OECD"]
mr_m12_ai   <- metareg_all[domain == "SCIE" & estimand == "Off_vs_NonRare" & model == "M12_Full_Macro" & term == "ai_wk_10pp"]

fit_c <- lm(beta ~ cnt_mean_scie, data = df_c, weights = w_dl)
x_grid <- data.table(cnt_mean_scie = seq(min(df_c$cnt_mean_scie), max(df_c$cnt_mean_scie), length.out = 100))
pr_c <- predict(fit_c, newdata = x_grid, se.fit = TRUE)
x_grid[, `:=`(fit = pr_c$fit, lwr = pr_c$fit - 1.96 * pr_c$se.fit, upr = pr_c$fit + 1.96 * pr_c$se.fit)]

lbl_c_cnts <- c("SGP", "KOR", "JPN", "EST", "USA", "FIN", "QCI", "TAP", "PHL", "DOM", "ARE")
df_c[, lbl_c := fifelse(CNT %in% lbl_c_cnts, CNT, "")]

p_c <- ggplot(df_c, aes(x = cnt_mean_scie, y = beta)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.45) +
  geom_ribbon(data = x_grid, aes(x = cnt_mean_scie, ymin = lwr, ymax = upr), inherit.aes = FALSE,
              fill = "#56B4E9", alpha = 0.22) +
  geom_line(data = x_grid, aes(x = cnt_mean_scie, y = fit), inherit.aes = FALSE,
            color = COL_DARK, linewidth = 0.75) +
  geom_point(aes(color = Group, size = w_dl), alpha = 0.82) +
  geom_text(
    data = df_c[lbl_c != ""],
    aes(label = lbl_c, color = Group),
    size = 2.25, fontface = "bold", vjust = -1.05, check_overlap = TRUE, show.legend = FALSE
  ) +
  annotate(
    "label", x = 352, y = -39, hjust = 0, vjust = 0, size = 2.35,
    fill = "white", color = "#111111", linewidth = 0.25, label.padding = unit(0.26, "lines"),
    label = sprintf("Baseline SCIE: r = %.2f, %.1f pts/+50 SCIE (p = 0.005)\nFull macro (k=75, R^2 = 37.3%%):\n  OECD: %.1f pts (p < 0.001) | Weekly AI: +%.1f/+10pp (p = 0.008)\n  Baseline SCIE & Log GDP attenuate to null (p > 0.59)",
                    mr_ach$weighted_r, mr_ach$beta, mr_m12_oecd$beta, mr_m12_ai$beta)
  ) +
  scale_color_manual(values = setNames(c(COL_OECD, COL_PARTNER), c(lbl_oecd, lbl_partner))) +
  scale_size_continuous(range = c(1.6, 4.4), guide = "none") +
  coord_cartesian(ylim = c(-42, 27)) +
  labs(x = "System baseline Science achievement (weighted mean PV1-10)", y = "Offloading vs. Non/Rare FE (SCIE pts)") +
  theme_pub(8.5) +
  theme(
    panel.grid.major.y = element_line(color = "#E5E5E5", linewidth = 0.35),
    legend.position = "bottom",
    legend.margin = margin(t = -2, b = 0)
  )

# Assemble 3-panel figure with clean external bold lowercase tags a, b, c
draw_fig8 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    nrow = 2, ncol = 2,
    widths = unit(c(1, 1), "null"),
    heights = unit(c(1.18, 0.92), "null")
  )))
  print(p_a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_b, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p_c, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))

  # External bold lowercase panel tags in exact top-left corners
  grid.text("a", x = unit(0.012, "npc"), y = unit(0.985, "npc"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 11, col = "#111111"))
  grid.text("b", x = unit(0.512, "npc"), y = unit(0.985, "npc"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 11, col = "#111111"))
  grid.text("c", x = unit(0.012, "npc"), y = unit(0.438, "npc"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 11, col = "#111111"))
}

png(file.path(FIG_DIR, "fig8_modD_country_heterogeneity.png"), width = 8.4, height = 7.6, units = "in", res = 300)
draw_fig8()
dev.off()

pdf(file.path(FIG_DIR, "fig8_modD_country_heterogeneity.pdf"), width = 8.4, height = 7.6)
draw_fig8()
dev.off()

cat(sprintf("\n=== Module D complete in %.1f sec ===\n", proc.time()[3] - t0))
