#!/usr/bin/env Rscript
# ==============================================================================
# scripts/19_modG1_pisa2022_did.R
# Deep-Dive Module G1: PISA 2022 (Pre-ChatGPT) x PISA 2025 (Post-ChatGPT)
# 3-Year Change Continuous-Intensity DiD + 2018->2022 Pre-Trend Placebo + Fig 10
#
# Outputs:
#   - outputs/deep_dive/modG1/modG1_pisa22_25_panel.csv
#   - outputs/deep_dive/modG1/modG1_did_regressions.csv
#   - outputs/figures/fig10_modG1_pisa2022_did.png & .pdf
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

ROOT <- "."
OUT_DIR <- file.path(ROOT, "outputs", "deep_dive", "modG1")
FIG_DIR <- file.path(ROOT, "outputs", "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

t0 <- proc.time()[3]
cat("=== Module G1: PISA 2022 -> PISA 2025 Continuous-Intensity DiD ===\n")

# ------------------------------------------------------------------------------
# PART 1: EXACT 2025 NATIONAL MEANS (10-PV RUBIN + 80 FAY-BRR) & Q10/Q90
# ------------------------------------------------------------------------------
dt <- readRDS(file.path(ROOT, "data", "processed", "pisa2025_analytic.rds"))
if (!is.data.table(dt)) setDT(dt)

pisa22   <- fread(file.path(ROOT, "data", "external", "pisa2022_country_summary.csv"))
pisa_ai  <- fread(file.path(ROOT, "outputs", "baseline", "country_ai_summary.csv"))
wdi      <- fread(file.path(ROOT, "data", "external", "worldbank_wdi_macro.csv"))
talis    <- fread(file.path(ROOT, "data", "external", "talis2024_country_summary.csv"))

cbt_cnts <- sort(pisa_ai$CNT)
dt <- dt[CNT %in% cbt_cnts]

w_quantile <- function(x, w, probs = c(0.10, 0.90)) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (sum(ok) < 20L) return(rep(NA_real_, length(probs)))
  x <- x[ok]; w <- w[ok]
  ord <- order(x)
  x <- x[ord]; w <- w[ord]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p)[1]], numeric(1))
}

rep_cols <- paste0("W_FSTURWT", 1:80)

calc_domain_2025 <- function(sub_dt, dom) {
  pv_cols <- paste0("PV", 1:10, dom)
  pv1 <- sub_dt[[pv_cols[1]]]
  ok <- !is.na(pv1) & !is.na(sub_dt$W_FSTUWT) & sub_dt$W_FSTUWT > 0
  if (sum(ok) < 30L) {
    return(list(mean = NA_real_, se = NA_real_, q10 = NA_real_, q90 = NA_real_))
  }
  s <- sub_dt[ok]
  w0 <- as.numeric(s$W_FSTUWT)
  Wrep <- as.matrix(s[, ..rep_cols])
  Y <- as.matrix(s[, ..pv_cols])
  storage.mode(Wrep) <- "double"
  storage.mode(Y) <- "double"

  sw0 <- sum(w0)
  means_pv <- as.numeric(crossprod(w0, Y)) / sw0
  theta_bar <- mean(means_pv)

  # Exact 80 Fay-BRR sampling variance averaged over 10 PVs
  den_r <- colSums(Wrep)
  # (80 x 10) matrix of replicate means
  M_rep <- crossprod(Wrep, Y) / den_r
  v_brr_pvs <- colMeans(sweep(M_rep, 2L, means_pv, "-")^2) / (1 - 0.5)^2
  v_samp <- mean(v_brr_pvs)
  v_imp <- var(means_pv)
  se_tot <- sqrt(v_samp + (1 + 1 / 10) * v_imp)

  # Weighted Q10 / Q90 averaged across 10 PVs
  qs <- sapply(seq_len(10), function(m) w_quantile(Y[, m], w0, c(0.10, 0.90)))
  list(mean = theta_bar, se = se_tot, q10 = mean(qs[1, ]), q90 = mean(qs[2, ]))
}

cat("[Part 1] Computing exact 2025 10-PV + 80 Fay-BRR national means & Q10/Q90 across 84 CBT CNTs...\n")
res25_list <- vector("list", length(cbt_cnts))
for (i in seq_along(cbt_cnts)) {
  cc <- cbt_cnts[i]
  sub_c <- dt[CNT == cc]
  sc <- calc_domain_2025(sub_c, "SCIE")
  rd <- calc_domain_2025(sub_c, "READ")
  mt <- calc_domain_2025(sub_c, "MATH")
  res25_list[[i]] <- data.table(
    CNT = cc,
    pisa2025_scie = round(sc$mean, 4), pisa2025_scie_se = round(sc$se, 4),
    pisa2025_scie_q10 = round(sc$q10, 2), pisa2025_scie_q90 = round(sc$q90, 2),
    pisa2025_read = round(rd$mean, 4), pisa2025_read_se = round(rd$se, 4),
    pisa2025_read_q10 = round(rd$q10, 2), pisa2025_read_q90 = round(rd$q90, 2),
    pisa2025_math = round(mt$mean, 4), pisa2025_math_se = round(mt$se, 4),
    pisa2025_math_q10 = round(mt$q10, 2), pisa2025_math_q90 = round(mt$q90, 2)
  )
}
pisa25_scores <- rbindlist(res25_list)
rm(dt); gc(verbose = FALSE)

# Merge PISA 2022 + PISA 2025 + AI summary + WDI + TALIS 2024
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

panel <- merge(pisa25_scores, pisa22, by = "CNT", all = FALSE)
panel <- merge(panel, pisa_ai, by = "CNT", all.x = TRUE)
panel <- merge(panel, wdi_sub, by = "CNT", all.x = TRUE)
panel <- merge(panel, talis_sub, by = "CNT", all.x = TRUE)
setorder(panel, CNT)

# Compute 2022 -> 2025 deltas and 2018 -> 2022 pre-trend deltas
panel[, `:=`(
  delta_scie_25_22 = round(pisa2025_scie - pisa2022_scie, 4),
  delta_read_25_22 = round(pisa2025_read - pisa2022_read, 4),
  delta_math_25_22 = round(pisa2025_math - pisa2022_math, 4),
  pisa2022_comp    = round((pisa2022_scie + pisa2022_read + pisa2022_math) / 3, 4),
  pisa2025_comp    = round((pisa2025_scie + pisa2025_read + pisa2025_math) / 3, 4),
  pisa2018_comp    = round((pisa2018_scie + pisa2018_read + pisa2018_math) / 3, 4),
  delta_scie_22_18 = round(pisa2022_scie - pisa2018_scie, 4),
  delta_read_22_18 = round(pisa2022_read - pisa2018_read, 4),
  delta_math_22_18 = round(pisa2022_math - pisa2018_math, 4)
)]
panel[, `:=`(
  delta_comp_25_22 = round(pisa2025_comp - pisa2022_comp, 4),
  delta_comp_22_18 = round(pisa2022_comp - pisa2018_comp, 4),
  scie_q90_q10_25  = round(pisa2025_scie_q90 - pisa2025_scie_q10, 2)
)]

fwrite(panel, file.path(OUT_DIR, "modG1_pisa22_25_panel.csv"))
cat(sprintf("[Part 1] Saved %d overlapping economies to modG1_pisa22_25_panel.csv\n", nrow(panel)))
cat(sprintf("  Mean 2022->2025 change: SCIE = %+.2f (SD %.2f, N=%d) | READ = %+.2f (SD %.2f, N=%d) | MATH = %+.2f (SD %.2f, N=%d)\n",
            mean(panel$delta_scie_25_22, na.rm = TRUE), sd(panel$delta_scie_25_22, na.rm = TRUE), sum(!is.na(panel$delta_scie_25_22)),
            mean(panel$delta_read_25_22, na.rm = TRUE), sd(panel$delta_read_25_22, na.rm = TRUE), sum(!is.na(panel$delta_read_25_22)),
            mean(panel$delta_math_25_22, na.rm = TRUE), sd(panel$delta_math_25_22, na.rm = TRUE), sum(!is.na(panel$delta_math_25_22))))

# ------------------------------------------------------------------------------
# PART 2: CONTINUOUS-INTENSITY DiD & PRE-TREND PLACEBO REGRESSIONS
# ------------------------------------------------------------------------------
cat("\n[Part 2] Running Continuous-Intensity DiD & 2018->2022 Pre-Trend Placebo Regressions...\n")

run_did_reg <- function(dat, y_col, x_col, controls = character(0), spec_name = "bivariate") {
  cols <- c("CNT", y_col, x_col, controls)
  sub <- dat[complete.cases(dat[, ..cols])]
  n <- nrow(sub)
  if (n < 15L) return(NULL)

  f_raw <- as.formula(paste(y_col, "~", paste(c(x_col, controls), collapse = " + ")))
  fit <- lm(f_raw, data = sub)
  sm <- summary(fit)$coefficients
  beta_raw <- sm[x_col, "Estimate"]
  se_raw   <- sm[x_col, "Std. Error"]
  t_val    <- sm[x_col, "t value"]
  p_val    <- sm[x_col, "Pr(>|t|)"]
  adj_r2   <- summary(fit)$adj.r.squared

  # Standardized beta
  sub_z <- copy(sub)
  for (cc in c(y_col, x_col, controls)) {
    v <- sub_z[[cc]]
    sub_z[, (cc) := (v - mean(v)) / sd(v)]
  }
  sm_z <- summary(lm(f_raw, data = sub_z))$coefficients
  beta_std <- sm_z[x_col, "Estimate"]
  se_std   <- sm_z[x_col, "Std. Error"]

  # Partial correlation (or Pearson r)
  if (length(controls) == 0L) {
    r_part <- cor(sub[[y_col]], sub[[x_col]])
  } else {
    fy <- as.formula(paste(y_col, "~", paste(controls, collapse = " + ")))
    fx <- as.formula(paste(x_col, "~", paste(controls, collapse = " + ")))
    r_part <- cor(resid(lm(fy, data = sub)), resid(lm(fx, data = sub)))
  }

  # LOO jackknife
  loo_b <- numeric(n); loo_p <- numeric(n)
  for (i in seq_len(n)) {
    si <- summary(lm(f_raw, data = sub_z[-i]))$coefficients
    loo_b[i] <- si[x_col, "Estimate"]
    loo_p[i] <- si[x_col, "Pr(>|t|)"]
  }

  data.table(
    spec = spec_name,
    outcome = y_col,
    predictor = x_col,
    n_cnt = n,
    r_or_partial_r = round(r_part, 4),
    beta_raw = round(beta_raw, 4),
    se_raw = round(se_raw, 4),
    beta_std = round(beta_std, 4),
    se_std = round(se_std, 4),
    t_val = round(t_val, 3),
    p_val = signif(p_val, 4),
    adj_r2 = round(adj_r2, 4),
    loo_beta_min = round(min(loo_b), 4),
    loo_beta_max = round(max(loo_b), 4),
    loo_p_max = signif(max(loo_p), 4)
  )
}

preds <- c(
  "typ_off_dom_pct", "ai_qual_idx_mean", "ai_eval_often_pct",
  "ai_any_wk_pct", "typ_aug_dom_pct",
  "talis_ai_pl_pct", "talis_bar_skill_pct", "talis_ai_use_pct"
)

dom_specs <- list(
  list(y25 = "delta_scie_25_22", b22 = "pisa2022_scie", y18 = "delta_scie_22_18", b18 = "pisa2018_scie"),
  list(y25 = "delta_read_25_22", b22 = "pisa2022_read", y18 = "delta_read_22_18", b18 = "pisa2018_read"),
  list(y25 = "delta_math_25_22", b22 = "pisa2022_math", y18 = "delta_math_22_18", b18 = "pisa2018_math"),
  list(y25 = "delta_comp_25_22", b22 = "pisa2022_comp", y18 = "delta_comp_22_18", b18 = "pisa2018_comp")
)

macro_ctrls <- c("log_gdp_pcap_ppp_const2021", "internet_users_pct", "OECD")

reg_rows <- list()
ri <- 1L
for (ds in dom_specs) {
  for (pr in preds) {
    # 1. Bivariate 2022 -> 2025
    r1 <- run_did_reg(panel, ds$y25, pr, character(0), "bivariate")
    if (!is.null(r1)) { reg_rows[[ri]] <- r1; ri <- ri + 1L }
    # 2. Baseline-adjusted (mean reversion control)
    r2 <- run_did_reg(panel, ds$y25, pr, c(ds$b22), "base_adj")
    if (!is.null(r2)) { reg_rows[[ri]] <- r2; ri <- ri + 1L }
    # 3. Full DiD controls (2022 baseline + log GDP + internet + OECD)
    r3 <- run_did_reg(panel, ds$y25, pr, c(ds$b22, macro_ctrls), "full_adj")
    if (!is.null(r3)) { reg_rows[[ri]] <- r3; ri <- ri + 1L }
    # 4. Pre-trend placebo (2018 -> 2022 pre-ChatGPT change, same controls)
    r4 <- run_did_reg(panel, ds$y18, pr, c(ds$b18, macro_ctrls), "pretrend_placebo_18_22")
    if (!is.null(r4)) { reg_rows[[ri]] <- r4; ri <- ri + 1L }
  }
}

did_regs <- rbindlist(reg_rows)
fwrite(did_regs, file.path(OUT_DIR, "modG1_did_regressions.csv"))
cat(sprintf("[Part 2] Saved %d DiD & placebo regression rows to modG1_did_regressions.csv\n", nrow(did_regs)))

cat("\n--- Full-Adjusted 2022->2025 DiD Results (all 4 outcomes x key predictors) ---\n")
print(did_regs[spec == "full_adj" & outcome %in% c("delta_scie_25_22", "delta_read_25_22", "delta_math_25_22", "delta_comp_25_22"),
               .(outcome, predictor, n_cnt, r_or_partial_r, beta_raw, beta_std, p_val, loo_p_max)][order(p_val)][1:20])

cat("\n--- Compare Full-Adjusted 2022->2025 vs Pre-Trend Placebo 2018->2022 (Composite & SCIE) ---\n")
print(did_regs[spec %in% c("full_adj", "pretrend_placebo_18_22") &
                 outcome %in% c("delta_comp_25_22", "delta_comp_22_18", "delta_scie_25_22", "delta_scie_22_18") &
                 predictor %in% c("typ_off_dom_pct", "ai_qual_idx_mean", "ai_eval_often_pct", "ai_any_wk_pct", "talis_ai_pl_pct"),
               .(spec, outcome, predictor, n_cnt, r_or_partial_r, beta_std, p_val)])

cat(sprintf("\n=== Module G1 estimation complete in %.1f sec ===\n", proc.time()[3] - t0))

# ------------------------------------------------------------------------------
# PART 3: PUBLICATION FIGURE 10 (3 PANELS a-c, NO INTERNAL TITLES, OKABE-ITO)
# ------------------------------------------------------------------------------
cat("\n[Part 3] Rendering Figure 10 (outputs/figures/fig10_modG1_pisa2022_did.png & .pdf)...\n")

COL_OECD    <- "#0072B2"
COL_PARTNER <- "#E69F00"
COL_POST    <- "#0072B2"
COL_PRE     <- "#D55E00"
COL_DARK    <- "#222222"
COL_ZERO    <- "#666666"

theme_pub10 <- function(base_size = 8.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.35),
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

# Panel a: 2022 -> 2025 score change distributions across SCIE, MATH, READ
long_d <- rbindlist(list(
  panel[!is.na(delta_scie_25_22), .(CNT, OECD, Domain = "Science\n(N = 74)", delta = delta_scie_25_22)],
  panel[!is.na(delta_math_25_22), .(CNT, OECD, Domain = "Mathematics\n(N = 73)", delta = delta_math_25_22)],
  panel[!is.na(delta_read_25_22), .(CNT, OECD, Domain = "Reading\n(N = 73)", delta = delta_read_25_22)]
))
long_d[, Domain := factor(Domain, levels = c("Science\n(N = 74)", "Mathematics\n(N = 73)", "Reading\n(N = 73)"))]
long_d[, Group := fifelse(OECD == 1L, "OECD", "Partner")]

sum_d <- long_d[, .(
  mu = mean(delta),
  se = sd(delta) / sqrt(.N)
), by = Domain]

set.seed(42)
p10_a <- ggplot(long_d, aes(x = Domain, y = delta)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.45) +
  geom_jitter(aes(color = Group), width = 0.18, size = 1.5, alpha = 0.68) +
  geom_errorbar(data = sum_d, aes(x = Domain, ymin = mu - 1.96 * se, ymax = mu + 1.96 * se),
                inherit.aes = FALSE, width = 0.14, linewidth = 0.7, color = COL_DARK) +
  geom_point(data = sum_d, aes(x = Domain, y = mu),
             inherit.aes = FALSE, size = 2.6, shape = 18, color = COL_DARK) +
  geom_label(data = sum_d, aes(x = Domain, y = 44, label = sprintf("Mean: %+.1f", mu)),
             inherit.aes = FALSE, size = 2.4, fontface = "bold", color = COL_DARK,
             fill = "white", linewidth = 0.2, label.padding = unit(0.18, "lines")) +
  scale_color_manual(values = c("OECD" = COL_OECD, "Partner" = COL_PARTNER)) +
  coord_cartesian(ylim = c(-50, 52)) +
  labs(x = NULL, y = "3-year national score change (PISA 2025 - 2022)") +
  theme_pub10(8.5) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = c(0.80, 0.14),
    legend.background = element_rect(fill = "white", color = "#CCCCCC", linewidth = 0.25)
  )

# Panel b: Partial regression scatter (full_adj, N = 72) of Critical AI Eval vs delta_scie_25_22
sub_b <- panel[complete.cases(panel[, .(delta_scie_25_22, ai_eval_often_pct, pisa2022_scie,
                                        log_gdp_pcap_ppp_const2021, internet_users_pct, OECD)])]
sub_b[, `:=`(
  x_res = resid(lm(ai_eval_often_pct ~ pisa2022_scie + log_gdp_pcap_ppp_const2021 + internet_users_pct + OECD, data = sub_b)),
  y_res = resid(lm(delta_scie_25_22  ~ pisa2022_scie + log_gdp_pcap_ppp_const2021 + internet_users_pct + OECD, data = sub_b)),
  Group = fifelse(OECD == 1L, "OECD", "Partner")
)]
r_b <- did_regs[spec == "full_adj" & outcome == "delta_scie_25_22" & predictor == "ai_eval_often_pct"]
lbl_b <- c("SGP", "KOR", "JPN", "EST", "USA", "FIN", "KAZ", "PHL")
sub_b[, lbl := fifelse(CNT %in% lbl_b, CNT, "")]

p10_b <- ggplot(sub_b, aes(x = x_res, y = y_res)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.4) +
  geom_smooth(method = "lm", se = TRUE, color = COL_DARK, fill = "#56B4E9", alpha = 0.22, linewidth = 0.7) +
  geom_point(aes(color = Group), size = 1.9, alpha = 0.85) +
  geom_text(data = sub_b[lbl != ""], aes(label = lbl, color = Group),
            size = 2.15, fontface = "bold", vjust = -0.95, check_overlap = TRUE, show.legend = FALSE) +
  annotate(
    "label", x = -19.5, y = 66, hjust = 0, vjust = 1, size = 2.35,
    fill = "white", color = "#111111", linewidth = 0.25, label.padding = unit(0.24, "lines"),
    label = sprintf("N = %d systems (WDI + 2022 adj.)\nPartial r = %+.3f (p = %.3f)\nLOO max p = %.3f",
                    r_b$n_cnt, r_b$r_or_partial_r, r_b$p_val, r_b$loo_p_max)
  ) +
  scale_color_manual(values = c("OECD" = COL_OECD, "Partner" = COL_PARTNER)) +
  labs(x = "Critical AI evaluation % (residualized)", y = "PISA 2025 - 2022 SCIE change (residualized)") +
  theme_pub10(8.5) +
  theme(legend.position = "none")

# Panel c: Post-ChatGPT (2022->2025) vs Pre-ChatGPT Placebo (2018->2022) standardized betas (SCIE)
pred_labels <- c(
  "typ_off_dom_pct"     = "Offloading-dominant %",
  "ai_any_wk_pct"       = "Weekly AI use %",
  "ai_qual_idx_mean"    = "AI quality index",
  "ai_eval_often_pct"   = "Critical AI evaluation %",
  "talis_ai_pl_pct"     = "TALIS 2024 teacher AI PD %",
  "talis_bar_skill_pct" = "TALIS 2024 skill barrier %"
)
df_c <- did_regs[
  spec %in% c("full_adj", "pretrend_placebo_18_22") &
    outcome %in% c("delta_scie_25_22", "delta_scie_22_18") &
    predictor %in% names(pred_labels)
]
df_c[, `:=`(
  PredLabel = factor(pred_labels[predictor], levels = rev(unname(pred_labels))),
  Period = fifelse(spec == "full_adj", "Post-ChatGPT (2022-2025 DiD)", "Pre-ChatGPT Placebo (2018-2022)"),
  ci_lo = beta_std - 1.96 * se_std,
  ci_hi = beta_std + 1.96 * se_std
)]

p10_c <- ggplot(df_c, aes(x = beta_std, y = PredLabel, color = Period, shape = Period)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = COL_ZERO, linewidth = 0.45) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.16, linewidth = 0.55,
                position = position_dodge(width = 0.45), orientation = "y") +
  geom_point(size = 2.2, position = position_dodge(width = 0.45)) +
  scale_color_manual(values = c("Post-ChatGPT (2022-2025 DiD)" = COL_POST, "Pre-ChatGPT Placebo (2018-2022)" = COL_PRE)) +
  scale_shape_manual(values = c("Post-ChatGPT (2022-2025 DiD)" = 16, "Pre-ChatGPT Placebo (2018-2022)" = 17)) +
  labs(x = "Standardized beta (adjusted for baseline score, log GDP, internet, OECD)", y = NULL) +
  theme_pub10(8.5) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "bottom",
    legend.margin = margin(t = -2, b = 0)
  )

draw_fig10 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    nrow = 2, ncol = 2,
    widths = unit(c(0.95, 1.05), "null"),
    heights = unit(c(1.05, 0.95), "null")
  )))
  print(p10_a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p10_b, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p10_c, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))

  grid.text("a", x = unit(0.012, "npc"), y = unit(0.985, "npc"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 11, col = "#111111"))
  grid.text("b", x = unit(0.488, "npc"), y = unit(0.985, "npc"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 11, col = "#111111"))
  grid.text("c", x = unit(0.012, "npc"), y = unit(0.470, "npc"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 11, col = "#111111"))
}

png(file.path(FIG_DIR, "fig10_modG1_pisa2022_did.png"), width = 8.4, height = 6.8, units = "in", res = 300)
draw_fig10()
dev.off()

pdf(file.path(FIG_DIR, "fig10_modG1_pisa2022_did.pdf"), width = 8.4, height = 6.8)
draw_fig10()
dev.off()

cat(sprintf("=== Module G1 + Figure 10 complete in %.1f sec ===\n", proc.time()[3] - t0))
