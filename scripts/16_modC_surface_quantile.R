#!/usr/bin/env Rscript
# 16_modC_surface_quantile.R
# Deep-Dive Module C:
#   1. 5x5 = 25-Cell Non-linear Dose-Response Surface (ST438Q04DA Learn x ST438Q03DA Draft)
#      in Within-School FE (10-PV + 80 Fay-BRR) for SCIE and CMPS (LDW)
#   2. Firpo-Fortin-Lemieux (2009) Unconditional Quantile Regression (RIF-UQR) at Q10..Q90
#      + exact Q90-minus-Q10 test in Within-School FE (10-PV + 80 Fay-BRR) for SCIE, MATH, READ, CMPS
#   3. Publication-grade Figure 7 (outputs/figures/fig7_modC_surface_quantiles.pdf & .png)

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

base_dir <- "."
source(file.path(base_dir, "scripts", "lib_pisa_stats.R"))

out_dir <- file.path(base_dir, "outputs", "deep_dive", "modC")
fig_dir <- file.path(base_dir, "outputs", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: exact weighted quantile
w_quantile_one <- function(x, w, prob) {
  ord <- order(x)
  x <- x[ord]; w <- w[ord]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= prob)[1L]]
}

# Helper: exact FFL (2009) RIF vector with weighted Gaussian KDE at q_tau
compute_rif <- function(y, w_norm, tau) {
  q_tau <- w_quantile_one(y, w_norm, tau)
  # Weighted Gaussian KDE evaluated directly at q_tau using Silverman's nrd0 bandwidth
  bw <- stats::bw.nrd0(y)
  f_hat <- stats::density(y, weights = w_norm, bw = bw, from = q_tau, to = q_tau, n = 1L)$y
  rif <- q_tau + (tau - as.numeric(y <= q_tau)) / f_hat
  list(rif = rif, q_tau = q_tau, f_hat = f_hat)
}

message("Loading analytic dataset...")
dt <- readRDS(file.path(base_dir, "data", "processed", "pisa2025_analytic.rds"))

# Restrict to CBT-84 with non-missing CNTSCHID (Tier 2a/2b)
cbt <- dt[Option_LDW == 1L & !is.na(CNTSCHID) & W_FSTUWT > 0]
rm(dt); gc()

# ==============================================================================
# PART 1: 5 x 5 = 25-Cell Non-linear Dose-Response Surface (SCIE & CMPS)
# ==============================================================================
message("\n=== Part 1: 5x5 Non-linear Dose-Response Surface (SCIE & CMPS) ===")
surf_req <- c("ST438Q04DA", "ST438Q03DA", "ESCS", "MALE", "immig_any", "LANG_OTHER",
              "PV1SCIE", "PV1CMPS", "CNTSCHID", "W_FSTUWT")
surf_dt <- copy(cbt[complete.cases(cbt[, ..surf_req])])

# Drop singleton schools so cell counts match FE sample
sch_n <- surf_dt[, .N, by = CNTSCHID]
surf_dt <- surf_dt[CNTSCHID %in% sch_n[N >= 2L, CNTSCHID]]
n_cnt_surf <- uniqueN(surf_dt$CNT)
message(sprintf("  Surface FE sample: N = %d students, %d schools, %d CNTs",
                nrow(surf_dt), uniqueN(surf_dt$CNTSCHID), n_cnt_surf))

# Compute cell unweighted N and senate-weighted share
sen_tot <- surf_dt[, .(sw = sum(W_FSTUWT)), by = CNT]
surf_dt[sen_tot, w_sen_local := W_FSTUWT * (5000 / i.sw), on = "CNT"]
cell_meta <- surf_dt[, .(
  n_cell = .N,
  w_sum  = sum(w_sen_local)
), by = .(learn_lvl = as.integer(ST438Q04DA), draft_lvl = as.integer(ST438Q03DA))]
cell_meta[, pct_cell := 100 * w_sum / sum(w_sum)]
cell_meta[, w_sum := NULL]

# Create 24 dummy columns (ref: Learn=1, Draft=1)
dummy_cols <- character(0)
for (l in 1:5) {
  for (d in 1:5) {
    if (l == 1L && d == 1L) next
    cname <- sprintf("cell_L%d_D%d", l, d)
    dummy_cols <- c(dummy_cols, cname)
    set(surf_dt, j = cname, value = as.integer(surf_dt$ST438Q04DA == l & surf_dt$ST438Q03DA == d))
  }
}

x_surf <- c(dummy_cols, "ESCS", "MALE", "immig_any", "LANG_OTHER")

surf_res_list <- list()
for (dom in c("SCIE", "CMPS")) {
  t0 <- proc.time()[3]
  message(sprintf("  Running 25-cell Within-School FE (10-PV + 80-BRR) for %s ...", dom))
  res <- pisa_pv_brr_fe(
    dt = surf_dt,
    pv_prefix = dom,
    x_cols = x_surf,
    fe_col = "CNTSCHID",
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_pv = 10L,
    n_rep = 80L,
    fay = 0.5,
    senate_cnt_col = "CNT"
  )
  message(sprintf("    done in %.1f sec", proc.time()[3] - t0))

  # Keep the 24 cell dummies + append reference cell (1,1) = 0
  cells <- res[grepl("^cell_L", term)]
  cells[, learn_lvl := as.integer(sub("^cell_L([1-5])_D([1-5])$", "\\1", term))]
  cells[, draft_lvl := as.integer(sub("^cell_L([1-5])_D([1-5])$", "\\2", term))]

  ref_row <- data.table(
    term = "cell_L1_D1_ref", beta = 0, se = 0, se_samp = 0, se_imp = 0,
    t = 0, p = 1, n_obs = cells$n_obs[1], n_fe = cells$n_fe[1],
    r2_within = cells$r2_within[1], learn_lvl = 1L, draft_lvl = 1L
  )
  cells_all <- rbind(ref_row, cells, use.names = TRUE)
  cells_all[, `:=`(domain = dom, n_cnt = n_cnt_surf)]
  cells_all <- merge(cells_all, cell_meta, by = c("learn_lvl", "draft_lvl"), all.x = TRUE)
  setorder(cells_all, learn_lvl, draft_lvl)
  surf_res_list[[dom]] <- cells_all
}

surf_out <- rbindlist(surf_res_list)
setcolorder(surf_out, c("domain", "learn_lvl", "draft_lvl", "term", "beta", "se", "se_samp", "se_imp",
                        "t", "p", "n_cell", "pct_cell", "n_obs", "n_fe", "n_cnt", "r2_within"))
fwrite(surf_out, file.path(out_dir, "modC_25cell_surface.csv"))
message("  Saved modC_25cell_surface.csv (", nrow(surf_out), " rows)")

rm(surf_dt); gc()

# ==============================================================================
# PART 2: Firpo-Fortin-Lemieux (2009) RIF Unconditional Quantile Regression
# ==============================================================================
message("\n=== Part 2: RIF-UQR (Q10, Q25, Q50, Q75, Q90 + exact Q90-Q10) ===")
taus <- c(0.10, 0.25, 0.50, 0.75, 0.90)
tau_labels <- c("Q10", "Q25", "Q50", "Q75", "Q90")
x_uqr <- c("ai_is_off_dom", "ai_is_bal_hvy", "ai_is_aug_dom", "ESCS", "MALE", "immig_any", "LANG_OTHER")

uqr_list <- list()
k <- 0L

for (dom in c("SCIE", "MATH", "READ", "CMPS")) {
  pv_cols <- paste0("PV", 1:10, dom)
  req_d <- c(pv_cols, x_uqr, "CNTSCHID", "W_FSTUWT")
  sub <- copy(cbt[complete.cases(cbt[, ..req_d])])
  # Drop singleton schools
  sn <- sub[, .N, by = CNTSCHID]
  sub <- sub[CNTSCHID %in% sn[N >= 2L, CNTSCHID]]
  n_cnt_d <- uniqueN(sub$CNT)

  # Exact senate weights normalized to sum to 1 for RIF density/quantile
  sw_cnt <- sub[, .(sw = sum(W_FSTUWT)), by = CNT]
  sub[sw_cnt, w_sen := W_FSTUWT * (5000 / i.sw), on = "CNT"]
  w_norm <- sub$w_sen / sum(sub$w_sen)

  message(sprintf("  Domain %s: N = %d, schools = %d, CNTs = %d",
                  dom, nrow(sub), uniqueN(sub$CNTSCHID), n_cnt_d))

  # Store Q10 and Q90 RIF matrices for exact Q90-Q10 difference test
  rif_q10_mat <- matrix(NA_real_, nrow = nrow(sub), ncol = 10L)
  rif_q90_mat <- matrix(NA_real_, nrow = nrow(sub), ncol = 10L)

  for (ti in seq_along(taus)) {
    tau <- taus[ti]
    tlbl <- tau_labels[ti]
    q_vals <- numeric(10L)
    f_vals <- numeric(10L)

    for (m in 1:10) {
      y_m <- sub[[pv_cols[m]]]
      rc <- compute_rif(y_m, w_norm, tau)
      q_vals[m] <- rc$q_tau
      f_vals[m] <- rc$f_hat
      set(sub, j = paste0("PV", m, "RIF"), value = rc$rif)
      if (tlbl == "Q10") rif_q10_mat[, m] <- rc$rif
      if (tlbl == "Q90") rif_q90_mat[, m] <- rc$rif
    }

    t0 <- proc.time()[3]
    res <- pisa_pv_brr_fe(
      dt = sub,
      pv_prefix = "RIF",
      x_cols = x_uqr,
      fe_col = "CNTSCHID",
      w_col = "W_FSTUWT",
      rep_prefix = "W_FSTURWT",
      n_pv = 10L,
      n_rep = 80L,
      fay = 0.5,
      senate_cnt_col = "CNT"
    )
    message(sprintf("    %s %s (q=%.1f): Aug=%+.2f, Off=%+.2f [%.1fs]",
                    dom, tlbl, mean(q_vals),
                    res[term == "ai_is_aug_dom", beta],
                    res[term == "ai_is_off_dom", beta],
                    proc.time()[3] - t0))

    res[, `:=`(
      domain = dom,
      quantile = tlbl,
      tau = tau,
      q_score_mean = round(mean(q_vals), 2),
      density_mean = signif(mean(f_vals), 4),
      n_cnt = n_cnt_d
    )]
    k <- k + 1L
    uqr_list[[k]] <- res
  }

  # Exact Q90 minus Q10 test (accounts for cross-quantile covariance across PVs & BRR!)
  for (m in 1:10) {
    set(sub, j = paste0("PV", m, "RIFDIFF"), value = rif_q90_mat[, m] - rif_q10_mat[, m])
  }
  res_diff <- pisa_pv_brr_fe(
    dt = sub,
    pv_prefix = "RIFDIFF",
    x_cols = x_uqr,
    fe_col = "CNTSCHID",
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_pv = 10L,
    n_rep = 80L,
    fay = 0.5,
    senate_cnt_col = "CNT"
  )
  message(sprintf("    %s Q90-Q10 diff: Aug=%+.2f (p=%.3g), Off=%+.2f (p=%.3g)",
                  dom,
                  res_diff[term == "ai_is_aug_dom", beta], res_diff[term == "ai_is_aug_dom", p],
                  res_diff[term == "ai_is_off_dom", beta], res_diff[term == "ai_is_off_dom", p]))
  res_diff[, `:=`(
    domain = dom,
    quantile = "Q90_minus_Q10",
    tau = NA_real_,
    q_score_mean = NA_real_,
    density_mean = NA_real_,
    n_cnt = n_cnt_d
  )]
  k <- k + 1L
  uqr_list[[k]] <- res_diff

  rm(sub, rif_q10_mat, rif_q90_mat); gc()
}

uqr_out <- rbindlist(uqr_list)
setcolorder(uqr_out, c("domain", "quantile", "tau", "q_score_mean", "density_mean",
                       "term", "beta", "se", "se_samp", "se_imp", "t", "p",
                       "n_obs", "n_fe", "n_cnt", "r2_within"))
fwrite(uqr_out, file.path(out_dir, "modC_rif_quantiles.csv"))
message("  Saved modC_rif_quantiles.csv (", nrow(uqr_out), " rows)")

# ==============================================================================
# PART 3: Write Concise Summary Markdown (outputs/deep_dive/modC/modC_summary.md)
# ==============================================================================
message("\n=== Part 3: Writing outputs/deep_dive/modC/modC_summary.md ===")

opt_scie <- surf_out[domain == "SCIE"][which.max(beta)]
min_scie <- surf_out[domain == "SCIE"][which.min(beta)]
opt_cmps <- surf_out[domain == "CMPS"][which.max(beta)]
min_cmps <- surf_out[domain == "CMPS"][which.min(beta)]

# Check Learn=1..5 along Draft=1 (Never draft) for inverted-U check
l_d1_scie <- surf_out[domain == "SCIE" & draft_lvl == 1L][order(learn_lvl)]
l_d1_cmps <- surf_out[domain == "CMPS" & draft_lvl == 1L][order(learn_lvl)]

md <- c(
  "# Deep-Dive Module C: 5x5 Non-Linear Dose-Response Surface & RIF Unconditional Quantile Regression",
  "",
  "Generated by [16_modC_surface_quantile.R](file://scripts/16_modC_surface_quantile.R) using exact Within-School FE (`CNTSCHID`), senate weights, 10 PVs (Rubin's Rules), and 80 Fay-BRR replicates (`k = 0.5`).",
  "",
  "- [modC_25cell_surface.csv](file://outputs/deep_dive/modC/modC_25cell_surface.csv)",
  "- [modC_rif_quantiles.csv](file://outputs/deep_dive/modC/modC_rif_quantiles.csv)",
  "- [fig7_modC_surface_quantiles.png](file://outputs/figures/fig7_modC_surface_quantiles.png)",
  "",
  "## 1. 5x5 Non-Linear Dose-Response Surface (`ST438Q04DA` Learn x `ST438Q03DA` Draft; 78 CNTs)",
  "",
  sprintf("- **Science (`SCIE`, N = %s, %s schools)**: Global optimum = **Learn=%d, Draft=%d** (**%+.2f pts**, SE %.2f, %.1f%% of students); Global minimum = **Learn=%d, Draft=%d** (**%+.2f pts**, SE %.2f, %.1f%% of students). Total surface span = **%.2f pts**.",
          format(opt_scie$n_obs, big.mark=","), format(opt_scie$n_fe, big.mark=","),
          opt_scie$learn_lvl, opt_scie$draft_lvl, opt_scie$beta, opt_scie$se, opt_scie$pct_cell,
          min_scie$learn_lvl, min_scie$draft_lvl, min_scie$beta, min_scie$se, min_scie$pct_cell,
          opt_scie$beta - min_scie$beta),
  sprintf("  - Pure learning trajectory (`Draft = 1`, Never draft): L1=0.00, L2=%+.2f, L3=%+.2f, L4=%+.2f, L5=%+.2f pts.",
          l_d1_scie$beta[2], l_d1_scie$beta[3], l_d1_scie$beta[4], l_d1_scie$beta[5]),
  sprintf("- **LDW (`CMPS`, N = %s, %s schools)**: Global optimum = **Learn=%d, Draft=%d** (**%+.2f pts**, SE %.2f); Global minimum = **Learn=%d, Draft=%d** (**%+.2f pts**, SE %.2f). Total surface span = **%.2f pts**.",
          format(opt_cmps$n_obs, big.mark=","), format(opt_cmps$n_fe, big.mark=","),
          opt_cmps$learn_lvl, opt_cmps$draft_lvl, opt_cmps$beta, opt_cmps$se,
          min_cmps$learn_lvl, min_cmps$draft_lvl, min_cmps$beta, min_cmps$se,
          opt_cmps$beta - min_cmps$beta),
  sprintf("  - Pure learning trajectory (`Draft = 1`, Never draft): L1=0.00, L2=%+.2f, L3=%+.2f, L4=%+.2f, L5=%+.2f pts.",
          l_d1_cmps$beta[2], l_d1_cmps$beta[3], l_d1_cmps$beta[4], l_d1_cmps$beta[5]),
  "",
  "## 2. RIF Unconditional Quantile Regression (Q10-Q90 & Exact Q90-Q10 Test)",
  "",
  "| Domain | Group | Q10 | Q25 | Q50 | Q75 | Q90 | Q90 - Q10 (SE, p) |",
  "|---|---|---:|---:|---:|---:|---:|---|"
)

for (dom in c("SCIE", "MATH", "READ", "CMPS")) {
  for (trm in c("ai_is_aug_dom", "ai_is_off_dom")) {
    glbl <- ifelse(trm == "ai_is_aug_dom", "Aug-Dom", "Off-Dom")
    qs <- sapply(tau_labels, function(tl) sprintf("%+.2f", uqr_out[domain == dom & quantile == tl & term == trm, beta]))
    dr <- uqr_out[domain == dom & quantile == "Q90_minus_Q10" & term == trm]
    md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s | %s | %+.2f (%.2f, p=%.3g) |",
                        dom, glbl, qs[1], qs[2], qs[3], qs[4], qs[5], dr$beta, dr$se, dr$p))
  }
}
writeLines(md, file.path(out_dir, "modC_summary.md"))

# ==============================================================================
# PART 4: Publication-Grade Figure 7 (4 panels: a-d)
# ==============================================================================
message("\n=== Part 4: Rendering Figure 7 (outputs/figures/fig7_modC_surface_quantiles) ===")

col_blue   <- "#0072B2"
col_orange <- "#E69F00"
col_verm   <- "#D55E00"
col_teal   <- "#009E73"
col_purple <- "#CC79A7"
col_dark   <- "#222222"

theme_pub <- function(base_size = 8.2) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      axis.title        = element_text(size = base_size, color = col_dark),
      axis.text         = element_text(size = base_size - 0.8, color = "#333333"),
      axis.line         = element_line(linewidth = 0.4, color = "#333333"),
      axis.ticks        = element_line(linewidth = 0.35, color = "#333333"),
      legend.title      = element_text(size = base_size - 1.0, color = col_dark),
      legend.text       = element_text(size = base_size - 1.0, color = "#333333"),
      legend.key.size   = unit(3.2, "mm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      panel.grid.major  = element_line(linewidth = 0.22, color = "#EAEAEA"),
      panel.grid.minor  = element_blank(),
      plot.margin       = margin(6, 8, 6, 8)
    )
}

lvl_labs <- c("Never", "1-2x/yr", "1-2x/mo", "1-2x/wk", "Daily")

make_heatmap <- function(dom_code, show_legend = TRUE) {
  hd <- copy(surf_out[domain == dom_code])
  hd[, learn_f := factor(learn_lvl, levels = 1:5, labels = lvl_labs)]
  hd[, draft_f := factor(draft_lvl, levels = 1:5, labels = lvl_labs)]
  hd[, stars := fifelse(learn_lvl == 1L & draft_lvl == 1L, "",
                fifelse(p < 0.001, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", ""))))]
  hd[, txt := ifelse(learn_lvl == 1L & draft_lvl == 1L, "Ref\n(0.0)",
                     sprintf("%+.1f%s", beta, stars))]
  hd[, txt_col := ifelse(abs(beta) > 13, "white", "#1A1A1A")]

  # Highlight global optimum cell
  opt_c <- hd[which.max(beta)]

  ggplot(hd, aes(x = draft_f, y = learn_f, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_tile(data = opt_c, fill = NA, color = "#111111", linewidth = 1.1) +
    geom_text(aes(label = txt, color = txt_col), size = 2.45, fontface = "bold", lineheight = 0.9) +
    scale_color_identity() +
    scale_fill_gradient2(
      low = "#B2182B", mid = "#F7F7F7", high = "#2166AC",
      midpoint = 0, limits = c(-20, 20), oob = scales::squish,
      name = paste0(dom_code, "\npts")
    ) +
    labs(
      x = "AI for drafting assignments (ST438Q03DA)",
      y = "AI to help learn (ST438Q04DA)"
    ) +
    theme_pub(base_size = 8.0) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_blank(),
      legend.position = if (show_legend) "right" else "none",
      legend.key.height = unit(7, "mm"),
      legend.key.width  = unit(3.2, "mm")
    )
}

p7a <- make_heatmap("SCIE", show_legend = TRUE)
p7b <- make_heatmap("CMPS", show_legend = TRUE)

# Panels c & d: Q10-Q90 RIF quantile curves across 4 domains (Aug-Dom in c, Off-Dom in d)
uqr_plot <- uqr_out[quantile %in% tau_labels & term %in% c("ai_is_aug_dom", "ai_is_off_dom")]
uqr_plot[, q_num := tau * 100]
uqr_plot[, dom_lbl := factor(
  domain,
  levels = c("READ", "SCIE", "MATH", "CMPS"),
  labels = c("Reading", "Science", "Mathematics", "LDW (CMPS)")
)]
uqr_plot[, `:=`(ci_lo = beta - 1.96 * se, ci_hi = beta + 1.96 * se)]

dom_cols <- c("Reading" = col_purple, "Science" = col_blue, "Mathematics" = col_orange, "LDW (CMPS)" = col_teal)
dom_shps <- c("Reading" = 18, "Science" = 16, "Mathematics" = 17, "LDW (CMPS)" = 15)

p7c <- ggplot(uqr_plot[term == "ai_is_aug_dom"],
              aes(x = q_num, y = beta, color = dom_lbl, shape = dom_lbl, group = dom_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "#666666") +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi, fill = dom_lbl), alpha = 0.12, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.0) +
  scale_color_manual(values = dom_cols) +
  scale_fill_manual(values = dom_cols) +
  scale_shape_manual(values = dom_shps) +
  scale_x_continuous(breaks = c(10, 25, 50, 75, 90), labels = c("Q10", "Q25", "Q50", "Q75", "Q90")) +
  labs(x = "Unconditional achievement quantile", y = "Augmentation-dominant vs. Non/Rare (pts)") +
  theme_pub(base_size = 8.0) +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

p7d <- ggplot(uqr_plot[term == "ai_is_off_dom"],
              aes(x = q_num, y = beta, color = dom_lbl, shape = dom_lbl, group = dom_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "#666666") +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi, fill = dom_lbl), alpha = 0.12, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.0) +
  scale_color_manual(values = dom_cols) +
  scale_fill_manual(values = dom_cols) +
  scale_shape_manual(values = dom_shps) +
  scale_x_continuous(breaks = c(10, 25, 50, 75, 90), labels = c("Q10", "Q25", "Q50", "Q75", "Q90")) +
  labs(x = "Unconditional achievement quantile", y = "Offloading-dominant vs. Non/Rare (pts)") +
  theme_pub(base_size = 8.0) +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

fig7 <- (p7a | p7b) / (p7c | p7d) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(plot.margin = margin(2, 2, 2, 2))
  ) &
  theme(plot.tag = element_text(face = "bold", size = 11, color = col_dark),
        plot.tag.position = c(0.01, 0.99))

ggsave(file.path(fig_dir, "fig7_modC_surface_quantiles.pdf"), fig7, width = 195, height = 165, units = "mm", device = "pdf")
ggsave(file.path(fig_dir, "fig7_modC_surface_quantiles.png"), fig7, width = 195, height = 165, units = "mm", dpi = 300, bg = "white")
message("Saved fig7_modC_surface_quantiles.pdf and .png! Module C complete.")
