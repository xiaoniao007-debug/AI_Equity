#!/usr/bin/env Rscript
# 05_rq1_equity_decomposition.R
# Phase 3 - RQ1: Multidimensional Equity Profiling & Oaxaca-Blinder / Fairlie Decomposition
# Outputs:
#   - outputs/rq1/rq1_equity_gaps.csv
#   - outputs/rq1/rq1_ictq_school_vs_home.csv
#   - outputs/rq1/rq1_oaxaca_blinder.csv
#   - outputs/rq1/rq1_fairlie.csv
#   - outputs/rq1/rq1_summary.md

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

base_dir <- "."
source(file.path(base_dir, "scripts", "lib_pisa_stats.R"))

out_dir <- file.path(base_dir, "outputs", "rq1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading analytic dataset...")
dt <- readRDS(file.path(base_dir, "data", "processed", "pisa2025_analytic.rds"))
cbt <- dt[Option_LDW == 1]
rm(dt); gc()

rep_cols <- paste0("W_FSTURWT", 1:80)
brr_denom <- 80 * (1 - 0.5)^2  # 20

# Precompute senate-scaled replicate weights on CBT-84 for fast gap profiling
sen_scale <- cbt$SENWT / cbt$W_FSTUWT
W_sen_rep <- as.matrix(cbt[, ..rep_cols]) * sen_scale
w_sen0 <- cbt$SENWT

# Helper: fast Fay-BRR group difference (Group 1 minus Group 0) using senate weights
calc_gap_brr <- function(idx_stratum, y_vec, g_vec, cnt_vec, scale_pct = FALSE) {
  ok1 <- idx_stratum & !is.na(y_vec) & !is.na(g_vec) & g_vec == 1L & !is.na(w_sen0) & w_sen0 > 0
  ok0 <- idx_stratum & !is.na(y_vec) & !is.na(g_vec) & g_vec == 0L & !is.na(w_sen0) & w_sen0 > 0
  n1 <- sum(ok1); n0 <- sum(ok0)
  if (n1 < 30L || n0 < 30L) {
    return(list(m1 = NA_real_, se1 = NA_real_, m0 = NA_real_, se0 = NA_real_,
                diff = NA_real_, se = NA_real_, t = NA_real_, p = NA_real_,
                n_g1 = n1, n_g0 = n0, n_cnt = 0L))
  }
  mult <- if (scale_pct) 100 else 1
  y1 <- y_vec[ok1] * mult; w1 <- w_sen0[ok1]; W1 <- W_sen_rep[ok1, , drop = FALSE]
  y0 <- y_vec[ok0] * mult; w0 <- w_sen0[ok0]; W0 <- W_sen_rep[ok0, , drop = FALSE]

  m1 <- sum(w1 * y1) / sum(w1)
  m0 <- sum(w0 * y0) / sum(w0)
  d0 <- m1 - m0

  m1_r <- as.numeric(crossprod(W1, y1) / colSums(W1))
  m0_r <- as.numeric(crossprod(W0, y0) / colSums(W0))
  d_r  <- m1_r - m0_r

  se1 <- sqrt(sum((m1_r - m1)^2) / brr_denom)
  se0 <- sqrt(sum((m0_r - m0)^2) / brr_denom)
  sed <- sqrt(sum((d_r - d0)^2) / brr_denom)
  t_val <- d0 / sed
  p_val <- 2 * stats::pnorm(-abs(t_val))
  n_cnt <- uniqueN(cnt_vec[ok1 | ok0])

  list(m1 = m1, se1 = se1, m0 = m0, se0 = se0,
       diff = d0, se = sed, t = t_val, p = p_val,
       n_g1 = n1, n_g0 = n0, n_cnt = n_cnt)
}

# Construct clean 1/0 contrast indicators
cbt[, `:=`(
  g_escs_q4_q1   = fifelse(escs_q_cnt == 4L, 1L, fifelse(escs_q_cnt == 1L, 0L, NA_integer_)),
  g_city_rural   = fifelse(sch_urban == "City", 1L, fifelse(sch_urban == "Rural", 0L, NA_integer_)),
  g_priv_pub     = fifelse(sch_public == 0L, 1L, fifelse(sch_public == 1L, 0L, NA_integer_)),
  g_native_immig = fifelse(immig_any == 0L, 1L, fifelse(immig_any == 1L, 0L, NA_integer_)),
  g_fem_male     = fifelse(MALE == 0L, 1L, fifelse(MALE == 1L, 0L, NA_integer_)),
  # ICTQ home minus school frequency
  ic_ai_home_minus_sch = ic_ai_freq_home - ic_ai_freq_sch,
  ic_ai_wk_sch   = fifelse(!is.na(ic_ai_freq_sch), as.integer(ic_ai_freq_sch >= 3), NA_integer_),
  ic_ai_wk_home  = fifelse(!is.na(ic_ai_freq_home), as.integer(ic_ai_freq_home >= 3), NA_integer_),
  ic_ai_int_agr  = fifelse(!is.na(IC182Q05DA), as.integer(IC182Q05DA >= 3), NA_integer_)
)]

strata <- list(
  list(name = "Pooled",  idx = rep(TRUE, nrow(cbt))),
  list(name = "OECD",    idx = cbt$OECD == 1L),
  list(name = "Partner", idx = cbt$OECD == 0L)
)

contrasts <- list(
  list(name = "ESCS_Q4_vs_Q1",       col = "g_escs_q4_q1",   g1 = "ESCS Q4",      g0 = "ESCS Q1"),
  list(name = "City_vs_Rural",       col = "g_city_rural",   g1 = "City",         g0 = "Rural"),
  list(name = "Private_vs_Public",   col = "g_priv_pub",     g1 = "Private",      g0 = "Public"),
  list(name = "Native_vs_Immigrant", col = "g_native_immig", g1 = "Native",       g0 = "Immigrant"),
  list(name = "Female_vs_Male",      col = "g_fem_male",     g1 = "Female/Other", g0 = "Male")
)

# ==============================================================================
# 1. Main CBT Equity Gaps (outputs/rq1/rq1_equity_gaps.csv)
# ==============================================================================
message("\n=== 1. Computing Main CBT Multidimensional Equity Gaps ===")
main_outcomes <- list(
  list(name = "ai_weekly_pct",   col = "ai_any_wk",     pct = TRUE),
  list(name = "ai_aug_dom_pct",  col = "ai_is_aug_dom", pct = TRUE),
  list(name = "ai_off_dom_pct",  col = "ai_is_off_dom", pct = TRUE),
  list(name = "ai_qual_idx",     col = "ai_qual_idx",   pct = FALSE),
  list(name = "ai_eval_often_pct", col = "ai_eval_often", pct = TRUE),
  list(name = "AIUSESCH",        col = "AIUSESCH",      pct = FALSE)
)

gap_rows <- list()
k <- 0L
for (st in strata) {
  for (ct in contrasts) {
    g_vec <- cbt[[ct$col]]
    for (oc in main_outcomes) {
      res <- calc_gap_brr(st$idx, cbt[[oc$col]], g_vec, cbt$CNT, scale_pct = oc$pct)
      k <- k + 1L
      gap_rows[[k]] <- data.table(
        stratum = st$name,
        contrast = ct$name,
        group1 = ct$g1,
        group0 = ct$g0,
        outcome = oc$name,
        mean_g1 = round(res$m1, 4),
        se_g1   = round(res$se1, 4),
        mean_g0 = round(res$m0, 4),
        se_g0   = round(res$se0, 4),
        diff    = round(res$diff, 4),
        se_diff = round(res$se, 4),
        t_stat  = round(res$t, 2),
        p_val   = signif(res$p, 4),
        n_g1    = res$n_g1,
        n_g0    = res$n_g0,
        n_cnt   = res$n_cnt
      )
    }
  }
}
rq1_gaps <- rbindlist(gap_rows)
fwrite(rq1_gaps, file.path(out_dir, "rq1_equity_gaps.csv"))
message("  Saved rq1_equity_gaps.csv (", nrow(rq1_gaps), " rows)")

# ==============================================================================
# 2. ICTQ 44-CNT Subsample: School vs Home AI & AI/ML Interest
# ==============================================================================
message("\n=== 2. Computing ICTQ 44-CNT School vs Home AI Equity Gaps ===")
ict_idx <- cbt$Option_ICTQ == 1L
ict_outcomes <- list(
  list(name = "ic_ai_freq_sch",       col = "ic_ai_freq_sch",       pct = FALSE),
  list(name = "ic_ai_freq_home",      col = "ic_ai_freq_home",      pct = FALSE),
  list(name = "ic_ai_home_minus_sch", col = "ic_ai_home_minus_sch", pct = FALSE),
  list(name = "ic_ai_wk_sch_pct",     col = "ic_ai_wk_sch",         pct = TRUE),
  list(name = "ic_ai_wk_home_pct",    col = "ic_ai_wk_home",        pct = TRUE),
  list(name = "ic_ai_avail_sch_pct",  col = "ic_ai_avail_sch",      pct = TRUE),
  list(name = "ic_ai_avail_home_pct", col = "ic_ai_avail_home",     pct = TRUE),
  list(name = "ic_ai_interest_mean",  col = "IC182Q05DA",           pct = FALSE),
  list(name = "ic_ai_interest_agr_pct", col = "ic_ai_int_agr",      pct = TRUE)
)

ict_rows <- list()
k <- 0L
for (st in strata) {
  st_ict <- st$idx & ict_idx
  # Overall row first
  for (oc in ict_outcomes) {
    ok <- st_ict & !is.na(cbt[[oc$col]]) & !is.na(w_sen0) & w_sen0 > 0
    mult <- if (oc$pct) 100 else 1
    y <- cbt[[oc$col]][ok] * mult; w <- w_sen0[ok]; Wr <- W_sen_rep[ok, , drop = FALSE]
    m0 <- sum(w * y) / sum(w)
    mr <- as.numeric(crossprod(Wr, y) / colSums(Wr))
    se0 <- sqrt(sum((mr - m0)^2) / brr_denom)
    k <- k + 1L
    ict_rows[[k]] <- data.table(
      stratum = st$name, contrast = "Overall", group1 = "All", group0 = NA_character_,
      outcome = oc$name, mean_g1 = round(m0, 4), se_g1 = round(se0, 4),
      mean_g0 = NA_real_, se_g0 = NA_real_, diff = NA_real_, se_diff = NA_real_,
      t_stat = NA_real_, p_val = NA_real_, n_g1 = sum(ok), n_g0 = 0L,
      n_cnt = uniqueN(cbt$CNT[ok])
    )
  }
  # Contrast rows
  for (ct in contrasts) {
    g_vec <- cbt[[ct$col]]
    for (oc in ict_outcomes) {
      res <- calc_gap_brr(st_ict, cbt[[oc$col]], g_vec, cbt$CNT, scale_pct = oc$pct)
      k <- k + 1L
      ict_rows[[k]] <- data.table(
        stratum = st$name, contrast = ct$name, group1 = ct$g1, group0 = ct$g0,
        outcome = oc$name,
        mean_g1 = round(res$m1, 4), se_g1 = round(res$se1, 4),
        mean_g0 = round(res$m0, 4), se_g0 = round(res$se0, 4),
        diff = round(res$diff, 4), se_diff = round(res$se, 4),
        t_stat = round(res$t, 2), p_val = signif(res$p, 4),
        n_g1 = res$n_g1, n_g0 = res$n_g0, n_cnt = res$n_cnt
      )
    }
  }
}
rq1_ictq <- rbindlist(ict_rows)
fwrite(rq1_ictq, file.path(out_dir, "rq1_ictq_school_vs_home.csv"))
message("  Saved rq1_ictq_school_vs_home.csv (", nrow(rq1_ictq), " rows)")

# Free large precomputed matrix before OB / Fairlie
rm(W_sen_rep, w_sen0, sen_scale); gc()

# ==============================================================================
# 3. Twofold Pooled Oaxaca-Blinder Decomposition (outputs/rq1/rq1_oaxaca_blinder.csv)
# ==============================================================================
message("\n=== 3. Running Twofold Pooled Oaxaca-Blinder Decompositions ===")
# Covariate blocks tailored to each contrast to avoid collinearity with group_col
blocks_escs <- list(
  Family_Background    = c("MALE", "immig_any", "LANG_OTHER"),
  School_Resources     = c("sch_escs", "DIGPREP", "sch_1to1_dev", "sch_rural", "sch_public"),
  School_AI_Governance = c("SC265Q13DA", "sch_dig_policy_idx", "sch_phone_ban"),
  Student_SRL          = c("SELFREG", "GOALSET", "ST433Q06DA_rev")
)
blocks_urban <- list(
  Family_Background    = c("ESCS", "MALE", "immig_any", "LANG_OTHER"),
  School_Resources     = c("sch_escs", "DIGPREP", "sch_1to1_dev", "sch_public"),
  School_AI_Governance = c("SC265Q13DA", "sch_dig_policy_idx", "sch_phone_ban"),
  Student_SRL          = c("SELFREG", "GOALSET", "ST433Q06DA_rev")
)
blocks_school <- list(
  Family_Background    = c("ESCS", "MALE", "immig_any", "LANG_OTHER"),
  School_Resources     = c("sch_escs", "DIGPREP", "sch_1to1_dev", "sch_rural"),
  School_AI_Governance = c("SC265Q13DA", "sch_dig_policy_idx", "sch_phone_ban"),
  Student_SRL          = c("SELFREG", "GOALSET", "ST433Q06DA_rev")
)

ob_specs <- list(
  list(outcome = "ai_qual_idx", contrast = "ESCS_Q4_vs_Q1",     gcol = "g_escs_q4_q1", blocks = blocks_escs),
  list(outcome = "ai_qual_idx", contrast = "City_vs_Rural",     gcol = "g_city_rural", blocks = blocks_urban),
  list(outcome = "ai_qual_idx", contrast = "Private_vs_Public", gcol = "g_priv_pub",   blocks = blocks_school),
  list(outcome = "AIUSESCH",    contrast = "ESCS_Q4_vs_Q1",     gcol = "g_escs_q4_q1", blocks = blocks_escs)
)

ob_results <- list()
k <- 0L
for (sp in ob_specs) {
  for (st_name in c("Pooled", "OECD", "Partner")) {
    sub_dt <- if (st_name == "Pooled") cbt else if (st_name == "OECD") cbt[OECD == 1L] else cbt[OECD == 0L]
    message(sprintf("  OB: %s | %s | %s ...", sp$outcome, sp$contrast, st_name))
    # Count CNTs in complete-case OB sample
    req_c <- unique(c(sp$outcome, sp$gcol, unlist(sp$blocks, use.names = FALSE), "W_FSTUWT"))
    cc_mask <- complete.cases(sub_dt[, ..req_c]) & sub_dt[[sp$gcol]] %in% c(0L, 1L) & sub_dt$W_FSTUWT > 0
    n_cnt_ob <- uniqueN(sub_dt$CNT[cc_mask])

    res <- pisa_oaxaca_blinder(
      dt = sub_dt[cc_mask],
      y_col = sp$outcome,
      group_col = sp$gcol,
      x_blocks = sp$blocks,
      w_col = "W_FSTUWT",
      rep_prefix = "W_FSTURWT",
      n_rep = 80L,
      fay = 0.5,
      senate_cnt_col = "CNT"
    )
    res[, `:=`(
      outcome = sp$outcome,
      contrast = sp$contrast,
      stratum = st_name,
      n_cnt = n_cnt_ob
    )]
    setcolorder(res, c("outcome", "contrast", "stratum", "n_cnt", "component",
                       "estimate", "se", "t", "p", "share_of_gap", "share_se", "n_obs", "n_g1", "n_g0"))
    k <- k + 1L
    ob_results[[k]] <- res
  }
}
rq1_ob <- rbindlist(ob_results)
fwrite(rq1_ob, file.path(out_dir, "rq1_oaxaca_blinder.csv"))
message("  Saved rq1_oaxaca_blinder.csv (", nrow(rq1_ob), " rows)")

# ==============================================================================
# 4. Fairlie Nonlinear Logit Decomposition (outputs/rq1/rq1_fairlie.csv)
# ==============================================================================
message("\n=== 4. Running Fairlie Nonlinear Logit Decompositions (ESCS Q4 vs Q1) ===")
fairlie_outcomes <- c("ai_is_aug_dom", "ai_is_off_dom", "ai_eval_often")
fl_results <- list()
k <- 0L
for (oc in fairlie_outcomes) {
  for (st_name in c("Pooled", "OECD", "Partner")) {
    sub_dt <- if (st_name == "Pooled") cbt else if (st_name == "OECD") cbt[OECD == 1L] else cbt[OECD == 0L]
    req_c <- unique(c(oc, "g_escs_q4_q1", unlist(blocks_escs, use.names = FALSE), "W_FSTUWT"))
    cc_mask <- complete.cases(sub_dt[, ..req_c]) & sub_dt$g_escs_q4_q1 %in% c(0L, 1L) &
               sub_dt[[oc]] %in% c(0L, 1L) & sub_dt$W_FSTUWT > 0
    n_cnt_fl <- uniqueN(sub_dt$CNT[cc_mask])
    message(sprintf("  Fairlie: %s | ESCS_Q4_vs_Q1 | %s (N=%d, CNTs=%d) ...",
                    oc, st_name, sum(cc_mask), n_cnt_fl))
    t0 <- proc.time()[3]
    res <- pisa_fairlie(
      dt = sub_dt[cc_mask],
      y_col = oc,
      group_col = "g_escs_q4_q1",
      x_blocks = blocks_escs,
      w_col = "W_FSTUWT",
      rep_prefix = "W_FSTURWT",
      n_rep = 80L,
      fay = 0.5,
      n_orderings = 24L,
      n_quantiles = 1000L,
      seed = 2025L,
      senate_cnt_col = "CNT"
    )
    message(sprintf("    done in %.1f sec", proc.time()[3] - t0))
    res[, `:=`(
      outcome = oc,
      contrast = "ESCS_Q4_vs_Q1",
      stratum = st_name,
      n_cnt = n_cnt_fl
    )]
    setcolorder(res, c("outcome", "contrast", "stratum", "n_cnt", "component",
                       "estimate", "se", "t", "p", "share_of_gap", "share_se", "n_obs", "n_g1", "n_g0"))
    k <- k + 1L
    fl_results[[k]] <- res
  }
}
rq1_fl <- rbindlist(fl_results)
fwrite(rq1_fl, file.path(out_dir, "rq1_fairlie.csv"))
message("  Saved rq1_fairlie.csv (", nrow(rq1_fl), " rows)")

# ==============================================================================
# 5. Concise Markdown Summary (outputs/rq1/rq1_summary.md)
# ==============================================================================
message("\n=== 5. Writing outputs/rq1/rq1_summary.md ===")

# Helper to pull single OB row
get_ob <- function(oc, ct, st, comp) {
  r <- rq1_ob[outcome == oc & contrast == ct & stratum == st & component == comp]
  if (nrow(r) == 0) return(list(est = NA, se = NA, sh = NA, n = NA, cnt = NA))
  list(est = r$estimate[1], se = r$se[1], sh = r$share_of_gap[1] * 100, n = r$n_obs[1], cnt = r$n_cnt[1])
}
get_fl <- function(oc, st, comp) {
  r <- rq1_fl[outcome == oc & stratum == st & component == comp]
  if (nrow(r) == 0) return(list(est = NA, se = NA, sh = NA, n = NA, cnt = NA))
  list(est = r$estimate[1] * 100, se = r$se[1] * 100, sh = r$share_of_gap[1] * 100, n = r$n_obs[1], cnt = r$n_cnt[1])
}

ob_raw <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "raw_gap")
ob_exp <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "explained_total")
ob_unx <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "unexplained_total")
ob_fam <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "Family_Background")
ob_sch <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "School_Resources")
ob_gov <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "School_AI_Governance")
ob_srl <- get_ob("ai_qual_idx", "ESCS_Q4_vs_Q1", "Pooled", "Student_SRL")

ob_urb_raw <- get_ob("ai_qual_idx", "City_vs_Rural", "Pooled", "raw_gap")
ob_urb_exp <- get_ob("ai_qual_idx", "City_vs_Rural", "Pooled", "explained_total")
ob_urb_sch <- get_ob("ai_qual_idx", "City_vs_Rural", "Pooled", "School_Resources")
ob_urb_srl <- get_ob("ai_qual_idx", "City_vs_Rural", "Pooled", "Student_SRL")

ob_prv_raw <- get_ob("ai_qual_idx", "Private_vs_Public", "Pooled", "raw_gap")
ob_prv_exp <- get_ob("ai_qual_idx", "Private_vs_Public", "Pooled", "explained_total")
ob_prv_sch <- get_ob("ai_qual_idx", "Private_vs_Public", "Pooled", "School_Resources")
ob_prv_srl <- get_ob("ai_qual_idx", "Private_vs_Public", "Pooled", "Student_SRL")

fl_aug_raw <- get_fl("ai_is_aug_dom", "Pooled", "raw_gap")
fl_aug_exp <- get_fl("ai_is_aug_dom", "Pooled", "explained_total")
fl_aug_sch <- get_fl("ai_is_aug_dom", "Pooled", "School_Resources")
fl_aug_srl <- get_fl("ai_is_aug_dom", "Pooled", "Student_SRL")

fl_off_raw <- get_fl("ai_is_off_dom", "Pooled", "raw_gap")
fl_off_exp <- get_fl("ai_is_off_dom", "Pooled", "explained_total")
fl_off_srl <- get_fl("ai_is_off_dom", "Pooled", "Student_SRL")

fl_evl_raw <- get_fl("ai_eval_often", "Pooled", "raw_gap")
fl_evl_exp <- get_fl("ai_eval_often", "Pooled", "explained_total")
fl_evl_sch <- get_fl("ai_eval_often", "Pooled", "School_Resources")
fl_evl_gov <- get_fl("ai_eval_often", "Pooled", "School_AI_Governance")
fl_evl_srl <- get_fl("ai_eval_often", "Pooled", "Student_SRL")

ict_ov_sch  <- rq1_ictq[stratum == "Pooled" & contrast == "Overall" & outcome == "ic_ai_wk_sch_pct"]
ict_ov_home <- rq1_ictq[stratum == "Pooled" & contrast == "Overall" & outcome == "ic_ai_wk_home_pct"]
ict_ov_av_s <- rq1_ictq[stratum == "Pooled" & contrast == "Overall" & outcome == "ic_ai_avail_sch_pct"]
ict_ov_av_h <- rq1_ictq[stratum == "Pooled" & contrast == "Overall" & outcome == "ic_ai_avail_home_pct"]
ict_escs_s  <- rq1_ictq[stratum == "Pooled" & contrast == "ESCS_Q4_vs_Q1" & outcome == "ic_ai_wk_sch_pct"]
ict_escs_h  <- rq1_ictq[stratum == "Pooled" & contrast == "ESCS_Q4_vs_Q1" & outcome == "ic_ai_wk_home_pct"]
ict_escs_i  <- rq1_ictq[stratum == "Pooled" & contrast == "ESCS_Q4_vs_Q1" & outcome == "ic_ai_interest_agr_pct"]

md <- c(
  "# RQ1 Summary: Multidimensional AI Equity & Oaxaca-Blinder / Fairlie Decomposition",
  "",
  "Generated by [05_rq1_equity_decomposition.R](file://scripts/05_rq1_equity_decomposition.R) using `SENWT` + 80 Fay-BRR replicates (`k = 0.5`).",
  "",
  "- [rq1_equity_gaps.csv](file://outputs/rq1/rq1_equity_gaps.csv)",
  "- [rq1_ictq_school_vs_home.csv](file://outputs/rq1/rq1_ictq_school_vs_home.csv)",
  "- [rq1_oaxaca_blinder.csv](file://outputs/rq1/rq1_oaxaca_blinder.csv)",
  "- [rq1_fairlie.csv](file://outputs/rq1/rq1_fairlie.csv)",
  "",
  "## 1. ICTQ 44-System Subsample: In-School vs. Outside-School AI & AI/ML Interest",
  "",
  sprintf("- **Overall weekly+ AI tool use (44 CNTs, excl. 'Not available' code 6)**: Outside school = **%.2f%%** (SE %.2f) vs. At school = **%.2f%%** (SE %.2f). Availability: Home = **%.2f%%** vs. School = **%.2f%%**.",
          ict_ov_home$mean_g1, ict_ov_home$se_g1, ict_ov_sch$mean_g1, ict_ov_sch$se_g1,
          ict_ov_av_h$mean_g1, ict_ov_av_s$mean_g1),
  sprintf("- **ESCS Q4 minus Q1 gaps (44 CNTs)**: Home weekly AI = **%+.2f pp** (SE %.2f) vs. School weekly AI = **%+.2f pp** (SE %.2f); Interest in AI/ML (Agree/Strongly Agree) = **%+.2f pp** (SE %.2f).",
          ict_escs_h$diff, ict_escs_h$se_diff, ict_escs_s$diff, ict_escs_s$se_diff,
          ict_escs_i$diff, ict_escs_i$se_diff),
  "",
  "## 2. Twofold Pooled Oaxaca-Blinder Decomposition (`ai_qual_idx`, Pooled Senate-Weighted)",
  "",
  sprintf("- **ESCS Q4 vs. Q1** (N = %s across %d CNTs): Raw gap = **%+.4f** (SE %.4f). Explained = **%+.4f (%.1f%%)**; Unexplained = **%+.4f (%.1f%%)**.",
          format(ob_raw$n, big.mark=","), ob_raw$cnt, ob_raw$est, ob_raw$se,
          ob_exp$est, ob_exp$sh, ob_unx$est, ob_unx$sh),
  sprintf("  - Block shares of gap: **Student SRL & Metacognition = %.1f%%** (%+.4f); **School Resources & SES = %.1f%%** (%+.4f); **School AI Governance/PD = %.1f%%** (%+.4f); **Family/Demographics = %.1f%%** (%+.4f).",
          ob_srl$sh, ob_srl$est, ob_sch$sh, ob_sch$est, ob_gov$sh, ob_gov$est, ob_fam$sh, ob_fam$est),
  sprintf("- **City vs. Rural** (N = %s across %d CNTs): Raw gap = **%+.4f** (SE %.4f). Explained = **%.1f%%** (School Resources = %.1f%%; Student SRL = %.1f%%).",
          format(ob_urb_raw$n, big.mark=","), ob_urb_raw$cnt, ob_urb_raw$est, ob_urb_raw$se,
          ob_urb_exp$sh, ob_urb_sch$sh, ob_urb_srl$sh),
  sprintf("- **Private vs. Public** (N = %s across %d CNTs): Raw gap = **%+.4f** (SE %.4f). Explained = **%.1f%%** (School Resources = %.1f%%; Student SRL = %.1f%%).",
          format(ob_prv_raw$n, big.mark=","), ob_prv_raw$cnt, ob_prv_raw$est, ob_prv_raw$se,
          ob_prv_exp$sh, ob_prv_sch$sh, ob_prv_srl$sh),
  "",
  "## 3. Fairlie Nonlinear Logit Decomposition (ESCS Q4 vs. Q1, Pooled, 24 exact permutations + 80 Fay-BRR)",
  "",
  sprintf("- **Augmentation-Dominant** (N = %s, %d CNTs): Raw gap = **%+.2f pp** (SE %.2f). Explained = **%.1f%%** (Student SRL = %.1f%%, School Resources = %.1f%%).",
          format(fl_aug_raw$n, big.mark=","), fl_aug_raw$cnt, fl_aug_raw$est, fl_aug_raw$se,
          fl_aug_exp$sh, fl_aug_srl$sh, fl_aug_sch$sh),
  sprintf("- **Offloading-Dominant** (N = %s, %d CNTs): Raw gap = **%+.2f pp** (SE %.2f). Explained = **%.1f%%** (Student SRL = %.1f%%).",
          format(fl_off_raw$n, big.mark=","), fl_off_raw$cnt, fl_off_raw$est, fl_off_raw$se,
          fl_off_exp$sh, fl_off_srl$sh),
  sprintf("- **Critical AI Info Eval Often** (N = %s, %d CNTs): Raw gap = **%+.2f pp** (SE %.2f). Explained = **%.1f%%** (Student SRL = %.1f%%, School Resources = %.1f%%, School AI Gov/PD = %.1f%%).",
          format(fl_evl_raw$n, big.mark=","), fl_evl_raw$cnt, fl_evl_raw$est, fl_evl_raw$se,
          fl_evl_exp$sh, fl_evl_srl$sh, fl_evl_sch$sh, fl_evl_gov$sh)
)
writeLines(md, file.path(out_dir, "rq1_summary.md"))
message("Done! All RQ1 outputs saved to outputs/rq1/")
