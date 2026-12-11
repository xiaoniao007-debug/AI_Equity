#!/usr/bin/env Rscript
# 04_exploratory_baseline.R
# Exploratory baseline equity profiling using exact Fay-BRR (k=0.5, 80 replicates, factor 1/20)
# Outputs:
#   - outputs/baseline/country_ai_summary.csv (all 84 CBT CNTs)
#   - outputs/baseline/subgroup_equity_baseline.csv (pooled SENWT + OECD vs Partner)
#   - outputs/baseline/baseline_diagnostic.md

suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- "."
proc_path <- file.path(base_dir, "data", "processed", "pisa2025_analytic.rds")
out_dir <- file.path(base_dir, "outputs", "baseline")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading analytic dataset: ", proc_path)
dt <- readRDS(proc_path)

rep_cols <- paste0("W_FSTURWT", 1:80)
fay_k <- 0.5
brr_denom <- length(rep_cols) * (1 - fay_k)^2  # 80 * 0.25 = 20

# Vectorized Fay-BRR weighted mean & SE for a subset (matrix ops: super fast)
brr_mean_vec <- function(y, w0, W_rep) {
  ok <- !is.na(y) & !is.na(w0) & w0 > 0
  n_obs <- sum(ok)
  if (n_obs < 10) return(list(est = NA_real_, se = NA_real_, n = n_obs))
  y_ok <- y[ok]
  w0_ok <- w0[ok]
  W_ok <- W_rep[ok, , drop = FALSE]
  est <- sum(w0_ok * y_ok) / sum(w0_ok)
  est_r <- as.numeric(crossprod(W_ok, y_ok) / colSums(W_ok))
  se <- sqrt(sum((est_r - est)^2) / brr_denom)
  list(est = est, se = se, n = n_obs)
}

# Vectorized Fay-BRR difference (Group A minus Group B)
brr_diff_vec <- function(y, grp, val_a, val_b, w0, W_rep) {
  ok_a <- !is.na(y) & !is.na(grp) & grp == val_a & !is.na(w0) & w0 > 0
  ok_b <- !is.na(y) & !is.na(grp) & grp == val_b & !is.na(w0) & w0 > 0
  na <- sum(ok_a); nb <- sum(ok_b)
  if (na < 10 || nb < 10) return(list(diff = NA_real_, se = NA_real_, na = na, nb = nb))
  ya <- y[ok_a]; wa <- w0[ok_a]; Wa <- W_rep[ok_a, , drop = FALSE]
  yb <- y[ok_b]; wb <- w0[ok_b]; Wb <- W_rep[ok_b, , drop = FALSE]
  ma0 <- sum(wa * ya) / sum(wa)
  mb0 <- sum(wb * yb) / sum(wb)
  diff0 <- ma0 - mb0
  mar <- as.numeric(crossprod(Wa, ya) / colSums(Wa))
  mbr <- as.numeric(crossprod(Wb, yb) / colSums(Wb))
  diffr <- mar - mbr
  se <- sqrt(sum((diffr - diff0)^2) / brr_denom)
  list(diff = diff0, se = se, na = na, nb = nb)
}

# Restrict to the 84 CBT CNTs (Option_LDW == 1)
cbt <- dt[Option_LDW == 1]
rm(dt); gc()
message(sprintf("CBT analytic sample: %d students across %d CNTs", nrow(cbt), uniqueN(cbt$CNT)))

# ==============================================================================
# 1. Country-level AI summary (all 84 CBT CNTs, using W_FSTUWT + W_FSTURWT1..80)
# ==============================================================================
message("\n=== 1. Computing country_ai_summary.csv (84 CBT CNTs, Fay-BRR) ===")
cnts <- sort(unique(cbt$CNT))
cnt_rows <- vector("list", length(cnts))

for (i in seq_along(cnts)) {
  cc <- cnts[i]
  sub <- cbt[CNT == cc]
  w0 <- sub$W_FSTUWT
  W_rep <- as.matrix(sub[, ..rep_cols])

  any_wk   <- brr_mean_vec(sub$ai_any_wk * 100, w0, W_rep)
  learn_wk <- brr_mean_vec(sub$ai_learn_wk * 100, w0, W_rep)
  draft_wk <- brr_mean_vec(sub$ai_draft_wk * 100, w0, W_rep)
  summ_wk  <- brr_mean_vec(sub$ai_summ_wk * 100, w0, W_rep)
  res_wk   <- brr_mean_vec(sub$ai_research_wk * 100, w0, W_rep)
  eval_oft <- brr_mean_vec(sub$ai_eval_often * 100, w0, W_rep)

  aug_dom  <- brr_mean_vec(sub$ai_is_aug_dom * 100, w0, W_rep)
  off_dom  <- brr_mean_vec(sub$ai_is_off_dom * 100, w0, W_rep)
  bal_hvy  <- brr_mean_vec(sub$ai_is_bal_hvy * 100, w0, W_rep)
  nonrare  <- brr_mean_vec(sub$ai_is_nonrare * 100, w0, W_rep)

  qual     <- brr_mean_vec(sub$ai_qual_idx, w0, W_rep)
  aiuse    <- brr_mean_vec(sub$AIUSESCH, w0, W_rep)

  # Q4 minus Q1 ESCS gaps within CNT
  gap_wk   <- brr_diff_vec(sub$ai_any_wk * 100, sub$escs_q_cnt, 4L, 1L, w0, W_rep)
  gap_qual <- brr_diff_vec(sub$ai_qual_idx, sub$escs_q_cnt, 4L, 1L, w0, W_rep)
  gap_aug  <- brr_diff_vec(sub$ai_is_aug_dom * 100, sub$escs_q_cnt, 4L, 1L, w0, W_rep)
  gap_off  <- brr_diff_vec(sub$ai_is_off_dom * 100, sub$escs_q_cnt, 4L, 1L, w0, W_rep)
  gap_eval <- brr_diff_vec(sub$ai_eval_often * 100, sub$escs_q_cnt, 4L, 1L, w0, W_rep)

  cnt_rows[[i]] <- data.table(
    CNT = cc,
    CNTRY_NAME = sub$CNTRY_NAME[1],
    OECD = sub$OECD[1],
    n_students = nrow(sub),
    n_valid_ai = qual$n,
    ai_any_wk_pct = round(any_wk$est, 2),
    ai_any_wk_se  = round(any_wk$se, 2),
    ai_learn_wk_pct = round(learn_wk$est, 2),
    ai_draft_wk_pct = round(draft_wk$est, 2),
    ai_summ_wk_pct  = round(summ_wk$est, 2),
    ai_research_wk_pct = round(res_wk$est, 2),
    ai_eval_often_pct  = round(eval_oft$est, 2),
    ai_eval_often_se   = round(eval_oft$se, 2),
    typ_nonrare_pct = round(nonrare$est, 2),
    typ_aug_dom_pct = round(aug_dom$est, 2),
    typ_aug_dom_se  = round(aug_dom$se, 2),
    typ_off_dom_pct = round(off_dom$est, 2),
    typ_off_dom_se  = round(off_dom$se, 2),
    typ_bal_hvy_pct = round(bal_hvy$est, 2),
    ai_qual_idx_mean = round(qual$est, 4),
    ai_qual_idx_se   = round(qual$se, 4),
    aiusesch_mean    = round(aiuse$est, 4),
    escs_q4_q1_any_wk_pp = round(gap_wk$diff, 2),
    escs_q4_q1_any_wk_se = round(gap_wk$se, 2),
    escs_q4_q1_qual_diff = round(gap_qual$diff, 4),
    escs_q4_q1_qual_se   = round(gap_qual$se, 4),
    escs_q4_q1_aug_pp    = round(gap_aug$diff, 2),
    escs_q4_q1_aug_se    = round(gap_aug$se, 2),
    escs_q4_q1_off_pp    = round(gap_off$diff, 2),
    escs_q4_q1_off_se    = round(gap_off$se, 2),
    escs_q4_q1_eval_pp   = round(gap_eval$diff, 2),
    escs_q4_q1_eval_se   = round(gap_eval$se, 2)
  )
}

cnt_summary <- rbindlist(cnt_rows)
fwrite(cnt_summary, file.path(out_dir, "country_ai_summary.csv"))
message("  Saved country_ai_summary.csv (", nrow(cnt_summary), " CNTs)")

# ==============================================================================
# 2. Subgroup equity baseline (Pooled SENWT + OECD vs Partner, exact Fay-BRR)
# ==============================================================================
message("\n=== 2. Computing subgroup_equity_baseline.csv (Senate-weighted Fay-BRR) ===")
# Scale replicate weights to senate weight scale: SENWT_r = W_FSTURWT_r * (SENWT / W_FSTUWT)
sen_scale <- cbt$SENWT / cbt$W_FSTUWT
W_sen_rep <- as.matrix(cbt[, ..rep_cols]) * sen_scale
w_sen0 <- cbt$SENWT

# Clean subgroup labels
cbt[, `:=`(
  grp_escs   = fifelse(!is.na(escs_q_cnt), paste0("Q", escs_q_cnt), NA_character_),
  grp_urban  = sch_urban,
  grp_school = fifelse(sch_public == 1L, "Public", fifelse(sch_public == 0L, "Private", NA_character_)),
  grp_immig  = fcase(IMMIG == 1L, "Native", IMMIG == 2L, "Second-gen", IMMIG == 3L, "First-gen", default = NA_character_),
  grp_gender = fifelse(MALE == 1L, "Male", fifelse(MALE == 0L, "Female/Other", NA_character_))
)]

strata_list <- list(
  list(name = "Pooled_84",  idx = rep(TRUE, nrow(cbt))),
  list(name = "OECD_38",    idx = cbt$OECD == 1L),
  list(name = "Partner_46", idx = cbt$OECD == 0L)
)

dim_list <- list(
  list(dim = "Overall",     col = NULL,         levels = "All"),
  list(dim = "ESCS",        col = "grp_escs",   levels = c("Q1", "Q2", "Q3", "Q4")),
  list(dim = "Urbanicity",  col = "grp_urban",  levels = c("Rural", "Town", "City")),
  list(dim = "SchoolType",  col = "grp_school", levels = c("Public", "Private")),
  list(dim = "Immigration", col = "grp_immig",  levels = c("Native", "Second-gen", "First-gen")),
  list(dim = "Gender",      col = "grp_gender", levels = c("Female/Other", "Male"))
)

sub_rows <- list()
k <- 0L
for (st in strata_list) {
  for (dm in dim_list) {
    for (lv in dm$levels) {
      if (is.null(dm$col)) {
        sel <- st$idx
      } else {
        sel <- st$idx & !is.na(cbt[[dm$col]]) & cbt[[dm$col]] == lv
      }
      if (sum(sel) < 50) next
      w0_s <- w_sen0[sel]
      Wr_s <- W_sen_rep[sel, , drop = FALSE]

      m_any  <- brr_mean_vec(cbt$ai_any_wk[sel] * 100, w0_s, Wr_s)
      m_lrn  <- brr_mean_vec(cbt$ai_learn_wk[sel] * 100, w0_s, Wr_s)
      m_drf  <- brr_mean_vec(cbt$ai_draft_wk[sel] * 100, w0_s, Wr_s)
      m_evl  <- brr_mean_vec(cbt$ai_eval_often[sel] * 100, w0_s, Wr_s)
      m_aug  <- brr_mean_vec(cbt$ai_is_aug_dom[sel] * 100, w0_s, Wr_s)
      m_off  <- brr_mean_vec(cbt$ai_is_off_dom[sel] * 100, w0_s, Wr_s)
      m_bal  <- brr_mean_vec(cbt$ai_is_bal_hvy[sel] * 100, w0_s, Wr_s)
      m_non  <- brr_mean_vec(cbt$ai_is_nonrare[sel] * 100, w0_s, Wr_s)
      m_qual <- brr_mean_vec(cbt$ai_qual_idx[sel], w0_s, Wr_s)
      m_wle  <- brr_mean_vec(cbt$AIUSESCH[sel], w0_s, Wr_s)

      k <- k + 1L
      sub_rows[[k]] <- data.table(
        stratum = st$name,
        dimension = dm$dim,
        subgroup = lv,
        n_cnt = uniqueN(cbt$CNT[sel & !is.na(cbt$ai_qual_idx)]),
        n_obs = m_qual$n,
        ai_any_wk_pct = round(m_any$est, 2),
        ai_any_wk_se  = round(m_any$se, 2),
        ai_learn_wk_pct = round(m_lrn$est, 2),
        ai_learn_wk_se  = round(m_lrn$se, 2),
        ai_draft_wk_pct = round(m_drf$est, 2),
        ai_draft_wk_se  = round(m_drf$se, 2),
        ai_eval_often_pct = round(m_evl$est, 2),
        ai_eval_often_se  = round(m_evl$se, 2),
        typ_nonrare_pct = round(m_non$est, 2),
        typ_aug_dom_pct = round(m_aug$est, 2),
        typ_aug_dom_se  = round(m_aug$se, 2),
        typ_off_dom_pct = round(m_off$est, 2),
        typ_off_dom_se  = round(m_off$se, 2),
        typ_bal_hvy_pct = round(m_bal$est, 2),
        ai_qual_idx_mean = round(m_qual$est, 4),
        ai_qual_idx_se   = round(m_qual$se, 4),
        aiusesch_mean    = round(m_wle$est, 4),
        aiusesch_se      = round(m_wle$se, 4)
      )
    }
  }
}

sub_summary <- rbindlist(sub_rows)
fwrite(sub_summary, file.path(out_dir, "subgroup_equity_baseline.csv"))
message("  Saved subgroup_equity_baseline.csv (", nrow(sub_summary), " rows)")

# ==============================================================================
# 3. Write concise diagnostic markdown report
# ==============================================================================
message("\n=== 3. Writing outputs/baseline/baseline_diagnostic.md ===")

ov_all <- sub_summary[stratum == "Pooled_84" & dimension == "Overall"]
ov_oecd <- sub_summary[stratum == "OECD_38" & dimension == "Overall"]
ov_part <- sub_summary[stratum == "Partner_46" & dimension == "Overall"]

q1_all <- sub_summary[stratum == "Pooled_84" & dimension == "ESCS" & subgroup == "Q1"]
q4_all <- sub_summary[stratum == "Pooled_84" & dimension == "ESCS" & subgroup == "Q4"]
q1_oecd <- sub_summary[stratum == "OECD_38" & dimension == "ESCS" & subgroup == "Q1"]
q4_oecd <- sub_summary[stratum == "OECD_38" & dimension == "ESCS" & subgroup == "Q4"]
q1_part <- sub_summary[stratum == "Partner_46" & dimension == "ESCS" & subgroup == "Q1"]
q4_part <- sub_summary[stratum == "Partner_46" & dimension == "ESCS" & subgroup == "Q4"]

rur_all <- sub_summary[stratum == "Pooled_84" & dimension == "Urbanicity" & subgroup == "Rural"]
cty_all <- sub_summary[stratum == "Pooled_84" & dimension == "Urbanicity" & subgroup == "City"]
pub_all <- sub_summary[stratum == "Pooled_84" & dimension == "SchoolType" & subgroup == "Public"]
prv_all <- sub_summary[stratum == "Pooled_84" & dimension == "SchoolType" & subgroup == "Private"]
fem_all <- sub_summary[stratum == "Pooled_84" & dimension == "Gender" & subgroup == "Female/Other"]
mal_all <- sub_summary[stratum == "Pooled_84" & dimension == "Gender" & subgroup == "Male"]

top5_wk <- cnt_summary[order(-ai_any_wk_pct)][1:5, .(CNT, CNTRY_NAME, ai_any_wk_pct, ai_qual_idx_mean)]
bot5_wk <- cnt_summary[order(ai_any_wk_pct)][1:5, .(CNT, CNTRY_NAME, ai_any_wk_pct, ai_qual_idx_mean)]
top5_qual <- cnt_summary[order(-ai_qual_idx_mean)][1:5, .(CNT, CNTRY_NAME, ai_qual_idx_mean, typ_aug_dom_pct, typ_off_dom_pct)]
bot5_qual <- cnt_summary[order(ai_qual_idx_mean)][1:5, .(CNT, CNTRY_NAME, ai_qual_idx_mean, typ_aug_dom_pct, typ_off_dom_pct)]

# Share of CNTs with positive ESCS Q4-Q1 gap
n_escs_cnt <- sum(!is.na(cnt_summary$escs_q4_q1_any_wk_pp))
n_pos_wk <- sum(cnt_summary$escs_q4_q1_any_wk_pp > 0, na.rm = TRUE)
n_pos_qual <- sum(cnt_summary$escs_q4_q1_qual_diff > 0, na.rm = TRUE)
n_pos_eval <- sum(cnt_summary$escs_q4_q1_eval_pp > 0, na.rm = TRUE)

md_lines <- c(
  "# PISA 2025 Student AI Equity: Exploratory Baseline Diagnostic",
  "",
  "Generated by `scripts/04_exploratory_baseline.R` using exact Fay-BRR variance estimation (`k = 0.5`, 80 replicate weights `W_FSTURWT1..80`, factor `1/20`). Country-level rows use `W_FSTUWT`; pooled and OECD/Partner rows use senate weights (`SENWT`) so each country contributes equally.",
  "",
  "- Full 84-country table: [country_ai_summary.csv](file://outputs/baseline/country_ai_summary.csv)",
  "- Subgroup equity table: [subgroup_equity_baseline.csv](file://outputs/baseline/subgroup_equity_baseline.csv)",
  "",
  "## 1. Pooled & OECD vs. Partner Headline Levels (84 CBT Systems)",
  "",
  sprintf("| Stratum | CNTs | Valid N | Weekly AI Any (%%) | Weekly Learn (%%) | Weekly Draft (%%) | AI Info Eval Often (%%) | Non/Rare (%%) | Aug-Dom (%%) | Off-Dom (%%) | Bal/Heavy (%%) | Quality Index (Mean +/- SE) |"),
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
  sprintf("| Pooled (All CBT) | %d | %s | %.2f (%.2f) | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.4f (%.4f) |",
          ov_all$n_cnt, format(ov_all$n_obs, big.mark=","), ov_all$ai_any_wk_pct, ov_all$ai_any_wk_se,
          ov_all$ai_learn_wk_pct, ov_all$ai_draft_wk_pct, ov_all$ai_eval_often_pct,
          ov_all$typ_nonrare_pct, ov_all$typ_aug_dom_pct, ov_all$typ_off_dom_pct, ov_all$typ_bal_hvy_pct,
          ov_all$ai_qual_idx_mean, ov_all$ai_qual_idx_se),
  sprintf("| OECD | %d | %s | %.2f (%.2f) | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.4f (%.4f) |",
          ov_oecd$n_cnt, format(ov_oecd$n_obs, big.mark=","), ov_oecd$ai_any_wk_pct, ov_oecd$ai_any_wk_se,
          ov_oecd$ai_learn_wk_pct, ov_oecd$ai_draft_wk_pct, ov_oecd$ai_eval_often_pct,
          ov_oecd$typ_nonrare_pct, ov_oecd$typ_aug_dom_pct, ov_oecd$typ_off_dom_pct, ov_oecd$typ_bal_hvy_pct,
          ov_oecd$ai_qual_idx_mean, ov_oecd$ai_qual_idx_se),
  sprintf("| Partner | %d | %s | %.2f (%.2f) | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.4f (%.4f) |",
          ov_part$n_cnt, format(ov_part$n_obs, big.mark=","), ov_part$ai_any_wk_pct, ov_part$ai_any_wk_se,
          ov_part$ai_learn_wk_pct, ov_part$ai_draft_wk_pct, ov_part$ai_eval_often_pct,
          ov_part$typ_nonrare_pct, ov_part$typ_aug_dom_pct, ov_part$typ_off_dom_pct, ov_part$typ_bal_hvy_pct,
          ov_part$ai_qual_idx_mean, ov_part$ai_qual_idx_se),
  "",
  "## 2. Headline Equity Gaps (Pooled Senate-Weighted, 84 CBT Systems)",
  "",
  sprintf("- **SES (ESCS Q4 minus Q1, Pooled)**: Weekly AI Any = **%+.2f pp** (Q4 %.2f%% vs Q1 %.2f%%); Augmentation-Dominant = **%+.2f pp** (Q4 %.2f%% vs Q1 %.2f%%); Offloading-Dominant = **%+.2f pp** (Q4 %.2f%% vs Q1 %.2f%%); AI Quality Index = **%+.4f** (Q4 %.4f vs Q1 %.4f); Critical AI Eval Often = **%+.2f pp** (Q4 %.2f%% vs Q1 %.2f%%).",
          q4_all$ai_any_wk_pct - q1_all$ai_any_wk_pct, q4_all$ai_any_wk_pct, q1_all$ai_any_wk_pct,
          q4_all$typ_aug_dom_pct - q1_all$typ_aug_dom_pct, q4_all$typ_aug_dom_pct, q1_all$typ_aug_dom_pct,
          q4_all$typ_off_dom_pct - q1_all$typ_off_dom_pct, q4_all$typ_off_dom_pct, q1_all$typ_off_dom_pct,
          q4_all$ai_qual_idx_mean - q1_all$ai_qual_idx_mean, q4_all$ai_qual_idx_mean, q1_all$ai_qual_idx_mean,
          q4_all$ai_eval_often_pct - q1_all$ai_eval_often_pct, q4_all$ai_eval_often_pct, q1_all$ai_eval_often_pct),
  sprintf("  - **OECD (38 CNTs)**: Q4-Q1 Weekly AI = %+.2f pp; Quality Index = %+.4f; Aug-Dom = %+.2f pp; Eval Often = %+.2f pp.",
          q4_oecd$ai_any_wk_pct - q1_oecd$ai_any_wk_pct, q4_oecd$ai_qual_idx_mean - q1_oecd$ai_qual_idx_mean,
          q4_oecd$typ_aug_dom_pct - q1_oecd$typ_aug_dom_pct, q4_oecd$ai_eval_often_pct - q1_oecd$ai_eval_often_pct),
  sprintf("  - **Partner (46 CNTs, 44 with ESCS)**: Q4-Q1 Weekly AI = %+.2f pp; Quality Index = %+.4f; Aug-Dom = %+.2f pp; Eval Often = %+.2f pp.",
          q4_part$ai_any_wk_pct - q1_part$ai_any_wk_pct, q4_part$ai_qual_idx_mean - q1_part$ai_qual_idx_mean,
          q4_part$typ_aug_dom_pct - q1_part$typ_aug_dom_pct, q4_part$ai_eval_often_pct - q1_part$ai_eval_often_pct),
  sprintf("  - **Cross-national consistency (%d CNTs with ESCS)**: Q4 > Q1 for Weekly AI in **%d/%d** systems, for Quality Index in **%d/%d** systems, and for Critical AI Eval in **%d/%d** systems.",
          n_escs_cnt, n_pos_wk, n_escs_cnt, n_pos_qual, n_escs_cnt, n_pos_eval, n_escs_cnt),
  sprintf("- **Urbanicity (City minus Rural)**: Weekly AI = **%+.2f pp** (City %.2f%% vs Rural %.2f%%); Quality Index = **%+.4f**; Eval Often = **%+.2f pp**.",
          cty_all$ai_any_wk_pct - rur_all$ai_any_wk_pct, cty_all$ai_any_wk_pct, rur_all$ai_any_wk_pct,
          cty_all$ai_qual_idx_mean - rur_all$ai_qual_idx_mean,
          cty_all$ai_eval_often_pct - rur_all$ai_eval_often_pct),
  sprintf("- **School Type (Private minus Public)**: Weekly AI = **%+.2f pp** (Private %.2f%% vs Public %.2f%%); Quality Index = **%+.4f**; Eval Often = **%+.2f pp**.",
          prv_all$ai_any_wk_pct - pub_all$ai_any_wk_pct, prv_all$ai_any_wk_pct, pub_all$ai_any_wk_pct,
          prv_all$ai_qual_idx_mean - pub_all$ai_qual_idx_mean,
          prv_all$ai_eval_often_pct - pub_all$ai_eval_often_pct),
  sprintf("- **Gender (Male minus Female/Other)**: Weekly AI = **%+.2f pp** (Male %.2f%% vs Female/Other %.2f%%); Quality Index = **%+.4f** (Male %.4f vs Female/Other %.4f); Eval Often = **%+.2f pp**.",
          mal_all$ai_any_wk_pct - fem_all$ai_any_wk_pct, mal_all$ai_any_wk_pct, fem_all$ai_any_wk_pct,
          mal_all$ai_qual_idx_mean - fem_all$ai_qual_idx_mean, mal_all$ai_qual_idx_mean, fem_all$ai_qual_idx_mean,
          mal_all$ai_eval_often_pct - fem_all$ai_eval_often_pct),
  "",
  "## 3. Cross-National Extremes (84 CBT Systems)",
  "",
  "- **Highest Weekly AI Use**: " , paste(sprintf("%s (%.1f%%)", top5_wk$CNT, top5_wk$ai_any_wk_pct), collapse = ", "),
  "- **Lowest Weekly AI Use**: ", paste(sprintf("%s (%.1f%%)", bot5_wk$CNT, bot5_wk$ai_any_wk_pct), collapse = ", "),
  "- **Highest Augmentation-minus-Offloading Quality Index**: ", paste(sprintf("%s (%+.3f)", top5_qual$CNT, top5_qual$ai_qual_idx_mean), collapse = ", "),
  "- **Lowest Augmentation-minus-Offloading Quality Index**: ", paste(sprintf("%s (%+.3f)", bot5_qual$CNT, bot5_qual$ai_qual_idx_mean), collapse = ", ")
)

# Fix bullet formatting for section 3
md_lines <- c(
  md_lines[1:(length(md_lines) - 8)],
  paste0("- **Highest Weekly AI Use**: ", paste(sprintf("%s (%.1f%%)", top5_wk$CNT, top5_wk$ai_any_wk_pct), collapse = ", ")),
  paste0("- **Lowest Weekly AI Use**: ", paste(sprintf("%s (%.1f%%)", bot5_wk$CNT, bot5_wk$ai_any_wk_pct), collapse = ", ")),
  paste0("- **Highest Augmentation-minus-Offloading Quality Index**: ", paste(sprintf("%s (%+.3f)", top5_qual$CNT, top5_qual$ai_qual_idx_mean), collapse = ", ")),
  paste0("- **Lowest Augmentation-minus-Offloading Quality Index**: ", paste(sprintf("%s (%+.3f)", bot5_qual$CNT, bot5_qual$ai_qual_idx_mean), collapse = ", "))
)

writeLines(md_lines, file.path(out_dir, "baseline_diagnostic.md"))
message("Done! Baseline diagnostic written to outputs/baseline/baseline_diagnostic.md")
