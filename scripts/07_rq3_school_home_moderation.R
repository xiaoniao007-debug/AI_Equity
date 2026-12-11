#!/usr/bin/env Rscript
# ==============================================================================
# scripts/07_rq3_school_home_moderation.R
# Phase 3 — RQ3: School AI Governance/PD & Home/Teacher AI Readiness Moderation
# Adjudicating Compensatory vs. Matthew/Complementary Equity Dynamics
#
# Outputs:
#   - outputs/rq3/rq3_school_governance_main.csv
#   - outputs/rq3/rq3_parent_home_subsample.csv
#   - outputs/rq3/rq3_teacher_subsample.csv
#   - outputs/rq3/rq3_summary.md
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

source("scripts/lib_pisa_stats.R")

dir.create("outputs/rq3", recursive = TRUE, showWarnings = FALSE)

cat("Loading data/processed/pisa2025_analytic.rds ...\n")
dt <- readRDS("data/processed/pisa2025_analytic.rds")
tch_sch <- readRDS("data/processed/pisa2025_tch_school.rds")

# Restrict to CBT AI systems (84 CNTs) where core AI outcomes exist
dt_cbt <- dt[!is.na(ai_qual_idx) | !is.na(ai_eval_often)]
cat(sprintf("CBT AI base: %d students across %d CNTs\n", nrow(dt_cbt), uniqueN(dt_cbt$CNT)))

# Helper: safely run pisa_pv_brr_fe and tag metadata columns
run_fe_model <- function(data, outcome, x_cols, fe_col, model_id, panel, sample_label, n_pv = 1L) {
  res <- pisa_pv_brr_fe(
    dt = data,
    pv_prefix = outcome,
    x_cols = x_cols,
    fe_col = fe_col,
    w_col = "SENWT",
    rep_prefix = "W_FSTURWT",
    n_pv = n_pv,
    n_rep = 80L,
    fay = 0.5
  )
  # Count exact CNTs and schools in complete-case estimation sample
  if (n_pv == 1L) {
    y_chk <- outcome
  } else {
    y_chk <- paste0("PV", seq_len(n_pv), outcome)
  }
  chk <- unique(c(y_chk, x_cols, fe_col, "SENWT"))
  sub_chk <- data[complete.cases(data[, ..chk]) & SENWT > 0]
  if (!is.null(fe_col)) {
    fe_n <- sub_chk[, .N, by = fe_col]
    sub_chk <- sub_chk[get(fe_col) %in% fe_n[N >= 2L][[fe_col]]]
  }
  res[, `:=`(
    panel = panel,
    model_id = model_id,
    sample = sample_label,
    outcome = outcome,
    fe_col = ifelse(is.null(fe_col), "NONE", fe_col),
    n_cnt = uniqueN(sub_chk$CNT),
    n_sch = uniqueN(sub_chk[!is.na(CNTSCHID), paste(CNT, CNTSCHID, sep = "_")])
  )]
  setcolorder(res, c("panel", "model_id", "sample", "outcome", "fe_col", "term",
                     "beta", "se", "se_samp", "se_imp", "t", "p",
                     "n_obs", "n_fe", "n_sch", "n_cnt", "r2_within"))
  res
}

# Create centered / interaction helper columns cleanly in dt_cbt
# Note: center ESCS around 0 (already ~0) and keep raw scales interpretable:
#   SC265Q13DA: 1..4 (1-unit = one category higher teacher AI PD; center at 2 for main-effect interpretability)
#   sch_dig_policy_idx: 0..1 proportion of 8 enabling digital governance practices (center at 0.5)
#   DIGPREP: WLE (~mean 0, sd 1)
dt_cbt[, `:=`(
  ai_pd_c = SC265Q13DA - 2.0,
  dig_pol_c = sch_dig_policy_idx - 0.5,
  sch_escs_c = sch_escs,
  # ESCS x Governance interactions
  escs_x_ai_pd = ESCS * (SC265Q13DA - 2.0),
  escs_x_ai_pd_high = ESCS * sch_ai_pd_high,
  escs_x_dig_pol = ESCS * (sch_dig_policy_idx - 0.5),
  escs_x_phone_ban = ESCS * sch_phone_ban,
  escs_x_cocreate = ESCS * SC190Q07JA,
  escs_x_resp_net = ESCS * SC190Q08JA,
  escs_x_digprep = ESCS * DIGPREP,
  # Rural x Governance interactions
  rural_x_ai_pd = sch_rural * (SC265Q13DA - 2.0),
  rural_x_dig_pol = sch_rural * (sch_dig_policy_idx - 0.5),
  rural_x_phone_ban = sch_rural * sch_phone_ban,
  rural_x_digprep = sch_rural * DIGPREP,
  # AI Quality x Governance interactions (for SCIE / CMPS achievement slopes)
  qual_x_ai_pd = ai_qual_idx * (SC265Q13DA - 2.0),
  qual_x_dig_pol = ai_qual_idx * (sch_dig_policy_idx - 0.5),
  qual_x_phone_ban = ai_qual_idx * sch_phone_ban,
  qual_x_digprep = ai_qual_idx * DIGPREP,
  # Composite school ID unique across countries (for within-school FE)
  sch_uid = ifelse(is.na(CNTSCHID), NA_character_, paste(CNT, CNTSCHID, sep = "_"))
)]

ctrl_base <- c("ESCS", "MALE", "immig_any", "LANG_OTHER", "sch_escs_c", "sch_rural", "sch_public", "sch_1to1_dev")

# ==============================================================================
# PART 1: MAIN STU + SCH GOVERNANCE & PD MODERATION (~77 CNTs)
# ==============================================================================
cat("\n=== Part 1: Main STU + SCH Governance & PD Moderation ===\n")
main_results <- list()

outcomes_ai <- c("ai_qual_idx", "ai_is_aug_dom", "ai_is_off_dom", "ai_eval_often")

for (y in outcomes_ai) {
  cat(sprintf("  Running Main Governance models for outcome: %s ...\n", y))

  # M1A: Joint main effects (AI PD + enabling policy index + phone ban + DIGPREP)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, y,
    c("ai_pd_c", "dig_pol_c", "sch_phone_ban", "DIGPREP", ctrl_base),
    fe_col = "CNT", model_id = "M1A_main_joint", panel = "A_Main_Effects",
    sample_label = "Full_STUSCH"
  )

  # M1B: Specific enabling governance items (SC190Q07JA co-created rules, SC190Q08JA responsible internet)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, y,
    c("ai_pd_c", "SC190Q07JA", "SC190Q08JA", "sch_phone_ban", "DIGPREP", ctrl_base),
    fe_col = "CNT", model_id = "M1B_specific_policies", panel = "A_Main_Effects",
    sample_label = "Full_STUSCH"
  )

  # M1C: Joint ESCS x Governance moderation (Compensatory vs Matthew test)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, y,
    c("ai_pd_c", "dig_pol_c", "sch_phone_ban", "DIGPREP",
      "escs_x_ai_pd", "escs_x_dig_pol", "escs_x_phone_ban", "escs_x_digprep",
      ctrl_base),
    fe_col = "CNT", model_id = "M1C_escs_x_gov_joint", panel = "B_ESCS_Moderation",
    sample_label = "Full_STUSCH"
  )

  # M1C_pd: Single-moderator ESCS x AI PD (check robustness to collinearity)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, y,
    c("ai_pd_c", "escs_x_ai_pd", "dig_pol_c", "sch_phone_ban", "DIGPREP", ctrl_base),
    fe_col = "CNT", model_id = "M1C_escs_x_aipd_only", panel = "B_ESCS_Moderation",
    sample_label = "Full_STUSCH"
  )

  # M1C_items: ESCS x Specific Policies (co-created rules & responsible internet)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, y,
    c("ai_pd_c", "SC190Q07JA", "SC190Q08JA", "sch_phone_ban", "DIGPREP",
      "escs_x_ai_pd", "escs_x_cocreate", "escs_x_resp_net", "escs_x_phone_ban",
      ctrl_base),
    fe_col = "CNT", model_id = "M1C_escs_x_specific", panel = "B_ESCS_Moderation",
    sample_label = "Full_STUSCH"
  )

  # M1D: Rural x Governance moderation
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, y,
    c("ai_pd_c", "dig_pol_c", "sch_phone_ban", "DIGPREP",
      "rural_x_ai_pd", "rural_x_dig_pol", "rural_x_phone_ban", "rural_x_digprep",
      ctrl_base),
    fe_col = "CNT", model_id = "M1D_rural_x_gov_joint", panel = "C_Rural_Moderation",
    sample_label = "Full_STUSCH"
  )
}

# M1E: OECD vs Partner split on key outcomes (ai_qual_idx, ai_eval_often)
for (y in c("ai_qual_idx", "ai_eval_often")) {
  for (oecd_val in c(1L, 0L)) {
    lbl <- ifelse(oecd_val == 1L, "OECD_only", "Partner_only")
    main_results[[length(main_results) + 1L]] <- run_fe_model(
      dt_cbt[OECD == oecd_val], y,
      c("ai_pd_c", "dig_pol_c", "sch_phone_ban", "DIGPREP",
        "escs_x_ai_pd", "escs_x_dig_pol", "escs_x_phone_ban", "escs_x_digprep",
        ctrl_base),
      fe_col = "CNT", model_id = "M1E_escs_x_gov_split", panel = "D_OECD_Partner_Split",
      sample_label = lbl
    )
  }
}

# Panel E: Moderation of ai_qual_idx -> SCIE / CMPS (10 PVs + 80 Fay-BRR)
cat("  Running 10-PV + 80-BRR moderation of ai_qual_idx -> SCIE and CMPS ...\n")
for (dom in c("SCIE", "CMPS")) {
  # Country FE (main effects + interactions)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, dom,
    c("ai_qual_idx", "ai_pd_c", "dig_pol_c", "sch_phone_ban", "DIGPREP",
      "qual_x_ai_pd", "qual_x_dig_pol", "qual_x_phone_ban", "qual_x_digprep",
      ctrl_base),
    fe_col = "CNT", model_id = "M1F_ach_slope_cnt_fe", panel = "E_Achievement_Slope_Moderation",
    sample_label = "Full_STUSCH", n_pv = 10L
  )

  # Within-School FE (school main effects absorbed; interactions cleanly identified within school!)
  main_results[[length(main_results) + 1L]] <- run_fe_model(
    dt_cbt, dom,
    c("ai_qual_idx", "qual_x_ai_pd", "qual_x_dig_pol", "qual_x_phone_ban", "qual_x_digprep",
      "ESCS", "MALE", "immig_any", "LANG_OTHER"),
    fe_col = "sch_uid", model_id = "M1G_ach_slope_sch_fe", panel = "E_Achievement_Slope_Moderation",
    sample_label = "Full_STUSCH_WithinSch", n_pv = 10L
  )
}

res_main_dt <- rbindlist(main_results, use.names = TRUE, fill = TRUE)
fwrite(res_main_dt, "outputs/rq3/rq3_school_governance_main.csv")
cat(sprintf("Saved outputs/rq3/rq3_school_governance_main.csv (%d rows)\n", nrow(res_main_dt)))

# ==============================================================================
# PART 2: PARENT QUESTIONNAIRE MECHANISM SUBSAMPLE (18 CNTs, PA205Q13DA)
# ==============================================================================
cat("\n=== Part 2: Parent Questionnaire Subsample (PA205Q13DA) ===\n")
dt_pq <- dt_cbt[!is.na(PA205Q13DA_raw)]
cat(sprintf("PQ subsample: %d students across %d CNTs\n", nrow(dt_pq), uniqueN(dt_pq$CNT)))

dt_pq[, `:=`(
  pa_ab_c = pa_ai_ability - 2.5,
  pa_ai_high = as.integer(PA205Q13DA_raw == 4L),
  pa_ai_mod = as.integer(PA205Q13DA_raw == 3L),
  # Interactions (ordinal pa_ai_ability excluding code 5)
  pa_x_aipd = (pa_ai_ability - 2.5) * ai_pd_c,
  escs_x_pa = ESCS * (pa_ai_ability - 2.5),
  # Interactions (full PQ sample including pa_ai_dk == 1)
  dk_x_aipd = pa_ai_dk * ai_pd_c,
  high_x_aipd = as.integer(PA205Q13DA_raw == 4L) * ai_pd_c,
  escs_x_pa_high = ESCS * as.integer(PA205Q13DA_raw == 4L),
  escs_x_pa_dk = ESCS * pa_ai_dk,
  escs_high_grp = as.integer(escs_q_cnt >= 3L) # Q3-Q4 vs Q1-Q2 within country
)]

pq_ctrl <- c("ESCS", "MALE", "immig_any", "LANG_OTHER", "sch_escs_c", "sch_rural", "sch_public")
pq_results <- list()

for (y in c("ai_qual_idx", "ai_eval_often")) {
  # M2A: Home AI literacy (ordinal 1-4) + School AI PD (joint main effects)
  pq_results[[length(pq_results) + 1L]] <- run_fe_model(
    dt_pq, y,
    c("pa_ab_c", "ai_pd_c", "dig_pol_c", pq_ctrl),
    fe_col = "CNT", model_id = "M2A_pq_ordinal_joint", panel = "A_PQ_Joint_Ordinal",
    sample_label = "PQ_Ordinal_16CNT"
  )

  # M2B: Home x School interaction (Compensatory < 0 vs Complementary/Matthew > 0)
  pq_results[[length(pq_results) + 1L]] <- run_fe_model(
    dt_pq, y,
    c("pa_ab_c", "ai_pd_c", "pa_x_aipd", "dig_pol_c", pq_ctrl),
    fe_col = "CNT", model_id = "M2B_pq_x_school_int", panel = "B_PQ_x_School",
    sample_label = "PQ_Ordinal_16CNT"
  )

  # M2C: Full PQ sample including unfamiliar parents (pa_ai_dk) + pa_ai_high/mod x School AI PD
  pq_results[[length(pq_results) + 1L]] <- run_fe_model(
    dt_pq, y,
    c("pa_ai_high", "pa_ai_mod", "pa_ai_dk", "ai_pd_c", "high_x_aipd", "dk_x_aipd", "dig_pol_c", pq_ctrl),
    fe_col = "CNT", model_id = "M2C_pq_cat_dk_x_school", panel = "C_PQ_Categorical_Incl_DK",
    sample_label = "PQ_AllInclDK_16CNT"
  )

  # M2D: Head-to-head ESCS x Home AI literacy vs ESCS x School AI PD
  pq_results[[length(pq_results) + 1L]] <- run_fe_model(
    dt_pq, y,
    c("pa_ab_c", "ai_pd_c", "escs_x_pa", "escs_x_ai_pd", "dig_pol_c", pq_ctrl),
    fe_col = "CNT", model_id = "M2D_escs_x_home_vs_school", panel = "D_Home_vs_School_ESCS_Slope",
    sample_label = "PQ_Ordinal_16CNT"
  )

  # M2E: Stratified by Low-ESCS (Q1-Q2) vs High-ESCS (Q3-Q4)
  for (g in c(0L, 1L)) {
    glbl <- ifelse(g == 0L, "PQ_LowESCS_Q1Q2", "PQ_HighESCS_Q3Q4")
    pq_results[[length(pq_results) + 1L]] <- run_fe_model(
      dt_pq[escs_high_grp == g], y,
      c("pa_ab_c", "ai_pd_c", "pa_x_aipd", "dig_pol_c", pq_ctrl),
      fe_col = "CNT", model_id = "M2E_escs_strat_home_x_school", panel = "E_ESCS_Stratified",
      sample_label = glbl
    )
  }
}

res_pq_dt <- rbindlist(pq_results, use.names = TRUE, fill = TRUE)
fwrite(res_pq_dt, "outputs/rq3/rq3_parent_home_subsample.csv")
cat(sprintf("Saved outputs/rq3/rq3_parent_home_subsample.csv (%d rows)\n", nrow(res_pq_dt)))

# ==============================================================================
# PART 3: TEACHER QUESTIONNAIRE MECHANISM SUBSAMPLE (15-17 CNTs)
# ==============================================================================
cat("\n=== Part 3: Teacher Questionnaire Subsample (pisa2025_tch_school.rds) ===\n")

# 3A: School-level alignment check between Principal SC265Q13DA and Teacher-reported AI readiness
sch_prin <- unique(dt[!is.na(CNTSCHID), .(CNT, CNTSCHID, SC265Q13DA, sch_ai_pd_high, sch_dig_policy_idx, DIGPREP, sch_escs)])
sch_align <- merge(tch_sch, sch_prin, by = c("CNT", "CNTSCHID"), all.x = FALSE)
cat(sprintf("School-level TCH-SCH alignment table: %d schools across %d CNTs (%d schools w/ tch_n >= 3)\n",
            nrow(sch_align), uniqueN(sch_align$CNT), nrow(sch_align[tch_n >= 3L])))

align_rows <- list()
for (min_n in c(1L, 3L)) {
  sa <- sch_align[tch_n >= min_n]
  lbl <- ifelse(min_n == 1L, "All_TCH_Schools", "TCH_n_ge_3")
  for (tv in c("tch_ai_pd_pct", "tch_ai_init_pct", "tch_ai_use_mean", "tch_ai_need_mean")) {
    ok <- !is.na(sa[[tv]]) & !is.na(sa$SC265Q13DA)
    ct <- stats::cor.test(sa[[tv]][ok], sa$SC265Q13DA[ok])
    # Also within-country correlation (demeaned by CNT)
    sa_ok <- sa[ok]
    x_dm <- sa_ok[[tv]] - ave(sa_ok[[tv]], sa_ok$CNT)
    y_dm <- sa_ok$SC265Q13DA - ave(sa_ok$SC265Q13DA, sa_ok$CNT)
    ct_wi <- stats::cor.test(x_dm, y_dm)
    align_rows[[length(align_rows) + 1L]] <- data.table(
      panel = "A_Principal_Teacher_Alignment",
      model_id = paste0("Align_", tv),
      sample = lbl,
      outcome = "SC265Q13DA",
      fe_col = "RAW_and_CNT_demeaned",
      term = tv,
      beta = as.numeric(ct$estimate),         # raw Pearson r
      se = NA_real_,
      se_samp = as.numeric(ct_wi$estimate),   # within-CNT Pearson r stored cleanly
      se_imp = as.numeric(ct_wi$p.value),     # within-CNT p-value
      t = as.numeric(ct$statistic),
      p = as.numeric(ct$p.value),
      n_obs = sum(ok),
      n_fe = uniqueN(sa_ok$CNT),
      n_sch = sum(ok),
      n_cnt = uniqueN(sa_ok$CNT),
      r2_within = as.numeric(ct_wi$estimate)^2
    )
  }
}

# 3B: Student-level TCH models (15-17 CNTs, Country FE + SENWT + 80 Fay-BRR)
dt_tch <- dt_cbt[!is.na(tch_n)]
cat(sprintf("Student TCH subsample: %d students across %d CNTs\n", nrow(dt_tch), uniqueN(dt_tch$CNT)))

dt_tch[, `:=`(
  tch_pd_10pp = (tch_ai_pd_pct - 40) / 10,     # per 10 percentage points of teachers with AI PD
  tch_use_c = tch_ai_use_mean - 2.5,           # 1..5 scale
  tch_need_c = tch_ai_need_mean - 2.5,         # 1..4 scale
  escs_x_tch_pd = ESCS * ((tch_ai_pd_pct - 40) / 10),
  escs_x_tch_use = ESCS * (tch_ai_use_mean - 2.5),
  escs_x_tch_need = ESCS * (tch_ai_need_mean - 2.5)
)]

tch_ctrl <- c("ESCS", "MALE", "immig_any", "LANG_OTHER", "sch_escs_c", "sch_rural", "sch_public")
tch_results <- align_rows

for (y in c("ai_qual_idx", "ai_is_aug_dom", "ai_is_off_dom", "ai_eval_often")) {
  # M3A: Teacher AI use + PD need (17 CNTs)
  tch_results[[length(tch_results) + 1L]] <- run_fe_model(
    dt_tch, y,
    c("tch_use_c", "tch_need_c", "escs_x_tch_use", "escs_x_tch_need", tch_ctrl),
    fe_col = "CNT", model_id = "M3A_tch_use_need_17CNT", panel = "B_TCH_Student_Models",
    sample_label = "TCH_17CNT"
  )

  # M3B: Teacher AI PD + Use + Need + Principal SC265Q13DA (15 CNTs)
  tch_results[[length(tch_results) + 1L]] <- run_fe_model(
    dt_tch, y,
    c("tch_pd_10pp", "tch_use_c", "tch_need_c", "ai_pd_c",
      "escs_x_tch_pd", "escs_x_tch_use", "escs_x_ai_pd", tch_ctrl),
    fe_col = "CNT", model_id = "M3B_tch_pd_joint_15CNT", panel = "B_TCH_Student_Models",
    sample_label = "TCH_15CNT"
  )
}

# Sensitivity on schools with >= 3 responding teachers for primary outcomes
for (y in c("ai_qual_idx", "ai_eval_often")) {
  tch_results[[length(tch_results) + 1L]] <- run_fe_model(
    dt_tch[tch_n >= 3L], y,
    c("tch_pd_10pp", "tch_use_c", "tch_need_c", "ai_pd_c",
      "escs_x_tch_pd", "escs_x_tch_use", "escs_x_ai_pd", tch_ctrl),
    fe_col = "CNT", model_id = "M3C_tch_n_ge_3_sens", panel = "C_TCH_Sensitivity_n_ge_3",
    sample_label = "TCH_n_ge_3"
  )
}

res_tch_dt <- rbindlist(tch_results, use.names = TRUE, fill = TRUE)
fwrite(res_tch_dt, "outputs/rq3/rq3_teacher_subsample.csv")
cat(sprintf("Saved outputs/rq3/rq3_teacher_subsample.csv (%d rows)\n", nrow(res_tch_dt)))

# ==============================================================================
# WRITE CONCISE QUANTITATIVE SUMMARY: outputs/rq3/rq3_summary.md
# ==============================================================================
fmt_row <- function(dt_in, p_val, m_val, o_val, t_val, s_val = NULL) {
  sub <- dt_in[panel == p_val & model_id == m_val & outcome == o_val & term == t_val]
  if (!is.null(s_val)) sub <- sub[sample == s_val]
  if (nrow(sub) == 0L) return("NA")
  r <- sub[1L]
  sig <- ifelse(r$p < 0.001, "***", ifelse(r$p < 0.01, "**", ifelse(r$p < 0.05, "*", "")))
  sprintf("%+.4f (SE %.4f, p=%.4f%s; N=%s, %d CNTs)",
          r$beta, r$se, r$p, sig, format(r$n_obs, big.mark = ","), r$n_cnt)
}

md <- c(
  "# RQ3 Summary: School AI Governance/PD & Home/Teacher Moderation",
  "",
  "Generated by `scripts/07_rq3_school_home_moderation.R` using senate-weighted (`SENWT`) + 80 Fay-BRR (`k=0.5`) Country-FE (and Within-School FE for 10-PV achievement slopes) models.",
  "",
  "## 1. Main STU+SCH Sample (Governance, AI PD & ESCS Moderation)",
  "",
  "### Main Effects on Student AI Quality & Critical Evaluation (`M1A_main_joint`, Country FE):",
  sprintf("- `SC265Q13DA` (School Teacher AI PD, per 1-step 1–4) -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_qual_idx", "ai_pd_c")),
  sprintf("- `SC265Q13DA` -> `ai_eval_often`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_eval_often", "ai_pd_c")),
  sprintf("- `sch_dig_policy_idx` (0–1 enabling digital governance) -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_qual_idx", "dig_pol_c")),
  sprintf("- `sch_dig_policy_idx` -> `ai_eval_often`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_eval_often", "dig_pol_c")),
  sprintf("- `sch_phone_ban` (Cell phone ban, 0/1) -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_qual_idx", "sch_phone_ban")),
  sprintf("- `sch_phone_ban` -> `ai_is_off_dom`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_is_off_dom", "sch_phone_ban")),
  sprintf("- `DIGPREP` (School digital preparedness WLE) -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "A_Main_Effects", "M1A_main_joint", "ai_qual_idx", "DIGPREP")),
  "",
  "### Cross-Level ESCS Interactions (`M1C_escs_x_gov_joint`, Negative = Compensatory, Positive = Matthew):",
  sprintf("- `ESCS x SC265Q13DA` -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_qual_idx", "escs_x_ai_pd")),
  sprintf("- `ESCS x SC265Q13DA` -> `ai_is_aug_dom`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_is_aug_dom", "escs_x_ai_pd")),
  sprintf("- `ESCS x SC265Q13DA` -> `ai_is_off_dom`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_is_off_dom", "escs_x_ai_pd")),
  sprintf("- `ESCS x SC265Q13DA` -> `ai_eval_often`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_eval_often", "escs_x_ai_pd")),
  sprintf("- `ESCS x sch_dig_policy_idx` -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_qual_idx", "escs_x_dig_pol")),
  sprintf("- `ESCS x sch_phone_ban` -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_qual_idx", "escs_x_phone_ban")),
  sprintf("- `ESCS x DIGPREP` -> `ai_qual_idx`: %s",
          fmt_row(res_main_dt, "B_ESCS_Moderation", "M1C_escs_x_gov_joint", "ai_qual_idx", "escs_x_digprep")),
  "",
  "### Achievement Slope Moderation (10 PVs + 80 Fay-BRR, Within-School FE `M1G_ach_slope_sch_fe`):",
  sprintf("- `ai_qual_idx` main -> `SCIE`: %s",
          fmt_row(res_main_dt, "E_Achievement_Slope_Moderation", "M1G_ach_slope_sch_fe", "SCIE", "ai_qual_idx")),
  sprintf("- `ai_qual_idx x SC265Q13DA` -> `SCIE`: %s",
          fmt_row(res_main_dt, "E_Achievement_Slope_Moderation", "M1G_ach_slope_sch_fe", "SCIE", "qual_x_ai_pd")),
  sprintf("- `ai_qual_idx x sch_dig_policy_idx` -> `SCIE`: %s",
          fmt_row(res_main_dt, "E_Achievement_Slope_Moderation", "M1G_ach_slope_sch_fe", "SCIE", "qual_x_dig_pol")),
  sprintf("- `ai_qual_idx` main -> `CMPS` (LDW): %s",
          fmt_row(res_main_dt, "E_Achievement_Slope_Moderation", "M1G_ach_slope_sch_fe", "CMPS", "ai_qual_idx")),
  sprintf("- `ai_qual_idx x SC265Q13DA` -> `CMPS` (LDW): %s",
          fmt_row(res_main_dt, "E_Achievement_Slope_Moderation", "M1G_ach_slope_sch_fe", "CMPS", "qual_x_ai_pd")),
  sprintf("- `ai_qual_idx x sch_dig_policy_idx` -> `CMPS` (LDW): %s",
          fmt_row(res_main_dt, "E_Achievement_Slope_Moderation", "M1G_ach_slope_sch_fe", "CMPS", "qual_x_dig_pol")),
  "",
  "## 2. Parent Questionnaire Subsample (Home AI Literacy vs. School AI PD)",
  "",
  sprintf("- `pa_ai_ability` (1–4) -> `ai_qual_idx` (`M2A`): %s",
          fmt_row(res_pq_dt, "A_PQ_Joint_Ordinal", "M2A_pq_ordinal_joint", "ai_qual_idx", "pa_ab_c")),
  sprintf("- `pa_ai_ability` (1–4) -> `ai_eval_often` (`M2A`): %s",
          fmt_row(res_pq_dt, "A_PQ_Joint_Ordinal", "M2A_pq_ordinal_joint", "ai_eval_often", "pa_ab_c")),
  sprintf("- `pa_ai_ability x SC265Q13DA` -> `ai_qual_idx` (`M2B`): %s",
          fmt_row(res_pq_dt, "B_PQ_x_School", "M2B_pq_x_school_int", "ai_qual_idx", "pa_x_aipd")),
  sprintf("- `pa_ai_ability x SC265Q13DA` -> `ai_eval_often` (`M2B`): %s",
          fmt_row(res_pq_dt, "B_PQ_x_School", "M2B_pq_x_school_int", "ai_eval_often", "pa_x_aipd")),
  sprintf("- `pa_ai_dk` (Parent doesn't know what AI eval is) -> `ai_qual_idx` (`M2C`): %s",
          fmt_row(res_pq_dt, "C_PQ_Categorical_Incl_DK", "M2C_pq_cat_dk_x_school", "ai_qual_idx", "pa_ai_dk")),
  sprintf("- `ESCS x pa_ai_ability` -> `ai_qual_idx` (`M2D`): %s",
          fmt_row(res_pq_dt, "D_Home_vs_School_ESCS_Slope", "M2D_escs_x_home_vs_school", "ai_qual_idx", "escs_x_pa")),
  sprintf("- `ESCS x SC265Q13DA` -> `ai_qual_idx` (`M2D`): %s",
          fmt_row(res_pq_dt, "D_Home_vs_School_ESCS_Slope", "M2D_escs_x_home_vs_school", "ai_qual_idx", "escs_x_ai_pd")),
  "",
  "## 3. Teacher Questionnaire Subsample (Principal-Teacher Alignment & Student Moderation)",
  ""
)

# Append alignment stats
for (tv in c("tch_ai_pd_pct", "tch_ai_init_pct", "tch_ai_use_mean", "tch_ai_need_mean")) {
  rr <- res_tch_dt[panel == "A_Principal_Teacher_Alignment" & sample == "All_TCH_Schools" & term == tv]
  if (nrow(rr) > 0L) {
    md <- c(md, sprintf("- Alignment `SC265Q13DA` vs `%s`: raw r = %.3f (p=%.4f), within-CNT r = %.3f (p=%.4f; %d schools, %d CNTs)",
                        tv, rr$beta, rr$p, rr$se_samp, rr$se_imp, rr$n_sch, rr$n_cnt))
  }
}

md <- c(md, "",
  sprintf("- `tch_ai_pd_pct` (per 10pp) -> `ai_qual_idx` (`M3B`): %s",
          fmt_row(res_tch_dt, "B_TCH_Student_Models", "M3B_tch_pd_joint_15CNT", "ai_qual_idx", "tch_pd_10pp")),
  sprintf("- `tch_ai_use_mean` (1–5) -> `ai_qual_idx` (`M3A`): %s",
          fmt_row(res_tch_dt, "B_TCH_Student_Models", "M3A_tch_use_need_17CNT", "ai_qual_idx", "tch_use_c")),
  sprintf("- `tch_ai_use_mean` -> `ai_eval_often` (`M3A`): %s",
          fmt_row(res_tch_dt, "B_TCH_Student_Models", "M3A_tch_use_need_17CNT", "ai_eval_often", "tch_use_c")),
  sprintf("- `ESCS x tch_ai_pd_10pp` -> `ai_qual_idx` (`M3B`): %s",
          fmt_row(res_tch_dt, "B_TCH_Student_Models", "M3B_tch_pd_joint_15CNT", "ai_qual_idx", "escs_x_tch_pd")),
  sprintf("- `ESCS x tch_ai_use_mean` -> `ai_qual_idx` (`M3A`): %s",
          fmt_row(res_tch_dt, "B_TCH_Student_Models", "M3A_tch_use_need_17CNT", "ai_qual_idx", "escs_x_tch_use")),
  ""
)

writeLines(md, "outputs/rq3/rq3_summary.md")
cat("Saved outputs/rq3/rq3_summary.md\nRQ3 COMPLETE.\n")
