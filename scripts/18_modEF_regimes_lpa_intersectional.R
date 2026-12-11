#!/usr/bin/env Rscript
# ==============================================================================
# scripts/18_modEF_regimes_lpa_intersectional.R
# Deep-Dive Modules E & F:
#   - Module E: 4 School Governance Regimes & Device Provisioning (SC262Q01-Q06DA)
#   - Module F: Data-Driven Clustering (k=4, 5 K-means, ARI, 10-PV FE replication)
#               & 16-Cell Intersectional Risk Map
#
# Outputs:
#   - outputs/deep_dive/modEF/modE_governance_regimes.csv
#   - outputs/deep_dive/modEF/modE_device_models.csv
#   - outputs/deep_dive/modEF/modF_lpa_clusters.csv
#   - outputs/deep_dive/modEF/modF_intersectional_16cells.csv
#   - outputs/deep_dive/modEF/modEF_summary.md
#   - outputs/figures/fig9_modEF_regimes_intersectional.pdf & .png
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

source("scripts/lib_pisa_stats.R")

dir.create("outputs/deep_dive/modEF", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

cat("Loading pisa2025_analytic.rds and SC262Q01-Q06DA from CY09_MS_SCH_PUF.sav ...\n")
dt <- readRDS("data/processed/pisa2025_analytic.rds")

keep_cols <- unique(c(
  "CNT", "CNTSCHID", "ESCS", "escs_q_cnt", "MALE", "immig_any", "LANG_OTHER",
  "ST438Q01DA", "ST438Q02DA", "ST438Q03DA", "ST438Q04DA", "ST436Q16DA", "AIUSESCH",
  "ai_qual_idx", "ai_eval_often", "ai_is_off_dom", "ai_is_aug_dom", "ai_is_bal_hvy", "ai_typology",
  "SC265Q13DA", "sch_ai_pd_high", "sch_dig_policy_idx", "sch_phone_ban",
  "sch_escs", "sch_rural", "sch_public", "DIGPREP",
  "W_FSTUWT", "SENWT", paste0("W_FSTURWT", 1:80),
  paste0("PV", 1:10, "SCIE"), paste0("PV", 1:10, "CMPS")
))
dt_cbt <- dt[!is.na(ai_qual_idx) | !is.na(ai_eval_often), ..keep_cols]
rm(dt); invisible(gc())

sch_dev <- as.data.table(read_sav(
  "data/interim/CY09_MS_SCH_PUF.sav",
  col_select = c("CNT", "CNTSCHID", "SC262Q01DA", "SC262Q02DA", "SC262Q03DA", "SC262Q04DA", "SC262Q05DA", "SC262Q06DA")
))
sch_dev[, CNT := as.character(CNT)]
sch_dev[, CNTSCHID := as.numeric(CNTSCHID)]
for (nm in paste0("SC262Q0", 1:6, "DA")) {
  v <- as.numeric(sch_dev[[nm]])
  # Binary 1=Yes -> 1, 2=No -> 0, else NA
  sch_dev[, (nm) := fifelse(v == 1, 1L, fifelse(v == 2, 0L, NA_integer_))]
}
setnames(sch_dev,
         c("SC262Q01DA", "SC262Q02DA", "SC262Q03DA", "SC262Q04DA", "SC262Q05DA", "SC262Q06DA"),
         c("dev_1to1", "dev_shortage", "dev_extracurr", "dev_lab_only", "dev_take_home", "dev_byod"))

dt_cbt[, CNTSCHID_num := as.numeric(CNTSCHID)]
dt_cbt <- merge(dt_cbt, sch_dev, by.x = c("CNT", "CNTSCHID_num"), by.y = c("CNT", "CNTSCHID"), all.x = TRUE)
dt_cbt[, sch_uid := ifelse(is.na(CNTSCHID), NA_character_, paste(CNT, CNTSCHID, sep = "_"))]
rm(sch_dev); invisible(gc())

cat(sprintf("Merged CBT base: %d students across %d CNTs\n", nrow(dt_cbt), uniqueN(dt_cbt$CNT)))

# Helper: run pisa_pv_brr_fe with exact CNT/school counts (slices ONLY needed cols for speed!)
run_fe <- function(data, outcome, x_cols, fe_col, model_id, panel, n_pv = 1L) {
  y_chk <- if (n_pv == 1L) outcome else paste0("PV", seq_len(n_pv), outcome)
  need_cols <- unique(c(y_chk, x_cols, fe_col, "CNT", "sch_uid", "SENWT", "W_FSTUWT", paste0("W_FSTURWT", 1:80)))
  need_cols <- intersect(need_cols, names(data))
  sub_in <- data[, ..need_cols]
  res <- pisa_pv_brr_fe(
    dt = sub_in,
    pv_prefix = outcome,
    x_cols = x_cols,
    fe_col = fe_col,
    w_col = "SENWT",
    rep_prefix = "W_FSTURWT",
    n_pv = n_pv,
    n_rep = 80L,
    fay = 0.5
  )
  chk <- unique(c(y_chk, x_cols, fe_col, "SENWT"))
  sub_chk <- sub_in[complete.cases(sub_in[, ..chk]) & SENWT > 0]
  if (!is.null(fe_col)) {
    fe_n <- sub_chk[, .N, by = fe_col]
    sub_chk <- sub_chk[get(fe_col) %in% fe_n[N >= 2L][[fe_col]]]
  }
  res[, `:=`(
    panel = panel,
    model_id = model_id,
    outcome = outcome,
    fe_col = ifelse(is.null(fe_col), "NONE", fe_col),
    n_cnt = uniqueN(sub_chk$CNT),
    n_sch = uniqueN(sub_chk[!is.na(sch_uid), sch_uid])
  )]
  setcolorder(res, c("panel", "model_id", "outcome", "fe_col", "term",
                     "beta", "se", "se_samp", "se_imp", "t", "p",
                     "n_obs", "n_fe", "n_sch", "n_cnt", "r2_within"))
  res
}

resume_mode <- identical(Sys.getenv("MODEF_RESUME"), "1")

# ==============================================================================
# MODULE E1: 4 SCHOOL GOVERNANCE REGIMES (Country FE + SENWT + 80 Fay-BRR)
# ==============================================================================
if (resume_mode && file.exists("outputs/deep_dive/modEF/modE_governance_regimes.csv") &&
    file.exists("outputs/deep_dive/modEF/modE_device_models.csv") &&
    file.exists("outputs/deep_dive/modEF/modF_lpa_clusters.csv")) {
  cat("\n=== Resuming from saved E1, E2, F1 CSVs ===\n")
  modE_reg_dt <- fread("outputs/deep_dive/modEF/modE_governance_regimes.csv")
  modE_dev_dt <- fread("outputs/deep_dive/modEF/modE_device_models.csv")
  modF_cl_out <- fread("outputs/deep_dive/modEF/modF_lpa_clusters.csv")
  fe_cl_dt <- modF_cl_out[record_type == "within_sch_fe_10pv"]
  ari4 <- modF_cl_out[k == 4L & record_type == "centroid", ari_vs_rule[1]]
  ari5 <- modF_cl_out[k == 5L & record_type == "centroid", ari_vs_rule[1]]
  dev_terms <- c("dev_1to1", "dev_byod", "dev_take_home", "dev_lab_only", "dev_shortage")
  dev_int_terms <- c("escs_x_1to1", "escs_x_byod", "escs_x_takehome", "escs_x_labonly", "escs_x_shortage")
  dt_cl <- dt_cbt[complete.cases(dt_cbt[, .(ST438Q01DA, ST438Q02DA, ST438Q03DA, ST438Q04DA, ST436Q16DA, AIUSESCH)]) & !is.na(ai_typology)]
} else {
cat("\n=== Module E1: School Governance Regimes ===\n")
# Mutually exclusive exhaustive regimes (for schools with non-missing policy, phone ban, AI PD):
#   1. Laissez-faire      : enabling policy < 0.5, no phone ban, low AI PD (SC265Q13DA <= 2)
#   2. Prohibitionist     : phone ban == 1, enabling policy < 0.5, low AI PD
#   3. Policy-only        : enabling policy >= 0.5, low AI PD
#   4. Enabling+ActivePD  : high AI PD (SC265Q13DA >= 3) & enabling policy >= 0.5 (plus rare PD-only flag)
dt_cbt[, gov_regime := fcase(
  is.na(sch_dig_policy_idx) | is.na(sch_phone_ban) | is.na(sch_ai_pd_high), NA_character_,
  sch_ai_pd_high == 1L & sch_dig_policy_idx >= 0.5, "Enabling_ActivePD",
  sch_ai_pd_high == 1L & sch_dig_policy_idx < 0.5,  "AIPD_LowPol",
  sch_ai_pd_high == 0L & sch_dig_policy_idx >= 0.5, "Policy_Only",
  sch_ai_pd_high == 0L & sch_dig_policy_idx < 0.5 & sch_phone_ban == 1L, "Prohibitionist",
  sch_ai_pd_high == 0L & sch_dig_policy_idx < 0.5 & sch_phone_ban == 0L, "Laissez_Faire"
)]
cat("Governance regime distribution (unweighted students):\n")
print(dt_cbt[!is.na(gov_regime), .N, by = gov_regime][, pct := round(100 * N / sum(N), 2)][])

# Create dummy indicators (Ref = Laissez_Faire) + ESCS interactions
dt_cbt[, `:=`(
  reg_prohib   = as.integer(gov_regime == "Prohibitionist"),
  reg_polonly  = as.integer(gov_regime == "Policy_Only"),
  reg_enab_pd  = as.integer(gov_regime == "Enabling_ActivePD"),
  reg_pd_lowp  = as.integer(gov_regime == "AIPD_LowPol"),
  escs_x_prohib  = ESCS * as.integer(gov_regime == "Prohibitionist"),
  escs_x_polonly = ESCS * as.integer(gov_regime == "Policy_Only"),
  escs_x_enab_pd = ESCS * as.integer(gov_regime == "Enabling_ActivePD"),
  escs_x_pd_lowp = ESCS * as.integer(gov_regime == "AIPD_LowPol")
)]

ctrl_e <- c("ESCS", "MALE", "immig_any", "LANG_OTHER", "sch_escs", "sch_rural", "sch_public", "DIGPREP")
reg_terms <- c("reg_prohib", "reg_polonly", "reg_enab_pd", "reg_pd_lowp")
reg_int_terms <- c("escs_x_prohib", "escs_x_polonly", "escs_x_enab_pd", "escs_x_pd_lowp")

reg_res <- list()
for (y in c("ai_qual_idx", "ai_eval_often", "ai_is_off_dom", "ai_is_aug_dom")) {
  # Main regime differences vs Laissez-Faire
  reg_res[[length(reg_res) + 1L]] <- run_fe(
    dt_cbt[!is.na(gov_regime)], y,
    c(reg_terms, ctrl_e), fe_col = "CNT",
    model_id = "E1_Regimes_Main", panel = "A_Regime_Main"
  )
  # Regime x ESCS equity slopes
  reg_res[[length(reg_res) + 1L]] <- run_fe(
    dt_cbt[!is.na(gov_regime)], y,
    c(reg_terms, reg_int_terms, ctrl_e), fe_col = "CNT",
    model_id = "E1_Regimes_x_ESCS", panel = "B_Regime_x_ESCS"
  )
}
# Weighted descriptive means by regime
for (y in c("ai_qual_idx", "ai_eval_often", "ai_is_off_dom")) {
  dm <- pisa_brr_mean(dt_cbt[!is.na(gov_regime)], y, w_col = "SENWT", rep_prefix = "W_FSTURWT", by = "gov_regime")
  dm[, `:=`(panel = "C_Regime_Weighted_Means", model_id = "E1_Desc_Means", outcome = y, fe_col = "NONE",
            term = gov_regime, beta = mean, se_samp = se, se_imp = 0, t = mean / se, p = 2 * pnorm(-abs(mean / se)),
            n_fe = 0L, n_sch = NA_integer_, n_cnt = NA_integer_, r2_within = NA_real_)]
  reg_res[[length(reg_res) + 1L]] <- dm[, .(panel, model_id, outcome, fe_col, term, beta, se, se_samp, se_imp, t, p, n_obs, n_fe, n_sch, n_cnt, r2_within)]
}

modE_reg_dt <- rbindlist(reg_res, use.names = TRUE, fill = TRUE)
fwrite(modE_reg_dt, "outputs/deep_dive/modEF/modE_governance_regimes.csv")
cat(sprintf("Saved modE_governance_regimes.csv (%d rows)\n", nrow(modE_reg_dt)))

# ==============================================================================
# MODULE E2: DEVICE PROVISIONING MODELS (SC262Q01-Q06DA)
# ==============================================================================
cat("\n=== Module E2: Device Provisioning Models (SC262Q01-Q06DA) ===\n")
dt_cbt[, `:=`(
  escs_x_1to1     = ESCS * dev_1to1,
  escs_x_byod     = ESCS * dev_byod,
  escs_x_takehome = ESCS * dev_take_home,
  escs_x_labonly  = ESCS * dev_lab_only,
  escs_x_shortage = ESCS * dev_shortage
)]
dev_terms <- c("dev_1to1", "dev_byod", "dev_take_home", "dev_lab_only", "dev_shortage")
dev_int_terms <- c("escs_x_1to1", "escs_x_byod", "escs_x_takehome", "escs_x_labonly", "escs_x_shortage")
ctrl_dev <- c("ESCS", "MALE", "immig_any", "LANG_OTHER", "sch_escs", "sch_rural", "sch_public", "DIGPREP", "SC265Q13DA")

dev_res <- list()
for (y in c("ai_qual_idx", "ai_eval_often", "ai_is_off_dom", "ai_is_aug_dom")) {
  dev_res[[length(dev_res) + 1L]] <- run_fe(
    dt_cbt, y, c(dev_terms, ctrl_dev), fe_col = "CNT",
    model_id = "E2_Device_Main", panel = "A_Device_Main"
  )
  dev_res[[length(dev_res) + 1L]] <- run_fe(
    dt_cbt, y, c(dev_terms, dev_int_terms, ctrl_dev), fe_col = "CNT",
    model_id = "E2_Device_x_ESCS", panel = "B_Device_x_ESCS"
  )
}

modE_dev_dt <- rbindlist(dev_res, use.names = TRUE, fill = TRUE)
fwrite(modE_dev_dt, "outputs/deep_dive/modEF/modE_device_models.csv")
cat(sprintf("Saved modE_device_models.csv (%d rows)\n", nrow(modE_dev_dt)))

# ==============================================================================
# MODULE F1: DATA-DRIVEN CLUSTERING (K-MEANS k=4 & k=5, ARI, 10-PV FE REPLICATION)
# ==============================================================================
cat("\n=== Module F1: Data-Driven Clustering (k=4, k=5) & 10-PV FE Replication ===\n")
clust_vars <- c("ST438Q01DA", "ST438Q02DA", "ST438Q03DA", "ST438Q04DA", "ST436Q16DA", "AIUSESCH")
ok_cl <- complete.cases(dt_cbt[, ..clust_vars]) & !is.na(dt_cbt$ai_typology)
dt_cl <- dt_cbt[ok_cl]
cat(sprintf("Clustering complete-case sample: %d students across %d CNTs\n", nrow(dt_cl), uniqueN(dt_cl$CNT)))

Z_cl <- scale(as.matrix(dt_cl[, ..clust_vars]))

# Exact Adjusted Rand Index (Hubert & Arabie 1985)
calc_ari <- function(c1, c2) {
  tab <- table(c1, c2)
  n <- sum(tab)
  comb2 <- function(x) x * (x - 1) / 2
  sum_ij <- sum(comb2(tab))
  sum_i  <- sum(comb2(rowSums(tab)))
  sum_j  <- sum(comb2(colSums(tab)))
  exp_idx <- (sum_i * sum_j) / comb2(n)
  max_idx <- 0.5 * (sum_i + sum_j)
  (sum_ij - exp_idx) / (max_idx - exp_idx)
}

set.seed(202502)
km4 <- kmeans(Z_cl, centers = 4L, iter.max = 50L, nstart = 5L)
set.seed(202502)
km5 <- kmeans(Z_cl, centers = 5L, iter.max = 50L, nstart = 5L)

ari4 <- calc_ari(km4$cluster, dt_cl$ai_typology)
ari5 <- calc_ari(km5$cluster, dt_cl$ai_typology)
cat(sprintf("Adjusted Rand Index vs. rule-based 4-group typology: k=4 ARI = %.4f, k=5 ARI = %.4f\n", ari4, ari5))

dt_cl[, `:=`(cl4 = km4$cluster, cl5 = km5$cluster)]

# Compute centroid profiles on raw scales for k=4 and k=5
prof4 <- dt_cl[, .(
  n = .N,
  pct = round(100 * .N / nrow(dt_cl), 2),
  summ = mean(ST438Q01DA),
  research = mean(ST438Q02DA),
  draft = mean(ST438Q03DA),
  learn = mean(ST438Q04DA),
  eval = mean(ST436Q16DA),
  aiusesch = mean(AIUSESCH),
  qual_idx = mean(ai_qual_idx),
  pct_nonrare = round(100 * mean(ai_typology == "Non/Rare"), 1),
  pct_augdom  = round(100 * mean(ai_typology == "Augmentation-Dominant"), 1),
  pct_balhvy  = round(100 * mean(ai_typology == "Balanced/Heavy"), 1),
  pct_offdom  = round(100 * mean(ai_typology == "Offloading-Dominant"), 1)
), by = cl4][order(aiusesch)]

# Assign interpretable names to k=4 clusters based on centroid profile:
# Lowest AIUSESCH = DD_Non_Rare; Highest AIUSESCH = DD_Heavy_AllRound;
# Among middle two, higher qual_idx/learn = DD_Aug_Focused, lower qual_idx = DD_Offload_Prone (or Moderate_Mixed)
prof4[, cluster_label := c("DD4_Low_NonRare", "DD4_Mid_1", "DD4_Mid_2", "DD4_Heavy_Intensive")]
# Sort middle two by qual_idx (higher = Augmentation-Oriented, lower = Offloading/Draft-Prone)
mid_idx <- 2:3
if (prof4$qual_idx[2] >= prof4$qual_idx[3]) {
  prof4$cluster_label[2] <- "DD4_Aug_Oriented"
  prof4$cluster_label[3] <- "DD4_Offload_Prone"
} else {
  prof4$cluster_label[3] <- "DD4_Aug_Oriented"
  prof4$cluster_label[2] <- "DD4_Offload_Prone"
}
cat("\nk=4 Data-Driven Cluster Profiles:\n")
print(prof4)

prof5 <- dt_cl[, .(
  n = .N,
  pct = round(100 * .N / nrow(dt_cl), 2),
  summ = mean(ST438Q01DA),
  research = mean(ST438Q02DA),
  draft = mean(ST438Q03DA),
  learn = mean(ST438Q04DA),
  eval = mean(ST436Q16DA),
  aiusesch = mean(AIUSESCH),
  qual_idx = mean(ai_qual_idx),
  pct_nonrare = round(100 * mean(ai_typology == "Non/Rare"), 1),
  pct_augdom  = round(100 * mean(ai_typology == "Augmentation-Dominant"), 1),
  pct_balhvy  = round(100 * mean(ai_typology == "Balanced/Heavy"), 1),
  pct_offdom  = round(100 * mean(ai_typology == "Offloading-Dominant"), 1)
), by = cl5][order(aiusesch)]
prof5[, cluster_label := paste0("DD5_C", seq_len(.N))]
cat("\nk=5 Data-Driven Cluster Profiles:\n")
print(prof5)

# Map k=4 labels onto dt_cl and run Within-School FE 10-PV + 80-BRR on SCIE and CMPS
lbl_map4 <- setNames(prof4$cluster_label, prof4$cl4)
dt_cl[, dd4_lbl := lbl_map4[as.character(cl4)]]
dt_cl[, `:=`(
  dd4_aug    = as.integer(dd4_lbl == "DD4_Aug_Oriented"),
  dd4_off    = as.integer(dd4_lbl == "DD4_Offload_Prone"),
  dd4_heavy  = as.integer(dd4_lbl == "DD4_Heavy_Intensive")
)]

fe_cl_res <- list()
for (dom in c("SCIE", "CMPS")) {
  fe_cl_res[[length(fe_cl_res) + 1L]] <- run_fe(
    dt_cl, dom,
    c("dd4_aug", "dd4_off", "dd4_heavy", "ESCS", "MALE", "immig_any", "LANG_OTHER"),
    fe_col = "sch_uid", model_id = "F1_DD4_WithinSch_FE", panel = "B_DD4_10PV_FE", n_pv = 10L
  )
}
fe_cl_dt <- rbindlist(fe_cl_res)

# Combine cluster profiles + ARI + 10-PV FE replication into modF_lpa_clusters.csv
prof4[, `:=`(k = 4L, ari_vs_rule = ari4, record_type = "centroid")]
prof5[, `:=`(k = 5L, ari_vs_rule = ari5, record_type = "centroid")]
setnames(prof4, "cl4", "cluster_id")
setnames(prof5, "cl5", "cluster_id")
fe_cl_dt[, `:=`(k = 4L, ari_vs_rule = ari4, record_type = "within_sch_fe_10pv")]

modF_cl_out <- rbindlist(list(prof4, prof5, fe_cl_dt), use.names = TRUE, fill = TRUE)
fwrite(modF_cl_out, "outputs/deep_dive/modEF/modF_lpa_clusters.csv")
cat(sprintf("Saved modF_lpa_clusters.csv (%d rows)\n", nrow(modF_cl_out)))
} # end if (!resume_mode)

# ==============================================================================
# MODULE F2: 16-CELL INTERSECTIONAL RISK MAP
# (ESCS Low/High x Male/Female x Rural/Non-Rural x Native/Immigrant)
# ==============================================================================
cat("\n=== Module F2: 16-Cell Intersectional Risk Map ===\n")
dt_int <- dt_cbt[!is.na(escs_q_cnt) & !is.na(MALE) & !is.na(sch_rural) & !is.na(immig_any)]
dt_int[, `:=`(
  escs_grp  = ifelse(escs_q_cnt >= 3L, "HighESCS", "LowESCS"),
  sex_grp   = ifelse(MALE == 1L, "Male", "Female"),
  loc_grp   = ifelse(sch_rural == 1L, "Rural", "UrbanTown"),
  imm_grp   = ifelse(immig_any == 1L, "Immigrant", "Native")
)]
dt_int[, cell_id := paste(escs_grp, sex_grp, loc_grp, imm_grp, sep = "_")]

# 1. Weighted descriptive rates per cell (SENWT + 80 Fay-BRR)
m_off  <- pisa_brr_mean(dt_int, "ai_is_off_dom", w_col = "SENWT", rep_prefix = "W_FSTURWT", by = "cell_id")
m_aug  <- pisa_brr_mean(dt_int, "ai_is_aug_dom", w_col = "SENWT", rep_prefix = "W_FSTURWT", by = "cell_id")
m_eval <- pisa_brr_mean(dt_int, "ai_eval_often", w_col = "SENWT", rep_prefix = "W_FSTURWT", by = "cell_id")
m_qual <- pisa_brr_mean(dt_int, "ai_qual_idx",   w_col = "SENWT", rep_prefix = "W_FSTURWT", by = "cell_id")

cell_meta <- unique(dt_int[, .(cell_id, escs_grp, sex_grp, loc_grp, imm_grp)])
cell_tab <- Reduce(function(a, b) merge(a, b, by = "cell_id", all = TRUE), list(
  cell_meta,
  m_off[,  .(cell_id, n_obs, off_dom_pct = mean * 100, off_dom_se = se * 100)],
  m_aug[,  .(cell_id, aug_dom_pct = mean * 100, aug_dom_se = se * 100)],
  m_eval[, .(cell_id, eval_often_pct = mean * 100, eval_often_se = se * 100)],
  m_qual[, .(cell_id, qual_idx_mean = mean, qual_idx_se = se)]
))

# 2. Within-School FE 10-PV + 80-BRR cell-specific Offloading-Dominant penalty on SCIE & CMPS
# Note: sch_rural is constant within school (collinear with sch_uid FE), so drop 1 reference cell
# inside Rural and 1 reference cell inside UrbanTown (14 main effects + 16*3 typology interactions).
cells_sorted <- sort(unique(dt_int$cell_id))
dt_int_fe <- dt_int[!is.na(sch_uid) & !is.na(ai_is_off_dom) & !is.na(LANG_OTHER)]

ref_rural <- cells_sorted[grepl("_Rural_", cells_sorted)][1L]
ref_urban <- cells_sorted[grepl("_UrbanTown_", cells_sorted)][1L]

cell_main_cols <- character(0)
cell_off_cols  <- character(0)
cell_aug_cols  <- character(0)
cell_bal_cols  <- character(0)

for (i in seq_along(cells_sorted)) {
  cid <- cells_sorted[i]
  ind <- as.integer(dt_int_fe$cell_id == cid)
  if (!(cid %in% c(ref_rural, ref_urban))) {
    nm_m <- paste0("cm_", i)
    dt_int_fe[, (nm_m) := ind]
    cell_main_cols <- c(cell_main_cols, nm_m)
  }
  nm_o <- paste0("coff_", i)
  nm_a <- paste0("caug_", i)
  nm_b <- paste0("cbal_", i)
  dt_int_fe[, (nm_o) := ind * ai_is_off_dom]
  dt_int_fe[, (nm_a) := ind * ai_is_aug_dom]
  dt_int_fe[, (nm_b) := ind * ai_is_bal_hvy]
  cell_off_cols <- c(cell_off_cols, nm_o)
  cell_aug_cols <- c(cell_aug_cols, nm_a)
  cell_bal_cols <- c(cell_bal_cols, nm_b)
}

x_16 <- c(cell_main_cols, cell_off_cols, cell_aug_cols, cell_bal_cols, "LANG_OTHER")
need16 <- unique(c(x_16, "sch_uid", "SENWT", "W_FSTUWT", paste0("W_FSTURWT", 1:80),
                   paste0("PV", 1:10, "SCIE"), paste0("PV", 1:10, "CMPS")))
dt_int_fe_s <- dt_int_fe[, ..need16]
cat("Running 16-cell pooled Within-School FE 10-PV + 80-BRR for SCIE and CMPS ...\n")
fe16_scie <- pisa_pv_brr_fe(dt_int_fe_s, "SCIE", x_16, fe_col = "sch_uid", w_col = "SENWT", rep_prefix = "W_FSTURWT", n_pv = 10L, n_rep = 80L)
fe16_cmps <- pisa_pv_brr_fe(dt_int_fe_s, "CMPS", x_16, fe_col = "sch_uid", w_col = "SENWT", rep_prefix = "W_FSTURWT", n_pv = 10L, n_rep = 80L)

idx_map <- data.table(idx = seq_along(cells_sorted), cell_id = cells_sorted)
extract_16 <- function(fe_dt, prefix_out) {
  off_dt <- fe_dt[grepl("^coff_", term), .(idx = as.integer(sub("coff_", "", term)), off_b = beta, off_se = se, off_p = p)]
  aug_dt <- fe_dt[grepl("^caug_", term), .(idx = as.integer(sub("caug_", "", term)), aug_b = beta, aug_se = se, aug_p = p)]
  m <- merge(merge(idx_map, off_dt, by = "idx"), aug_dt, by = "idx")
  m[, idx := NULL]
  setnames(m, c("off_b", "off_se", "off_p", "aug_b", "aug_se", "aug_p"),
           paste0(prefix_out, "_", c("off_beta", "off_se", "off_p", "aug_beta", "aug_se", "aug_p")))
  m
}

cell_tab <- merge(cell_tab, extract_16(fe16_scie, "scie"), by = "cell_id")
cell_tab <- merge(cell_tab, extract_16(fe16_cmps, "cmps"), by = "cell_id")
cell_tab[, `:=`(
  scie_aug_minus_off = scie_aug_beta - scie_off_beta,
  cmps_aug_minus_off = cmps_aug_beta - cmps_off_beta
)]
setorder(cell_tab, eval_often_pct)
fwrite(cell_tab, "outputs/deep_dive/modEF/modF_intersectional_16cells.csv")
cat(sprintf("Saved modF_intersectional_16cells.csv (%d rows)\n", nrow(cell_tab)))
print(cell_tab[, .(cell_id, n_obs, off_dom_pct = round(off_dom_pct, 1), eval_often_pct = round(eval_often_pct, 1),
                   scie_off = round(scie_off_beta, 1), cmps_off = round(cmps_off_beta, 1))])

# ==============================================================================
# WRITE SUMMARY REPORT: outputs/deep_dive/modEF/modEF_summary.md
# ==============================================================================
fmt_r <- function(d, m, o, trm) {
  r <- d[model_id == m & outcome == o & term == trm]
  if (nrow(r) == 0L) return("NA")
  r <- r[1L]
  sig <- ifelse(r$p < 0.001, "***", ifelse(r$p < 0.01, "**", ifelse(r$p < 0.05, "*", "")))
  sprintf("%+.4f (SE %.4f, p=%.4f%s; N=%s, %d CNTs)", r$beta, r$se, r$p, sig, format(r$n_obs, big.mark = ","), r$n_cnt)
}

md <- c(
  "# Deep-Dive Modules E & F Summary",
  "",
  "## Module E1: 4 School Governance Regimes (Country FE + SENWT + 80 Fay-BRR, Ref = Laissez-Faire)",
  sprintf("- `Prohibitionist` (Phone ban only) -> `ai_eval_often`: %s", fmt_r(modE_reg_dt, "E1_Regimes_Main", "ai_eval_often", "reg_prohib")),
  sprintf("- `Policy_Only` (Enabling policy, low AI PD) -> `ai_eval_often`: %s", fmt_r(modE_reg_dt, "E1_Regimes_Main", "ai_eval_often", "reg_polonly")),
  sprintf("- `Enabling_ActivePD` (Enabling policy + high AI PD) -> `ai_eval_often`: %s", fmt_r(modE_reg_dt, "E1_Regimes_Main", "ai_eval_often", "reg_enab_pd")),
  sprintf("- `Prohibitionist` -> `ai_qual_idx`: %s", fmt_r(modE_reg_dt, "E1_Regimes_Main", "ai_qual_idx", "reg_prohib")),
  sprintf("- `Enabling_ActivePD` -> `ai_qual_idx`: %s", fmt_r(modE_reg_dt, "E1_Regimes_Main", "ai_qual_idx", "reg_enab_pd")),
  sprintf("- `ESCS x Enabling_ActivePD` -> `ai_eval_often`: %s", fmt_r(modE_reg_dt, "E1_Regimes_x_ESCS", "ai_eval_often", "escs_x_enab_pd")),
  sprintf("- `ESCS x Policy_Only` -> `ai_qual_idx`: %s", fmt_r(modE_reg_dt, "E1_Regimes_x_ESCS", "ai_qual_idx", "escs_x_polonly")),
  "",
  "## Module E2: Device Provisioning Models (`SC262Q01DA`–`Q06DA`, Country FE + SENWT + 80 Fay-BRR)",
  sprintf("- `dev_1to1` (1:1 school device) -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_Main", "ai_eval_often", "dev_1to1")),
  sprintf("- `dev_byod` (BYOD) -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_Main", "ai_eval_often", "dev_byod")),
  sprintf("- `dev_take_home` (Take-home school device) -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_Main", "ai_eval_often", "dev_take_home")),
  sprintf("- `dev_lab_only` (Lab-only restriction) -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_Main", "ai_eval_often", "dev_lab_only")),
  sprintf("- `dev_shortage` (Sharing shortage) -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_Main", "ai_eval_often", "dev_shortage")),
  sprintf("- `ESCS x dev_1to1` -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_x_ESCS", "ai_eval_often", "escs_x_1to1")),
  sprintf("- `ESCS x dev_byod` -> `ai_eval_often`: %s", fmt_r(modE_dev_dt, "E2_Device_x_ESCS", "ai_eval_often", "escs_x_byod")),
  sprintf("- `ESCS x dev_shortage` -> `ai_qual_idx`: %s", fmt_r(modE_dev_dt, "E2_Device_x_ESCS", "ai_qual_idx", "escs_x_shortage")),
  "",
  "## Module F1: Data-Driven Clustering (`k=4` & `k=5`) & Within-School FE 10-PV Replication",
  sprintf("- Clustering sample: N = %s students across %d CNTs.", format(nrow(dt_cl), big.mark = ","), uniqueN(dt_cl$CNT)),
  sprintf("- Exact Adjusted Rand Index (ARI) vs. rule-based 4-group typology: **k=4 ARI = %.4f**, **k=5 ARI = %.4f**.", ari4, ari5),
  sprintf("- `DD4_Aug_Oriented` -> `SCIE` (Within-School FE 10-PV): %s", fmt_r(fe_cl_dt, "F1_DD4_WithinSch_FE", "SCIE", "dd4_aug")),
  sprintf("- `DD4_Offload_Prone` -> `SCIE` (Within-School FE 10-PV): %s", fmt_r(fe_cl_dt, "F1_DD4_WithinSch_FE", "SCIE", "dd4_off")),
  sprintf("- `DD4_Heavy_Intensive` -> `SCIE` (Within-School FE 10-PV): %s", fmt_r(fe_cl_dt, "F1_DD4_WithinSch_FE", "SCIE", "dd4_heavy")),
  sprintf("- `DD4_Aug_Oriented` -> `CMPS` (LDW): %s", fmt_r(fe_cl_dt, "F1_DD4_WithinSch_FE", "CMPS", "dd4_aug")),
  sprintf("- `DD4_Offload_Prone` -> `CMPS` (LDW): %s", fmt_r(fe_cl_dt, "F1_DD4_WithinSch_FE", "CMPS", "dd4_off")),
  sprintf("- `DD4_Heavy_Intensive` -> `CMPS` (LDW): %s", fmt_r(fe_cl_dt, "F1_DD4_WithinSch_FE", "CMPS", "dd4_heavy")),
  "",
  "## Module F2: 16-Cell Intersectional Risk Map (Lowest & Highest Critical Eval / Steepest Offloading Penalty)",
  sprintf("- Lowest Critical AI Eval cell: `%s` (%.1f%%, Offloading %.1f%%, SCIE off=%.1f, CMPS off=%.1f)",
          cell_tab$cell_id[1], cell_tab$eval_often_pct[1], cell_tab$off_dom_pct[1], cell_tab$scie_off_beta[1], cell_tab$cmps_off_beta[1]),
  sprintf("- Highest Critical AI Eval cell: `%s` (%.1f%%, Offloading %.1f%%, SCIE off=%.1f, CMPS off=%.1f)",
          cell_tab$cell_id[nrow(cell_tab)], cell_tab$eval_often_pct[nrow(cell_tab)], cell_tab$off_dom_pct[nrow(cell_tab)],
          cell_tab$scie_off_beta[nrow(cell_tab)], cell_tab$cmps_off_beta[nrow(cell_tab)]),
  sprintf("- Steepest SCIE Offloading penalty cell: `%s` (%.1f pts, SE %.1f)",
          cell_tab[which.min(scie_off_beta), cell_id], cell_tab[which.min(scie_off_beta), scie_off_beta], cell_tab[which.min(scie_off_beta), scie_off_se]),
  sprintf("- Steepest CMPS Offloading penalty cell: `%s` (%.1f pts, SE %.1f)",
          cell_tab[which.min(cmps_off_beta), cell_id], cell_tab[which.min(cmps_off_beta), cmps_off_beta], cell_tab[which.min(cmps_off_beta), cmps_off_se])
)
writeLines(md, "outputs/deep_dive/modEF/modEF_summary.md")
cat("Saved outputs/deep_dive/modEF/modEF_summary.md\n")

# ==============================================================================
# PUBLICATION FIGURE 9 (4 panels a-d, no internal titles, bold a-d tags)
# ==============================================================================
cat("\n=== Rendering Figure 9 (outputs/figures/fig9_modEF_regimes_intersectional) ===\n")
col_blue   <- "#0072B2"
col_verm   <- "#D55E00"
col_green  <- "#009E73"
col_orange <- "#E69F00"
col_purple <- "#CC79A7"
col_grey   <- "#4D4D4D"

theme_pub <- function(base_size = 8.0) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.35),
      axis.line = element_line(color = "#333333", linewidth = 0.4),
      axis.ticks = element_line(color = "#333333", linewidth = 0.35),
      axis.text = element_text(color = "#222222", size = base_size),
      axis.title = element_text(color = "#111111", size = base_size + 0.5),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.3),
      legend.position = "bottom",
      legend.key.size = unit(0.32, "cm"),
      legend.margin = margin(t = 0, b = 0),
      plot.margin = margin(t = 6, r = 8, b = 4, l = 6)
    )
}

# Panel a: 4 Governance Regimes vs Laissez-Faire (Critical AI Eval pp & Offloading pp)
pa_dt <- modE_reg_dt[model_id == "E1_Regimes_Main" & outcome %in% c("ai_eval_often", "ai_is_off_dom") &
                       term %in% c("reg_prohib", "reg_polonly", "reg_enab_pd")]
reg_lbls <- c(
  reg_enab_pd = "Enabling +\nActive AI PD",
  reg_polonly = "Policy-only\n(low AI PD)",
  reg_prohib  = "Prohibitionist\n(ban only)"
)
pa_dt[, `:=`(
  lbl = factor(reg_lbls[term], levels = rev(unname(reg_lbls))),
  out_lbl = factor(ifelse(outcome == "ai_eval_often", "Critical AI evaluation", "Offloading-dominant"),
                   levels = c("Critical AI evaluation", "Offloading-dominant")),
  est = beta * 100, lo = (beta - 1.96 * se) * 100, hi = (beta + 1.96 * se) * 100
)]

p_a <- ggplot(pa_dt, aes(x = est, y = lbl, color = out_lbl, shape = out_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22, linewidth = 0.6,
                position = position_dodge(width = 0.45)) +
  geom_point(size = 2.3, position = position_dodge(width = 0.45)) +
  scale_color_manual(values = c("Critical AI evaluation" = col_blue, "Offloading-dominant" = col_verm)) +
  scale_shape_manual(values = c("Critical AI evaluation" = 16, "Offloading-dominant" = 17)) +
  labs(x = "Difference vs. Laissez-faire (pp, 95% CI)", y = NULL) +
  theme_pub(8.0)

# Panel b: Device Provisioning Models (Main effect & ESCS interaction on Critical AI Eval pp)
pb_main <- modE_dev_dt[model_id == "E2_Device_Main" & outcome == "ai_eval_often" & term %in% dev_terms]
pb_int  <- modE_dev_dt[model_id == "E2_Device_x_ESCS" & outcome == "ai_eval_often" & term %in% dev_int_terms]
pb_int[, term := sub("escs_x_", "dev_", term)]
pb_int[term == "dev_takehome", term := "dev_take_home"]
pb_int[term == "dev_labonly",  term := "dev_lab_only"]
pb_dt <- rbindlist(list(
  pb_main[, .(term, type = "Main effect (pp)", est = beta * 100, lo = (beta - 1.96 * se) * 100, hi = (beta + 1.96 * se) * 100)],
  pb_int[,  .(term, type = "ESCS interaction (pp/SD)", est = beta * 100, lo = (beta - 1.96 * se) * 100, hi = (beta + 1.96 * se) * 100)]
))
dev_lbls <- c(
  dev_1to1      = "School 1:1 device",
  dev_take_home = "Take-home device",
  dev_byod      = "BYOD allowed",
  dev_lab_only  = "Lab-only access",
  dev_shortage  = "Device shortage"
)
pb_dt[, `:=`(
  lbl = factor(dev_lbls[term], levels = rev(unname(dev_lbls))),
  type = factor(type, levels = c("Main effect (pp)", "ESCS interaction (pp/SD)"))
)]

p_b <- ggplot(pb_dt, aes(x = est, y = lbl, color = type, shape = type)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22, linewidth = 0.6,
                position = position_dodge(width = 0.45)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.45)) +
  scale_color_manual(values = c("Main effect (pp)" = col_green, "ESCS interaction (pp/SD)" = col_orange)) +
  scale_shape_manual(values = c("Main effect (pp)" = 16, "ESCS interaction (pp/SD)" = 15)) +
  labs(x = "Association with critical AI eval (pp, 95% CI)", y = NULL) +
  theme_pub(8.0)

# Panel c: Data-Driven k=4 Cluster Within-School FE 10-PV Replication (SCIE & CMPS)
pc_dt <- fe_cl_dt[term %in% c("dd4_aug", "dd4_off", "dd4_heavy")]
cl_lbls <- c(
  dd4_aug   = "Augmentation-oriented\ncluster",
  dd4_off   = "Offloading-prone\ncluster",
  dd4_heavy = "Heavy / intensive\ncluster"
)
pc_dt[, `:=`(
  lbl = factor(cl_lbls[term], levels = rev(unname(cl_lbls))),
  dom = factor(ifelse(outcome == "SCIE", "Science (SCIE)", "LDW Problem Solving (CMPS)"),
               levels = c("Science (SCIE)", "LDW Problem Solving (CMPS)")),
  lo = beta - 1.96 * se, hi = beta + 1.96 * se
)]

p_c <- ggplot(pc_dt, aes(x = beta, y = lbl, color = dom, shape = dom)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22, linewidth = 0.6,
                position = position_dodge(width = 0.45)) +
  geom_point(size = 2.3, position = position_dodge(width = 0.45)) +
  scale_color_manual(values = c("Science (SCIE)" = col_blue, "LDW Problem Solving (CMPS)" = col_purple)) +
  scale_shape_manual(values = c("Science (SCIE)" = 16, "LDW Problem Solving (CMPS)" = 18)) +
  labs(x = "Within-school FE score vs. low-use cluster (pts, 95% CI)", y = NULL) +
  theme_pub(8.0)

# Panel d: 16-Cell Intersectional Risk Map (Critical AI Eval % vs SCIE Offloading Penalty)
pd_dt <- copy(cell_tab)
pd_dt[, short_lbl := paste0(
  ifelse(escs_grp == "LowESCS", "Low-ESCS", "High-ESCS"), " | ",
  sex_grp, " | ",
  ifelse(loc_grp == "Rural", "Rural", "Urban"), " | ",
  ifelse(imm_grp == "Immigrant", "Immig", "Native")
)]
pd_dt[, short_lbl := factor(short_lbl, levels = pd_dt[order(scie_off_beta)]$short_lbl)]
pd_dt[, escs_f := factor(ifelse(escs_grp == "LowESCS", "Low ESCS (Q1-Q2)", "High ESCS (Q3-Q4)"),
                         levels = c("Low ESCS (Q1-Q2)", "High ESCS (Q3-Q4)"))]

p_d <- ggplot(pd_dt, aes(x = scie_off_beta, y = short_lbl, color = escs_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbar(aes(xmin = scie_off_beta - 1.96 * scie_off_se, xmax = scie_off_beta + 1.96 * scie_off_se),
                orientation = "y", width = 0.25, linewidth = 0.5) +
  geom_point(aes(size = eval_often_pct)) +
  scale_color_manual(values = c("Low ESCS (Q1-Q2)" = col_verm, "High ESCS (Q3-Q4)" = col_blue), name = NULL) +
  scale_size_continuous(range = c(1.6, 3.6), breaks = c(30, 36, 42), name = "Crit. eval (%)") +
  labs(x = "Within-school FE Science offloading penalty (pts, 95% CI)", y = NULL) +
  theme_pub(7.3) +
  theme(
    legend.title = element_text(size = 7.3),
    legend.box = "vertical",
    legend.spacing.y = unit(0.08, "cm"),
    legend.margin = margin(t = 0, b = 0)
  )

fig9 <- ((p_a | p_b) / (p_c | p_d)) +
  plot_layout(heights = c(0.88, 1.25), widths = c(0.95, 1.15)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 11.5, color = "#111111"))

ggsave("outputs/figures/fig9_modEF_regimes_intersectional.pdf", fig9, width = 9.4, height = 7.4, units = "in", device = pdf, useDingbats = FALSE)
ggsave("outputs/figures/fig9_modEF_regimes_intersectional.png", fig9, width = 9.4, height = 7.4, units = "in", dpi = 300, bg = "white")
cat("Saved outputs/figures/fig9_modEF_regimes_intersectional.pdf and .png\nMODULES E & F COMPLETE.\n")
