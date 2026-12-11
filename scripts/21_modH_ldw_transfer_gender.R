#!/usr/bin/env Rscript
# ==============================================================================
# scripts/21_modH_ldw_transfer_gender.R
# Deep-Dive Module H:
#   Part 1 — LDW Show -> Learn -> Apply Independent Transfer Gap
#            (Within-School FE, SENWT, 80 Fay-BRR, + Show & PV1-10CPPK controls)
#   Part 2 — Gender AI Quality Reversal Oaxaca-Blinder Decomposition
#            (Female/Other vs. Male, twofold pooled OB, SENWT + 80 Fay-BRR)
#   Part 3 — Publication Figure 12 (fig12_modH_ldw_transfer_gender.png & .pdf)
#
# Uses:
#   - scripts/lib_pisa_stats.R
#   - data/processed/pisa2025_analytic.rds
#   - data/interim/CY09_MS_LDW_20260806.sav
#   - data/interim/CY09_MS_STU_TT_PUF.sav (encoding = "latin1")
#
# Outputs (outputs/deep_dive/modH/):
#   - modH_ldw_stage_map.csv
#   - modH_ldw_transfer_fe.csv
#   - modH_gender_oaxaca.csv
#   - modH_summary.md
#   - outputs/figures/fig12_modH_ldw_transfer_gender.png & .pdf
# ==============================================================================

t_start_all <- proc.time()
args <- commandArgs(trailingOnly = TRUE)
plot_only <- "--plot-only" %in% args

suppressPackageStartupMessages({
  library(haven)
  library(data.table)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

base_dir <- "."
out_dir  <- file.path(base_dir, "outputs", "deep_dive", "modH")
fig_dir  <- file.path(base_dir, "outputs", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

if (!plot_only) {
source(file.path(base_dir, "scripts", "lib_pisa_stats.R"))

row_medians_na <- function(M) {
  apply(M, 1L, function(x) {
    v <- x[!is.na(x)]
    if (length(v) == 0L) NA_real_ else stats::median(v)
  })
}

# ==============================================================================
# PART 1: LDW Show -> Learn -> Apply Stage Mapping & Student Stage Scoring
# ==============================================================================
message("=== PART 1: Reading CY09_MS_LDW_20260806.sav & Building Stage Scores ===")
t0 <- proc.time()
ldw_hdr <- read_sav(file.path(base_dir, "data", "interim", "CY09_MS_LDW_20260806.sav"), n_max = 10)
s_cols  <- grep("^P1M[0-9]+S$",  names(ldw_hdr), value = TRUE)
tt_cols <- grep("^P1M[0-9]+TT$", names(ldw_hdr), value = TRUE)

# Verify exact item-to-stage mapping and valid max credit from SPSS value labels
stage_map <- rbindlist(lapply(s_cols, function(sc) {
  x <- ldw_hdr[[sc]]
  lbl <- attr(x, "label"); if (is.null(lbl)) lbl <- ""
  vlabs <- attr(x, "labels")
  # Valid credit codes strictly have "credit" in label (excludes 7=Not Applicable, 9=Disengaged/Embedded, r=Not reached)
  cred_codes <- vlabs[grepl("credit", names(vlabs), ignore.case = TRUE)]
  max_cred <- max(as.numeric(as.character(cred_codes)), na.rm = TRUE)
  stg <- fcase(
    grepl("Show",  lbl, ignore.case = TRUE), "Show",
    grepl("Learn", lbl, ignore.case = TRUE), "Learn",
    grepl("Apply", lbl, ignore.case = TRUE), "Apply",
    default = "Other"
  )
  unit_code <- substr(sc, 1L, 4L)
  unit_name <- trimws(sub(" - .*$", "", lbl))
  item_stem <- sub("S$", "", sc)
  data.table(
    item       = item_stem,
    col_s      = sc,
    col_tt     = paste0(item_stem, "TT"),
    unit_code  = unit_code,
    unit_name  = unit_name,
    stage      = stg,
    max_credit = max_cred,
    label      = lbl
  )
}))
stopifnot(nrow(stage_map) == 48L, all(stage_map$stage %in% c("Show", "Learn", "Apply")))
message(sprintf("  Mapped %d LDW items: Show=%d, Learn=%d, Apply=%d across %d units",
                nrow(stage_map),
                sum(stage_map$stage == "Show"),
                sum(stage_map$stage == "Learn"),
                sum(stage_map$stage == "Apply"),
                uniqueN(stage_map$unit_code)))

ldw_raw <- read_sav(
  file.path(base_dir, "data", "interim", "CY09_MS_LDW_20260806.sav"),
  col_select = all_of(c("CNTSTUID", s_cols, tt_cols))
)
setDT(ldw_raw)
N_ldw <- nrow(ldw_raw)
message(sprintf("  Loaded LDW (%d rows x %d cols) in %.1fs", N_ldw, ncol(ldw_raw), (proc.time() - t0)[3]))

# Build item-level proportional accuracy matrix (N x 48):
#   P_eng: valid credit / max_credit (NA for 7/9/r/NA) -> engaged/completed accuracy
#   P_itt: valid credit / max_credit, with 9 (Disengaged/Embedded) = 0 -> intent-to-treat robustness
P_eng <- matrix(NA_real_, nrow = N_ldw, ncol = nrow(stage_map))
P_itt <- matrix(NA_real_, nrow = N_ldw, ncol = nrow(stage_map))
item_n_valid <- integer(nrow(stage_map))
item_mean_p  <- numeric(nrow(stage_map))
item_sd_p    <- numeric(nrow(stage_map))
item_dis_pct <- numeric(nrow(stage_map))

for (j in seq_len(nrow(stage_map))) {
  sc <- stage_map$col_s[j]
  mc <- stage_map$max_credit[j]
  v  <- as.character(ldw_raw[[sc]])
  valid_set <- as.character(0:mc)
  is_val <- !is.na(v) & (v %in% valid_set)
  is_dis <- !is.na(v) & (v == "9")
  is_adm <- is_val | is_dis | (!is.na(v) & v == "r")

  p_vec <- rep(NA_real_, N_ldw)
  p_vec[is_val] <- as.numeric(v[is_val]) / mc
  P_eng[, j] <- p_vec

  p_itt <- p_vec
  p_itt[is_dis] <- 0.0
  P_itt[, j] <- p_itt

  item_n_valid[j] <- sum(is_val)
  item_mean_p[j]  <- mean(p_vec[is_val])
  item_sd_p[j]    <- stats::sd(p_vec[is_val])
  item_dis_pct[j] <- 100.0 * sum(is_dis) / max(1L, sum(is_adm))
}

# Item timing medians (seconds)
M_tt <- as.matrix(ldw_raw[, ..tt_cols])
storage.mode(M_tt) <- "double"
M_tt[M_tt < 0 | M_tt >= 1e7] <- NA_real_
M_tt <- M_tt / 1000.0
item_med_sec <- apply(M_tt, 2L, stats::median, na.rm = TRUE)

stage_map[, `:=`(
  n_valid_scored = item_n_valid,
  mean_accuracy  = round(item_mean_p, 4),
  sd_accuracy    = round(item_sd_p, 4),
  disengaged_pct = round(item_dis_pct, 2),
  median_sec     = round(item_med_sec, 1)
)]
fwrite(stage_map, file.path(out_dir, "modH_ldw_stage_map.csv"))
message("Saved outputs/deep_dive/modH/modH_ldw_stage_map.csv")

# Item-standardized matrices (removes rotated-booklet unit difficulty differences!)
Z_eng <- sweep(sweep(P_eng, 2L, item_mean_p, "-"), 2L, item_sd_p, "/")
# Item-centered accuracy (percentage points relative to international item mean)
P_rel <- sweep(P_eng, 2L, item_mean_p, "-")
# ITT item-standardized matrix
itt_mean <- colMeans(P_itt, na.rm = TRUE)
itt_sd   <- apply(P_itt, 2L, stats::sd, na.rm = TRUE)
Z_itt    <- sweep(sweep(P_itt, 2L, itt_mean, "-"), 2L, itt_sd, "/")

# Stage column indices
idx_show  <- which(stage_map$stage == "Show")
idx_learn <- which(stage_map$stage == "Learn")
idx_apply <- which(stage_map$stage == "Apply")

# Compute student-level stage means (fast vectorized rowMeans)
n_show  <- rowSums(!is.na(P_eng[, idx_show,  drop = FALSE]))
n_learn <- rowSums(!is.na(P_eng[, idx_learn, drop = FALSE]))
n_apply <- rowSums(!is.na(P_eng[, idx_apply, drop = FALSE]))

acc_show  <- ifelse(n_show  >= 1L, rowMeans(P_eng[, idx_show,  drop = FALSE], na.rm = TRUE), NA_real_)
acc_learn <- ifelse(n_learn >= 1L, rowMeans(P_eng[, idx_learn, drop = FALSE], na.rm = TRUE), NA_real_)
acc_apply <- ifelse(n_apply >= 1L, rowMeans(P_eng[, idx_apply, drop = FALSE], na.rm = TRUE), NA_real_)

acc_rel_show  <- ifelse(n_show  >= 1L, rowMeans(P_rel[, idx_show,  drop = FALSE], na.rm = TRUE), NA_real_)
acc_rel_learn <- ifelse(n_learn >= 1L, rowMeans(P_rel[, idx_learn, drop = FALSE], na.rm = TRUE), NA_real_)
acc_rel_apply <- ifelse(n_apply >= 1L, rowMeans(P_rel[, idx_apply, drop = FALSE], na.rm = TRUE), NA_real_)

z_show_raw  <- ifelse(n_show  >= 1L, rowMeans(Z_eng[, idx_show,  drop = FALSE], na.rm = TRUE), NA_real_)
z_learn_raw <- ifelse(n_learn >= 1L, rowMeans(Z_eng[, idx_learn, drop = FALSE], na.rm = TRUE), NA_real_)
z_apply_raw <- ifelse(n_apply >= 1L, rowMeans(Z_eng[, idx_apply, drop = FALSE], na.rm = TRUE), NA_real_)

# ITT stage z-scores (9 = 0 credit)
n_learn_itt <- rowSums(!is.na(P_itt[, idx_learn, drop = FALSE]))
n_apply_itt <- rowSums(!is.na(P_itt[, idx_apply, drop = FALSE]))
z_learn_itt_raw <- ifelse(n_learn_itt >= 1L, rowMeans(Z_itt[, idx_learn, drop = FALSE], na.rm = TRUE), NA_real_)
z_apply_itt_raw <- ifelse(n_apply_itt >= 1L, rowMeans(Z_itt[, idx_apply, drop = FALSE], na.rm = TRUE), NA_real_)

# Stage-specific log timing relative to item medians
M_tt_rel <- sweep(log(M_tt + 0.5), 2L, log(item_med_sec + 0.5), "-")
log_t_show  <- ifelse(rowSums(!is.na(M_tt_rel[, idx_show,  drop = FALSE])) >= 1L,
                      rowMeans(M_tt_rel[, idx_show,  drop = FALSE], na.rm = TRUE), NA_real_)
log_t_learn <- ifelse(rowSums(!is.na(M_tt_rel[, idx_learn, drop = FALSE])) >= 1L,
                      rowMeans(M_tt_rel[, idx_learn, drop = FALSE], na.rm = TRUE), NA_real_)
log_t_apply <- ifelse(rowSums(!is.na(M_tt_rel[, idx_apply, drop = FALSE])) >= 1L,
                      rowMeans(M_tt_rel[, idx_apply, drop = FALSE], na.rm = TRUE), NA_real_)

ldw_stage_dt <- data.table(
  CNTSTUID_num    = as.numeric(ldw_raw$CNTSTUID),
  n_show          = n_show,
  n_learn         = n_learn,
  n_apply         = n_apply,
  acc_show        = acc_show,
  acc_learn       = acc_learn,
  acc_apply       = acc_apply,
  acc_rel_show    = acc_rel_show,
  acc_rel_learn   = acc_rel_learn,
  acc_rel_apply   = acc_rel_apply,
  z_show_raw      = z_show_raw,
  z_learn_raw     = z_learn_raw,
  z_apply_raw     = z_apply_raw,
  z_learn_itt_raw = z_learn_itt_raw,
  z_apply_itt_raw = z_apply_itt_raw,
  log_t_show      = log_t_show,
  log_t_learn     = log_t_learn,
  log_t_apply     = log_t_apply
)
rm(ldw_raw, P_eng, P_itt, P_rel, Z_eng, Z_itt, M_tt, M_tt_rel)
gc()
message(sprintf("  Students with valid Show+Learn+Apply scores: %d",
                sum(!is.na(ldw_stage_dt$z_show_raw) & !is.na(ldw_stage_dt$z_learn_raw) & !is.na(ldw_stage_dt$z_apply_raw))))

# ==============================================================================
# Extract STU_TT Objective Behavioral Effort (for Part 2 Oaxaca-Blinder)
# ==============================================================================
message("=== Reading CY09_MS_STU_TT_PUF.sav (encoding = 'latin1') ===")
tt_raw <- read_sav(
  file.path(base_dir, "data", "interim", "CY09_MS_STU_TT_PUF.sav"),
  encoding = "latin1"
)
setDT(tt_raw)
stu_tt_cols <- c("EFFORT_TT", grep("^ST[0-9]+_TT$", names(tt_raw), value = TRUE))
M_st <- as.matrix(tt_raw[, ..stu_tt_cols])
storage.mode(M_st) <- "double"
M_st[M_st < 0 | M_st >= 1e7] <- NA_real_
st_med <- apply(M_st, 2L, stats::median, na.rm = TRUE)
st_n   <- colSums(!is.na(M_st))
elig   <- which(st_n >= 10000L & !is.na(st_med) & st_med >= 10)
M_st_e <- M_st[, elig, drop = FALSE]
thr_st <- pmax(5.0, 0.10 * st_med[elig])
valid_st <- !is.na(M_st_e)
rg_st    <- valid_st & sweep(M_st_e, 2L, thr_st, "<")
n_st_e   <- rowSums(valid_st)
n_st_rg  <- rowSums(rg_st)
M_st_rel <- sweep(log(M_st_e + 0.5), 2L, log(st_med[elig] + 0.5), "-")

stu_tt_dt <- data.table(
  CNTSTUID_num     = as.numeric(tt_raw$CNTSTUID),
  stu_rte          = ifelse(n_st_e >= 10L, 1.0 - (n_st_rg / n_st_e), NA_real_),
  stu_log_time_rel = ifelse(n_st_e >= 10L, row_medians_na(M_st_rel), NA_real_)
)
rm(tt_raw, M_st, M_st_e, valid_st, rg_st, M_st_rel)
gc()

# ==============================================================================
# Merge onto pisa2025_analytic.rds & Standardize LDW Stage Scores (SENWT)
# ==============================================================================
message("=== Merging LDW Stage Scores & STU_TT Effort onto Analytic Dataset ===")
dt <- readRDS(file.path(base_dir, "data", "processed", "pisa2025_analytic.rds"))
setDT(dt)
dt[, CNTSTUID_num := as.numeric(CNTSTUID)]
dt <- merge(dt, ldw_stage_dt, by = "CNTSTUID_num", all.x = TRUE, sort = FALSE)
dt <- merge(dt, stu_tt_dt,    by = "CNTSTUID_num", all.x = TRUE, sort = FALSE)
rm(ldw_stage_dt, stu_tt_dt)
gc()

# Senate-weighted standardization of z_Show, z_Learn, z_Apply (mean 0, SD 1 across CBT LDW sample)
std_senate <- function(dat, col_in, col_out) {
  ok <- !is.na(dat[[col_in]]) & !is.na(dat$W_FSTUWT) & dat$W_FSTUWT > 0
  sub <- dat[ok, .(val = get(col_in), W_FSTUWT, CNT)]
  cnt_fac <- match(sub$CNT, unique(sub$CNT))
  s0 <- rowsum(sub$W_FSTUWT, cnt_fac, reorder = FALSE)[, 1]
  w_sen <- sub$W_FSTUWT * (5000 / s0[cnt_fac])
  mu <- sum(w_sen * sub$val) / sum(w_sen)
  sdv <- sqrt(sum(w_sen * (sub$val - mu)^2) / sum(w_sen))
  dat[, (col_out) := (get(col_in) - mu) / sdv]
}

std_senate(dt, "z_show_raw",      "z_Show")
std_senate(dt, "z_learn_raw",     "z_Learn")
std_senate(dt, "z_apply_raw",     "z_Apply")
std_senate(dt, "z_learn_itt_raw", "z_Learn_itt")
std_senate(dt, "z_apply_itt_raw", "z_Apply_itt")

# Within-Student Independent Transfer Gap metrics
dt[, `:=`(
  transfer_z       = z_Apply - z_Learn,
  transfer_z_itt   = z_Apply_itt - z_Learn_itt,
  transfer_acc     = acc_apply - acc_learn,
  transfer_acc_rel = acc_rel_apply - acc_rel_learn,
  transfer_log_t   = log_t_apply - log_t_learn
)]

# ==============================================================================
# PART 1B: Within-School FE on Show, Learn, Apply & Apply - Learn Transfer Gap
# ==============================================================================
message("\n=== PART 1B: Within-School FE on LDW Stages & Independent Transfer Gap ===")

ctrl_cols   <- c("ESCS", "MALE", "immig_any", "LANG_OTHER")
typ_cols    <- c("ai_is_off_dom", "ai_is_bal_hvy", "ai_is_aug_dom")
typ_ref_off <- c("ai_is_nonrare", "ai_is_bal_hvy", "ai_is_aug_dom")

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

run_fe_modH <- function(dat, outcome, x_cols, n_pv = 1L, meta = list()) {
  t0 <- proc.time()
  has_pv_x <- any(grepl("\\{pv\\}", x_cols))
  if (has_pv_x) {
    pv_x_cols <- paste0("PV", 1:10, "CPPK")
    needed <- unique(c(outcome, setdiff(x_cols, "PV{pv}CPPK"), pv_x_cols,
                       "CNTSCHID", "CNT", "W_FSTUWT", paste0("W_FSTURWT", 1:80)))
    tmp <- copy(dat[, ..needed])
    for (m in 1:10) tmp[, (paste0("PV", m, "_TMPY")) := get(outcome)]
    res <- pisa_pv_brr_fe(
      dt = tmp, pv_prefix = "_TMPY", x_cols = x_cols, fe_col = "CNTSCHID",
      w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = 10L, n_rep = 80L, fay = 0.5, senate_cnt_col = "CNT"
    )
    keep <- get_analytic_mask(tmp, "_TMPY", x_cols, fe_col = "CNTSCHID", n_pv = 10L)
    n_cnt <- uniqueN(tmp$CNT[keep])
    rm(tmp)
  } else {
    res <- pisa_pv_brr_fe(
      dt = dat, pv_prefix = outcome, x_cols = x_cols, fe_col = "CNTSCHID",
      w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = 1L, n_rep = 80L, fay = 0.5, senate_cnt_col = "CNT"
    )
    keep <- get_analytic_mask(dat, outcome, x_cols, fe_col = "CNTSCHID", n_pv = 1L)
    n_cnt <- uniqueN(dat$CNT[keep])
  }
  res[, n_cnt := n_cnt]
  for (nm in rev(names(meta))) res[, (nm) := meta[[nm]]]
  setcolorder(res, c(names(meta), setdiff(names(res), names(meta))))
  message(sprintf("  [%4.1fs] %-48s N=%6d, FE=%5d, CNT=%2d, R2w=%.4f",
                  (proc.time() - t0)[3], paste(unlist(meta), collapse = " | "),
                  res$n_obs[1], res$n_fe[1], n_cnt, res$r2_within[1]))
  res
}

# Restrict stage comparisons to common students who have valid Show, Learn, and Apply scores
# (plus ITT check on full Learn+Apply ITT sample)
fe_h_list <- list()

# 1. Stage-level profiles (z_Show, z_Learn, z_Apply, acc_show, acc_learn, acc_apply)
for (yvar in c("z_Show", "z_Learn", "z_Apply", "acc_show", "acc_learn", "acc_apply")) {
  r_a <- run_fe_modH(dt, yvar, c(typ_cols, ctrl_cols), 1L,
                     meta = list(outcome = yvar, spec = "Spec_A_Demo"))
  r_ac <- run_fe_modH(dt, yvar, c(typ_ref_off, ctrl_cols), 1L,
                      meta = list(outcome = yvar, spec = "Spec_A_Contrast_AugVsOff"))[term == "ai_is_aug_dom"]
  r_ac[, term := "aug_minus_off_contrast"]
  fe_h_list[[length(fe_h_list) + 1L]] <- rbindlist(list(r_a, r_ac), use.names = TRUE)
}

# 2. Independent Transfer Gap (transfer_z = z_Apply - z_Learn, transfer_acc, transfer_acc_rel, transfer_z_itt)
#    Specs: A (Demo), B (+ z_Show baseline), C (+ z_Show + PV1-10CPPK)
for (yvar in c("transfer_z", "transfer_acc", "transfer_acc_rel", "transfer_z_itt", "transfer_log_t")) {
  # Spec A: Demo
  r_a <- run_fe_modH(dt, yvar, c(typ_cols, ctrl_cols), 1L,
                     meta = list(outcome = yvar, spec = "Spec_A_Demo"))
  r_ac <- run_fe_modH(dt, yvar, c(typ_ref_off, ctrl_cols), 1L,
                      meta = list(outcome = yvar, spec = "Spec_A_Contrast_AugVsOff"))[term == "ai_is_aug_dom"]
  r_ac[, term := "aug_minus_off_contrast"]
  fe_h_list[[length(fe_h_list) + 1L]] <- rbindlist(list(r_a, r_ac), use.names = TRUE)

  if (yvar %in% c("transfer_z", "transfer_acc", "transfer_z_itt")) {
    # Spec B: + z_Show (baseline LDW Show performance)
    r_b <- run_fe_modH(dt, yvar, c(typ_cols, ctrl_cols, "z_Show"), 1L,
                       meta = list(outcome = yvar, spec = "Spec_B_Plus_Show"))
    r_bc <- run_fe_modH(dt, yvar, c(typ_ref_off, ctrl_cols, "z_Show"), 1L,
                        meta = list(outcome = yvar, spec = "Spec_B_Contrast_AugVsOff"))[term == "ai_is_aug_dom"]
    r_bc[, term := "aug_minus_off_contrast"]
    fe_h_list[[length(fe_h_list) + 1L]] <- rbindlist(list(r_b, r_bc), use.names = TRUE)

    # Spec C: + z_Show + PV1-10CPPK (exact 10-PV Rubin + 80 Fay-BRR)
    r_c <- run_fe_modH(dt, yvar, c(typ_cols, ctrl_cols, "z_Show", "PV{pv}CPPK"), 10L,
                       meta = list(outcome = yvar, spec = "Spec_C_Plus_Show_CPPK"))
    r_cc <- run_fe_modH(dt, yvar, c(typ_ref_off, ctrl_cols, "z_Show", "PV{pv}CPPK"), 10L,
                        meta = list(outcome = yvar, spec = "Spec_C_Contrast_AugVsOff"))[term == "ai_is_aug_dom"]
    r_cc[, term := "aug_minus_off_contrast"]
    fe_h_list[[length(fe_h_list) + 1L]] <- rbindlist(list(r_c, r_cc), use.names = TRUE)
  }
}

# 3. Also test Apply controlling directly for Learn (value-added transfer: z_Apply ~ AI + z_Learn + z_Show + Demo + CPPK)
for (sp_info in list(
  list(name = "VA_Apply_Given_Learn_Demo",      x = c(typ_cols, ctrl_cols, "z_Learn"),                 npv = 1L),
  list(name = "VA_Apply_Given_Learn_Show_CPPK", x = c(typ_cols, ctrl_cols, "z_Learn", "z_Show", "PV{pv}CPPK"), npv = 10L)
)) {
  r_v <- run_fe_modH(dt, "z_Apply", sp_info$x, sp_info$npv,
                     meta = list(outcome = "z_Apply_VA", spec = sp_info$name))
  x_off <- c(typ_ref_off, sp_info$x[-(1:3)])
  r_vc <- run_fe_modH(dt, "z_Apply", x_off, sp_info$npv,
                      meta = list(outcome = "z_Apply_VA", spec = paste0(sp_info$name, "_Contrast")))[term == "ai_is_aug_dom"]
  r_vc[, term := "aug_minus_off_contrast"]
  fe_h_list[[length(fe_h_list) + 1L]] <- rbindlist(list(r_v, r_vc), use.names = TRUE)
}

fe_h_dt <- rbindlist(fe_h_list, use.names = TRUE, fill = TRUE)
fwrite(fe_h_dt, file.path(out_dir, "modH_ldw_transfer_fe.csv"))
message("Saved outputs/deep_dive/modH/modH_ldw_transfer_fe.csv")

# ==============================================================================
# PART 2: Gender AI Quality Reversal Oaxaca-Blinder Decomposition
#   Female/Other (female_other == 1) minus Male (female_other == 0)
#   Twofold pooled OB via pisa_oaxaca_blinder(..., senate_cnt_col = "CNT", n_rep = 80L)
# ==============================================================================
message("\n=== PART 2: Gender AI Quality Reversal Oaxaca-Blinder Decomposition ===")

dt[, `:=`(
  female_other    = ifelse(MALE == 0, 1L, ifelse(MALE == 1, 0L, NA_integer_)),
  read_minus_math = (PV1READ - PV1MATH) / 100.0,
  acad_mean       = (PV1READ + PV1MATH) / 200.0
)]

blocks_4 <- list(
  SRL_Metacognition    = c("SELFREG", "GOALSET", "ST433Q06DA_rev"),
  Objective_Effort     = c("stu_rte", "stu_log_time_rel"),
  Domain_Literacy_Tilt = c("PV1READ", "PV1MATH"),
  School_Family_Context = c("ESCS", "sch_escs", "SC265Q13DA", "sch_dig_policy_idx")
)

blocks_5_split <- list(
  SRL_Metacognition     = c("SELFREG", "GOALSET", "ST433Q06DA_rev"),
  Objective_Effort      = c("stu_rte", "stu_log_time_rel"),
  Reading_vs_Math_Tilt  = c("read_minus_math"),
  Overall_Achievement   = c("acad_mean"),
  School_Family_Context = c("ESCS", "sch_escs", "SC265Q13DA", "sch_dig_policy_idx")
)

ob_list <- list()
for (y_ob in c("ai_qual_idx", "ai_is_aug_dom", "ai_is_off_dom")) {
  t0 <- proc.time()
  res4 <- pisa_oaxaca_blinder(
    dt = dt, y_col = y_ob, group_col = "female_other",
    x_blocks = blocks_4,
    w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
    n_rep = 80L, fay = 0.5, senate_cnt_col = "CNT"
  )
  # Count economies in analytic OB sample
  req4 <- unique(c(y_ob, "female_other", unlist(blocks_4), "W_FSTUWT"))
  n_cnt4 <- uniqueN(dt$CNT[complete.cases(dt[, ..req4]) & dt$W_FSTUWT > 0])
  res4[, `:=`(outcome = y_ob, spec = "OB_4Blocks", n_cnt = n_cnt4)]
  setcolorder(res4, c("outcome", "spec", "component", setdiff(names(res4), c("outcome", "spec", "component"))))
  ob_list[[length(ob_list) + 1L]] <- res4
  message(sprintf("  [%4.1fs] OB_4Blocks | %-14s N=%6d, CNT=%2d, raw_gap=%+.4f, explained=%.1f%%",
                  (proc.time() - t0)[3], y_ob, res4$n_obs[1], n_cnt4,
                  res4[component == "raw_gap", estimate],
                  100 * res4[component == "explained_total", share_of_gap]))

  # 5-block split separating Reading-minus-Math Tilt vs. Overall Achievement
  t0 <- proc.time()
  res5 <- pisa_oaxaca_blinder(
    dt = dt, y_col = y_ob, group_col = "female_other",
    x_blocks = blocks_5_split,
    w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
    n_rep = 80L, fay = 0.5, senate_cnt_col = "CNT"
  )
  res5[, `:=`(outcome = y_ob, spec = "OB_5Blocks_TiltSplit", n_cnt = n_cnt4)]
  setcolorder(res5, c("outcome", "spec", "component", setdiff(names(res5), c("outcome", "spec", "component"))))
  ob_list[[length(ob_list) + 1L]] <- res5
}

ob_dt <- rbindlist(ob_list, use.names = TRUE, fill = TRUE)
fwrite(ob_dt, file.path(out_dir, "modH_gender_oaxaca.csv"))
message("Saved outputs/deep_dive/modH/modH_gender_oaxaca.csv")
} # end if (!plot_only)

# ==============================================================================
# PART 3: Publication Figure 12 (outputs/figures/fig12_modH_ldw_transfer_gender)
#   3 panels (a-c), no internal titles, external bold lowercase tags a, b, c,
#   Okabe-Ito palette, base device = pdf + 300 DPI png
# ==============================================================================
message("\n=== PART 3: Rendering Publication Figure 12 ===")

fe_h_dt <- fread(file.path(out_dir, "modH_ldw_transfer_fe.csv"))
ob_dt   <- fread(file.path(out_dir, "modH_gender_oaxaca.csv"))

col_blue   <- "#0072B2"
col_verm   <- "#D55E00"
col_green  <- "#009E73"
col_orange <- "#E69F00"
col_purple <- "#CC79A7"
col_grey   <- "#4D4D4D"

theme_pub <- function(base_size = 8.2) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.32),
      axis.line = element_line(color = "#333333", linewidth = 0.4),
      axis.ticks = element_line(color = "#333333", linewidth = 0.32),
      axis.text = element_text(color = "#222222", size = base_size),
      axis.title = element_text(color = "#111111", size = base_size + 0.3, face = "plain"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.3),
      legend.position = "bottom",
      legend.key.size = unit(0.32, "cm"),
      legend.margin = margin(t = 0, b = 0),
      legend.box.margin = margin(t = -2, b = 0),
      plot.margin = margin(t = 8, r = 10, b = 4, l = 6)
    )
}

# --- Panel a: Show -> Learn -> Apply Stage Profiles by AI Typology (Within-School FE vs. Non/Rare, SD) ---
pa_dt <- fe_h_dt[
  outcome %in% c("z_Show", "z_Learn", "z_Apply") &
    spec == "Spec_A_Demo" &
    term %in% c("ai_is_aug_dom", "ai_is_bal_hvy", "ai_is_off_dom")
]
pa_dt[, `:=`(
  stage_f = factor(
    fcase(
      outcome == "z_Show",  "Show\n(Baseline)",
      outcome == "z_Learn", "Learn\n(Scaffolded)",
      outcome == "z_Apply", "Apply\n(Transfer)"
    ),
    levels = c("Show\n(Baseline)", "Learn\n(Scaffolded)", "Apply\n(Transfer)")
  ),
  grp = factor(
    fcase(
      term == "ai_is_aug_dom", "Augmentation-dom.",
      term == "ai_is_bal_hvy", "Balanced / heavy",
      term == "ai_is_off_dom", "Offloading-dom."
    ),
    levels = c("Augmentation-dom.", "Balanced / heavy", "Offloading-dom.")
  ),
  ci_lo = beta - 1.96 * se,
  ci_hi = beta + 1.96 * se
)]

p_a <- ggplot(pa_dt, aes(x = stage_f, y = beta, color = grp, shape = grp, group = grp)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.42) +
  geom_line(linewidth = 0.65, position = position_dodge(width = 0.16)) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                width = 0.12, linewidth = 0.55, position = position_dodge(width = 0.16)) +
  geom_point(size = 2.3, position = position_dodge(width = 0.16)) +
  scale_color_manual(values = c(
    "Augmentation-dom." = col_blue,
    "Balanced / heavy"  = col_orange,
    "Offloading-dom."   = col_verm
  )) +
  scale_shape_manual(values = c(
    "Augmentation-dom." = 16,
    "Balanced / heavy"  = 15,
    "Offloading-dom."   = 17
  )) +
  labs(x = "LDW assessment stage", y = "Within-school FE score vs. Non/Rare (SD)") +
  theme_pub(8.2) +
  guides(color = guide_legend(nrow = 2))

# --- Panel b: Within-Student Independent Transfer Gap (Apply - Learn) & Value-Added Apply FE ---
pb_dt <- fe_h_dt[
  (outcome == "transfer_z" & spec %in% c("Spec_A_Contrast_AugVsOff", "Spec_B_Contrast_AugVsOff", "Spec_C_Contrast_AugVsOff")) |
  (outcome == "transfer_z_itt" & spec == "Spec_C_Contrast_AugVsOff") |
  (outcome == "z_Apply_VA" & spec %in% c("VA_Apply_Given_Learn_Demo_Contrast", "VA_Apply_Given_Learn_Show_CPPK_Contrast"))
]
pb_dt[, `:=`(
  spec_lab = factor(
    fcase(
      outcome == "transfer_z"     & spec == "Spec_A_Contrast_AugVsOff",                "Apply - Learn\n(Demo)",
      outcome == "transfer_z"     & spec == "Spec_B_Contrast_AugVsOff",                "Apply - Learn\n(+ Show)",
      outcome == "transfer_z"     & spec == "Spec_C_Contrast_AugVsOff",                "Apply - Learn\n(+ Show + CPPK)",
      outcome == "transfer_z_itt" & spec == "Spec_C_Contrast_AugVsOff",                "Apply - Learn ITT\n(+ Show + CPPK)",
      outcome == "z_Apply_VA"     & spec == "VA_Apply_Given_Learn_Demo_Contrast",      "Apply | Learn\n(Value-Added)",
      outcome == "z_Apply_VA"     & spec == "VA_Apply_Given_Learn_Show_CPPK_Contrast", "Apply | Learn\n(+ Show + CPPK)"
    ),
    levels = rev(c(
      "Apply - Learn\n(Demo)",
      "Apply - Learn\n(+ Show)",
      "Apply - Learn\n(+ Show + CPPK)",
      "Apply - Learn ITT\n(+ Show + CPPK)",
      "Apply | Learn\n(Value-Added)",
      "Apply | Learn\n(+ Show + CPPK)"
    ))
  ),
  estimand_type = ifelse(outcome == "z_Apply_VA", "Value-added Apply | Learn", "Within-student Apply - Learn"),
  ci_lo = beta - 1.96 * se,
  ci_hi = beta + 1.96 * se
)]

p_b <- ggplot(pb_dt, aes(x = beta, y = spec_lab, color = estimand_type, shape = estimand_type)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.42) +
  geom_hline(yintercept = 2.5, linetype = "dotted", color = "#999999", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.22, linewidth = 0.55) +
  geom_point(size = 2.2) +
  scale_color_manual(values = c(
    "Within-student Apply - Learn" = col_blue,
    "Value-added Apply | Learn"    = col_green
  )) +
  scale_shape_manual(values = c(
    "Within-student Apply - Learn" = 16,
    "Value-added Apply | Learn"    = 18
  )) +
  labs(x = "Augmentation minus Offloading transfer gap (SD, 95% CI)", y = NULL) +
  theme_pub(8.2) +
  guides(color = guide_legend(nrow = 2))

# --- Panel c: Gender AI Quality Reversal Oaxaca-Blinder Decomposition (Female/Other - Male, ai_qual_idx) ---
pc_dt <- ob_dt[
  outcome == "ai_qual_idx" &
    spec == "OB_5Blocks_TiltSplit" &
    component %in% c("SRL_Metacognition", "Objective_Effort", "Reading_vs_Math_Tilt",
                     "Overall_Achievement", "School_Family_Context", "unexplained_total")
]
pc_dt[, `:=`(
  comp_lab = factor(
    fcase(
      component == "SRL_Metacognition",     "SRL & metacognition",
      component == "Objective_Effort",      "Objective effort (STU_TT)",
      component == "Reading_vs_Math_Tilt",  "Reading - Math tilt",
      component == "Overall_Achievement",   "Overall achievement",
      component == "School_Family_Context", "School & family context",
      component == "unexplained_total",     "Unexplained residual"
    ),
    levels = rev(c(
      "SRL & metacognition",
      "Objective effort (STU_TT)",
      "Reading - Math tilt",
      "Overall achievement",
      "School & family context",
      "Unexplained residual"
    ))
  ),
  pct_share = 100.0 * share_of_gap,
  ci_lo = 100.0 * (share_of_gap - 1.96 * share_se),
  ci_hi = 100.0 * (share_of_gap + 1.96 * share_se),
  bar_type = ifelse(component == "unexplained_total", "Unexplained", "Explained block"),
  lbl = ifelse(abs(100.0 * share_of_gap) < 0.05, "0.0%", sprintf("%+.1f%%", 100.0 * share_of_gap))
)]

x_min_c <- min(-12, min(pc_dt$ci_lo, na.rm = TRUE) - 10)
x_max_c <- max(68,  max(pc_dt$ci_hi, na.rm = TRUE) + 16)

p_c <- ggplot(pc_dt, aes(x = pct_share, y = comp_lab, fill = bar_type)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.42) +
  geom_col(width = 0.62, color = NA) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.18, linewidth = 0.45, color = "#222222") +
  geom_text(aes(x = ifelse(pct_share >= 0, ci_hi + 1.8, ci_lo - 1.8),
                label = lbl,
                hjust = ifelse(pct_share >= 0, 0, 1)),
            size = 2.45, color = "#222222", fontface = "bold") +
  scale_fill_manual(values = c(
    "Explained block" = col_blue,
    "Unexplained"     = col_grey
  )) +
  scale_x_continuous(limits = c(x_min_c, x_max_c)) +
  labs(x = "Share of Female/Other - Male ai_qual_idx gap (%)", y = NULL) +
  theme_pub(8.2) +
  guides(fill = guide_legend(nrow = 1))

fig12 <- (p_a | p_b | p_c) +
  plot_layout(widths = c(0.96, 1.04, 1.18)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(face = "bold", size = 11, color = "#111111"),
      plot.margin = margin(t = 4, r = 6, b = 4, l = 4)
    )
  ) &
  theme(plot.tag = element_text(face = "bold", size = 11, color = "#111111"),
        plot.tag.position = c(0.01, 0.99))

pdf_path <- file.path(fig_dir, "fig12_modH_ldw_transfer_gender.pdf")
png_path <- file.path(fig_dir, "fig12_modH_ldw_transfer_gender.png")

ggsave(pdf_path, fig12, width = 11.8, height = 4.25, units = "in", device = pdf)
ggsave(png_path, fig12, width = 11.8, height = 4.25, units = "in", dpi = 300, bg = "white")
message("Saved ", pdf_path, " and ", png_path)

message(sprintf("\n=== Module H Complete in %.1f seconds ===", (proc.time() - t_start_all)[3]))
