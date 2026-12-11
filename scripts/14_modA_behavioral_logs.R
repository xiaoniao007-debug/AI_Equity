#!/usr/bin/env Rscript
# ==============================================================================
# scripts/14_modA_behavioral_logs.R
# Deep-Dive Module A: Objective Behavioral Process & Timing Logs
#   from PISA 2025 LDW (CY09_MS_LDW_20260806.sav) and STU_TT (CY09_MS_STU_TT_PUF.sav)
#
# Uses:
#   - scripts/lib_pisa_stats.R (exact 10-PV Rubin's Rules + 80 Fay-BRR + SENWT)
#   - data/processed/pisa2025_analytic.rds
#   - data/interim/CY09_MS_LDW_20260806.sav
#   - data/interim/CY09_MS_STU_TT_PUF.sav (encoding = "latin1")
#
# Outputs (outputs/deep_dive/modA/):
#   - modA_trace_audit.csv
#   - modA_fe_behavioral_traces.csv
#   - modA_mediation_10pv.csv
#   - modA_summary.md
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
out_dir  <- file.path(base_dir, "outputs", "deep_dive", "modA")
fig_dir  <- file.path(base_dir, "outputs", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

if (!plot_only) {
source(file.path(base_dir, "scripts", "lib_pisa_stats.R"))

# Helper: fast row-wise median on a numeric matrix with NAs
row_medians_na <- function(M) {
  apply(M, 1L, function(x) {
    v <- x[!is.na(x)]
    if (length(v) == 0L) NA_real_ else stats::median(v)
  })
}

# ==============================================================================
# STEP 1: Extract Student-Level Objective Behavioral Traces from STU_TT
# ==============================================================================
message("=== STEP 1: Reading CY09_MS_STU_TT_PUF.sav (encoding = 'latin1') ===")
t0 <- proc.time()
tt_raw <- read_sav(
  file.path(base_dir, "data", "interim", "CY09_MS_STU_TT_PUF.sav"),
  encoding = "latin1"
)
setDT(tt_raw)
message(sprintf("  Loaded STU_TT: %d rows x %d cols in %.1fs",
                nrow(tt_raw), ncol(tt_raw), (proc.time() - t0)[3]))

# Core Student Questionnaire screen timing columns (EFFORT_TT + ST*_TT; excludes optional IC*_TT)
stu_tt_cols <- c("EFFORT_TT", grep("^ST[0-9]+_TT$", names(tt_raw), value = TRUE))
message(sprintf("  Core Student Questionnaire timing screens: %d", length(stu_tt_cols)))

M_tt <- as.matrix(tt_raw[, ..stu_tt_cols])
storage.mode(M_tt) <- "double"
# Clean PISA special missing codes (>= 1e7) or negative values
M_tt[M_tt < 0 | M_tt >= 1e7] <- NA_real_

# Item-specific international medians (in seconds) across all valid responses
tt_item_med <- apply(M_tt, 2L, stats::median, na.rm = TRUE)
tt_item_n   <- colSums(!is.na(M_tt))

# Eligible screens for Wise & Kong (2005) rapid-responding rule:
# Screens with >= 10,000 valid responses and median >= 10 seconds
# (excludes brief 4-8s single-click demographic screens like grade/birth-month)
elig_rg_idx <- which(tt_item_n >= 10000L & !is.na(tt_item_med) & tt_item_med >= 10)
message(sprintf("  STU_TT screens eligible for rapid-guessing (<5s or <10%% median, med>=10s): %d / %d",
                length(elig_rg_idx), length(stu_tt_cols)))

# Compute Wise & Kong (2005) rapid-guessing indicator on eligible screens
M_tt_elig <- M_tt[, elig_rg_idx, drop = FALSE]
thresh_tt <- pmax(5.0, 0.10 * tt_item_med[elig_rg_idx]) # < 5s OR < 10% of item median
is_valid_tt <- !is.na(M_tt_elig)
is_rg_tt <- is_valid_tt & sweep(M_tt_elig, 2L, thresh_tt, "<")

n_elig_tt <- rowSums(is_valid_tt)
n_rg_tt   <- rowSums(is_rg_tt)

# Median log response time (raw log(sec + 1)) and item-centered log ratio across eligible screens
M_tt_log_raw <- log(M_tt_elig + 1.0)
M_tt_log_rel <- sweep(log(M_tt_elig + 0.5), 2L, log(tt_item_med[elig_rg_idx] + 0.5), "-")

stu_tt_dt <- data.table(
  CNTSTUID_num        = as.numeric(tt_raw$CNTSTUID),
  stu_tt_n_screens    = n_elig_tt,
  stu_rapid_guess_rate = ifelse(n_elig_tt >= 10L, n_rg_tt / n_elig_tt, NA_real_),
  stu_rte             = ifelse(n_elig_tt >= 10L, 1.0 - (n_rg_tt / n_elig_tt), NA_real_),
  stu_med_log_time    = ifelse(n_elig_tt >= 10L, row_medians_na(M_tt_log_raw), NA_real_),
  stu_log_time_rel    = ifelse(n_elig_tt >= 10L, row_medians_na(M_tt_log_rel), NA_real_)
)
rm(tt_raw, M_tt, M_tt_elig, is_valid_tt, is_rg_tt, M_tt_log_raw, M_tt_log_rel)
gc()
message(sprintf("  STU_TT valid traces (n_screens >= 10): %d students", sum(!is.na(stu_tt_dt$stu_rte))))

# ==============================================================================
# STEP 2: Extract Student-Level Objective Cognitive Behavioral Traces from LDW
# ==============================================================================
message("=== STEP 2: Reading CY09_MS_LDW_20260806.sav ===")
t0 <- proc.time()
# Select only CNTSTUID + *S, *TT, *A, *F columns (skipping raw text *R to save RAM)
ldw_hdr <- read_sav(file.path(base_dir, "data", "interim", "CY09_MS_LDW_20260806.sav"), n_max = 5)
all_ldw_nms <- names(ldw_hdr)
s_cols  <- grep("^P1M[0-9]+S$",  all_ldw_nms, value = TRUE)
tt_cols <- grep("^P1M[0-9]+TT$", all_ldw_nms, value = TRUE)
a_cols  <- grep("^P1M[0-9]+A$",  all_ldw_nms, value = TRUE)
f_cols  <- grep("^P1M[0-9]+F$",  all_ldw_nms, value = TRUE)

# Identify Learn/Apply vs Show items from variable labels
tt_lbls <- vapply(tt_cols, function(c) {
  l <- attr(ldw_hdr[[c]], "label"); if (is.null(l)) "" else as.character(l)
}, character(1))
is_la_item <- grepl("Learn|Apply", tt_lbls, ignore.case = TRUE)
message(sprintf("  LDW items: %d total (%d Learn/Apply interactive, %d Show)",
                length(tt_cols), sum(is_la_item), sum(!is_la_item)))

keep_ldw_cols <- c("CNTSTUID", s_cols, tt_cols, a_cols, f_cols)
ldw_raw <- read_sav(
  file.path(base_dir, "data", "interim", "CY09_MS_LDW_20260806.sav"),
  col_select = all_of(keep_ldw_cols)
)
setDT(ldw_raw)
message(sprintf("  Loaded LDW selected cols: %d rows x %d cols in %.1fs",
                nrow(ldw_raw), ncol(ldw_raw), (proc.time() - t0)[3]))

# 2a. LDW Timing (*TT in ms -> seconds)
M_ldw_tt <- as.matrix(ldw_raw[, ..tt_cols])
storage.mode(M_ldw_tt) <- "double"
M_ldw_tt[M_ldw_tt < 0 | M_ldw_tt >= 1e7] <- NA_real_
M_ldw_tt_sec <- M_ldw_tt / 1000.0
rm(M_ldw_tt)

ldw_tt_med <- apply(M_ldw_tt_sec, 2L, stats::median, na.rm = TRUE)
# Wise & Kong (2005): rapid guessing if time < 5 seconds OR time < 10% of item median time
thresh_ldw <- pmax(5.0, 0.10 * ldw_tt_med)
valid_ldw_tt <- !is.na(M_ldw_tt_sec)
rg_ldw_tt <- valid_ldw_tt & sweep(M_ldw_tt_sec, 2L, thresh_ldw, "<")

n_ldw_tt <- rowSums(valid_ldw_tt)
n_ldw_rg <- rowSums(rg_ldw_tt)

# Subset to students with >= 4 LDW items to make row medians fast!
has_ldw <- which(n_ldw_tt >= 4L)
message(sprintf("  Students with >= 4 LDW timed items: %d", length(has_ldw)))

ldw_med_log_time <- rep(NA_real_, nrow(ldw_raw))
ldw_log_time_rel <- rep(NA_real_, nrow(ldw_raw))
ldw_la_log_time_rel <- rep(NA_real_, nrow(ldw_raw))

M_sub_tt <- M_ldw_tt_sec[has_ldw, , drop = FALSE]
ldw_med_log_time[has_ldw] <- row_medians_na(log(M_sub_tt + 1.0))
M_sub_tt_rel <- sweep(log(M_sub_tt + 0.5), 2L, log(ldw_tt_med + 0.5), "-")
ldw_log_time_rel[has_ldw] <- row_medians_na(M_sub_tt_rel)
ldw_la_log_time_rel[has_ldw] <- row_medians_na(M_sub_tt_rel[, is_la_item, drop = FALSE])
rm(M_ldw_tt_sec, valid_ldw_tt, rg_ldw_tt, M_sub_tt, M_sub_tt_rel)
gc()

# 2b. LDW Actions (*A = number of actions/clicks/interactions)
M_ldw_a <- as.matrix(ldw_raw[, ..a_cols])
storage.mode(M_ldw_a) <- "double"
M_ldw_a[M_ldw_a < 0 | M_ldw_a >= 1e7] <- NA_real_
ldw_a_med <- apply(M_ldw_a, 2L, stats::median, na.rm = TRUE)

ldw_med_log_actions <- rep(NA_real_, nrow(ldw_raw))
ldw_log_actions_rel <- rep(NA_real_, nrow(ldw_raw))
ldw_la_log_actions_rel <- rep(NA_real_, nrow(ldw_raw))

M_sub_a <- M_ldw_a[has_ldw, , drop = FALSE]
ldw_med_log_actions[has_ldw] <- row_medians_na(log(M_sub_a + 1.0))
M_sub_a_rel <- sweep(log(M_sub_a + 1.0), 2L, log(ldw_a_med + 1.0), "-")
ldw_log_actions_rel[has_ldw] <- row_medians_na(M_sub_a_rel)
ldw_la_log_actions_rel[has_ldw] <- row_medians_na(M_sub_a_rel[, is_la_item, drop = FALSE])
rm(M_ldw_a, M_sub_a, M_sub_a_rel)
gc()

# 2c. LDW Time to First Action (*F in ms -> seconds, deliberation latency)
M_ldw_f <- as.matrix(ldw_raw[, ..f_cols])
storage.mode(M_ldw_f) <- "double"
M_ldw_f[M_ldw_f < 0 | M_ldw_f >= 1e7] <- NA_real_
M_ldw_f_sec <- M_ldw_f / 1000.0
rm(M_ldw_f)
ldw_f_med <- apply(M_ldw_f_sec, 2L, stats::median, na.rm = TRUE)

ldw_log_first_action_rel <- rep(NA_real_, nrow(ldw_raw))
M_sub_f <- M_ldw_f_sec[has_ldw, , drop = FALSE]
M_sub_f_rel <- sweep(log(M_sub_f + 0.5), 2L, log(ldw_f_med + 0.5), "-")
ldw_log_first_action_rel[has_ldw] <- row_medians_na(M_sub_f_rel)
rm(M_ldw_f_sec, M_sub_f, M_sub_f_rel)
gc()

# 2d. LDW Task Completion & Official Disengagement (*S: 0..5 completed, 9=Disengaged, r=Not reached)
n_ldw_admin <- integer(nrow(ldw_raw))
n_ldw_comp  <- integer(nrow(ldw_raw))
n_ldw_dis   <- integer(nrow(ldw_raw))
n_ldw_nr    <- integer(nrow(ldw_raw))
valid_scores <- c("0", "1", "2", "3", "4", "5")

for (sc in s_cols) {
  v <- as.character(ldw_raw[[sc]])
  is_adm <- !is.na(v) & v != "" & v != "7"
  n_ldw_admin <- n_ldw_admin + as.integer(is_adm)
  n_ldw_comp  <- n_ldw_comp  + as.integer(is_adm & (v %in% valid_scores))
  n_ldw_dis   <- n_ldw_dis   + as.integer(is_adm & (v == "9"))
  n_ldw_nr    <- n_ldw_nr    + as.integer(is_adm & (v == "r"))
}

ldw_dt <- data.table(
  CNTSTUID_num             = as.numeric(ldw_raw$CNTSTUID),
  ldw_n_timed              = n_ldw_tt,
  ldw_n_admin              = n_ldw_admin,
  ldw_rapid_guess_rate     = ifelse(n_ldw_tt >= 4L, n_ldw_rg / n_ldw_tt, NA_real_),
  ldw_rte                  = ifelse(n_ldw_tt >= 4L, 1.0 - (n_ldw_rg / n_ldw_tt), NA_real_),
  ldw_med_log_time         = ldw_med_log_time,
  ldw_log_time_rel         = ldw_log_time_rel,
  ldw_la_log_time_rel      = ldw_la_log_time_rel,
  ldw_med_log_actions      = ldw_med_log_actions,
  ldw_log_actions_rel      = ldw_log_actions_rel,
  ldw_la_log_actions_rel   = ldw_la_log_actions_rel,
  ldw_log_first_action_rel = ldw_log_first_action_rel,
  ldw_completion_rate      = ifelse(n_ldw_admin >= 4L, n_ldw_comp / n_ldw_admin, NA_real_),
  ldw_disengaged_rate      = ifelse(n_ldw_admin >= 4L, n_ldw_dis  / n_ldw_admin, NA_real_),
  ldw_notreached_rate      = ifelse(n_ldw_admin >= 4L, n_ldw_nr   / n_ldw_admin, NA_real_)
)
rm(ldw_raw)
gc()

# ==============================================================================
# STEP 3: Merge onto data/processed/pisa2025_analytic.rds & Save Trace Audit
# ==============================================================================
message("=== STEP 3: Merging Behavioral Traces onto Analytic Dataset ===")
dt <- readRDS(file.path(base_dir, "data", "processed", "pisa2025_analytic.rds"))
setDT(dt)
dt[, CNTSTUID_num := as.numeric(CNTSTUID)]

# Left join STU_TT and LDW traces onto analytic dataset
dt <- merge(dt, stu_tt_dt, by = "CNTSTUID_num", all.x = TRUE, sort = FALSE)
dt <- merge(dt, ldw_dt,    by = "CNTSTUID_num", all.x = TRUE, sort = FALSE)
rm(stu_tt_dt, ldw_dt)
gc()

message(sprintf("  Merged analytic N=%d | STU_TT valid=%d (%d CNTs) | LDW valid=%d (%d CNTs)",
                nrow(dt),
                sum(!is.na(dt$stu_rte)), uniqueN(dt$CNT[!is.na(dt$stu_rte)]),
                sum(!is.na(dt$ldw_rte)), uniqueN(dt$CNT[!is.na(dt$ldw_rte)])))

# Create z-standardized versions of key trace metrics (senate-weighted mean=0, sd=1)
trace_vars <- c(
  "ldw_rte", "ldw_rapid_guess_rate", "ldw_log_time_rel", "ldw_log_actions_rel",
  "ldw_la_log_actions_rel", "ldw_completion_rate", "ldw_disengaged_rate",
  "ldw_log_first_action_rel",
  "stu_rte", "stu_rapid_guess_rate", "stu_log_time_rel"
)

audit_list <- list()
for (tv in trace_vars) {
  v <- dt[[tv]]
  ok <- !is.na(v) & !is.na(dt$W_FSTUWT) & dt$W_FSTUWT > 0 & !is.na(dt$ai_typology)
  sub_a <- dt[ok]
  # Overall senate-weighted mean + Fay-BRR SE
  ov <- pisa_brr_mean(sub_a, y_col = tv, w_col = "W_FSTUWT", senate_cnt_col = "CNT")
  # Weighted SD (for standardization)
  w_sen <- .get_weight_matrices(sub_a, "W_FSTUWT", "W_FSTURWT", 80L, senate_cnt_col = "CNT")$w0
  mu_w <- sum(w_sen * sub_a[[tv]]) / sum(w_sen)
  sd_w <- sqrt(sum(w_sen * (sub_a[[tv]] - mu_w)^2) / sum(w_sen))
  dt[, (paste0("z_", tv)) := (get(tv) - mu_w) / sd_w]

  # By AI typology senate-weighted means + Fay-BRR SEs
  by_typ <- pisa_brr_mean(sub_a, y_col = tv, w_col = "W_FSTUWT", by = "ai_typology", senate_cnt_col = "CNT")
  by_typ[, `:=`(
    metric = tv,
    overall_mean = ov$mean,
    overall_se   = ov$se,
    overall_sd   = sd_w,
    n_cnt        = uniqueN(sub_a$CNT)
  )]
  audit_list[[length(audit_list) + 1L]] <- by_typ
}
audit_dt <- rbindlist(audit_list, use.names = TRUE)
setcolorder(audit_dt, c("metric", "ai_typology", "mean", "se", "ci_low", "ci_high",
                        "n_obs", "n_cnt", "overall_mean", "overall_se", "overall_sd"))
fwrite(audit_dt, file.path(out_dir, "modA_trace_audit.csv"))
message("Saved outputs/deep_dive/modA/modA_trace_audit.csv")

# ==============================================================================
# STEP 4: Within-School FE on Objective Behavioral Trace Outcomes
# ==============================================================================
message("\n=== STEP 4: Within-School FE on Behavioral Traces (80 Fay-BRR + SENWT) ===")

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

# Wrapper supporting both n_pv = 1 (non-PV outcome) and n_pv = 10 (PV outcome OR non-PV outcome with PV{pv}CPPK)
run_modA_fe <- function(dat, outcome, x_cols, fe_col = "CNTSCHID",
                        n_pv = 1L, n_rep = 80L, meta = list()) {
  t0 <- proc.time()
  has_pv_x <- any(grepl("\\{pv\\}", x_cols))
  is_single_y <- (outcome %in% names(dat))

  if (is_single_y && has_pv_x) {
    # Non-PV outcome paired with 10-PV covariate (PV{pv}CPPK): replicate outcome as PV1..PV10 on lightweight copy
    pv_x_cols <- paste0("PV", 1:10, "CPPK")
    needed <- unique(c(outcome, setdiff(x_cols, "PV{pv}CPPK"), pv_x_cols,
                       fe_col, "CNT", "W_FSTUWT", paste0("W_FSTURWT", seq_len(n_rep))))
    tmp <- copy(dat[, ..needed])
    for (m in 1:10) tmp[, (paste0("PV", m, "_TMPY")) := get(outcome)]
    res <- pisa_pv_brr_fe(
      dt = tmp, pv_prefix = "_TMPY", x_cols = x_cols, fe_col = fe_col,
      w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = 10L, n_rep = n_rep, fay = 0.5, senate_cnt_col = "CNT"
    )
    keep <- get_analytic_mask(tmp, "_TMPY", x_cols, fe_col = fe_col, n_pv = 10L)
    n_cnt <- uniqueN(tmp$CNT[keep])
    rm(tmp)
  } else {
    res <- pisa_pv_brr_fe(
      dt = dat, pv_prefix = outcome, x_cols = x_cols, fe_col = fe_col,
      w_col = "W_FSTUWT", rep_prefix = "W_FSTURWT",
      n_pv = n_pv, n_rep = n_rep, fay = 0.5, senate_cnt_col = "CNT"
    )
    keep <- get_analytic_mask(dat, outcome, x_cols, fe_col = fe_col, n_pv = n_pv)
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

# Primary non-redundant behavioral outcomes (z-standardized & rapid_guess_rate = 1 - rte derived exactly!)
fe_outcomes <- c(
  "ldw_rte", "ldw_log_time_rel", "ldw_log_actions_rel",
  "ldw_la_log_actions_rel", "ldw_completion_rate", "ldw_disengaged_rate",
  "ldw_log_first_action_rel",
  "stu_rte", "stu_log_time_rel"
)
cppk_outcomes <- c("ldw_rte", "ldw_log_time_rel", "ldw_log_actions_rel",
                   "ldw_completion_rate", "stu_rte", "stu_log_time_rel")

fe_trace_list <- list()
for (yvar in fe_outcomes) {
  # Spec A: AI typology (ref = Non/Rare) + demographics
  r_a <- run_modA_fe(
    dt, outcome = yvar, x_cols = c(typ_cols, ctrl_cols), n_pv = 1L,
    meta = list(outcome = yvar, spec = "Spec_A_Demo")
  )
  fe_trace_list[[length(fe_trace_list) + 1L]] <- r_a

  # Spec A Contrast: Augmentation-Dominant vs. Offloading-Dominant (ref = Offloading)
  r_ac <- run_modA_fe(
    dt, outcome = yvar, x_cols = c(typ_ref_off, ctrl_cols), n_pv = 1L,
    meta = list(outcome = yvar, spec = "Spec_A_Contrast_AugVsOff")
  )[term == "ai_is_aug_dom"]
  r_ac[, term := "aug_minus_off_contrast"]
  fe_trace_list[[length(fe_trace_list) + 1L]] <- r_ac

  # Spec C: AI typology + demographics + PV1-10CPPK (exact 10-PV Rubin's Rules + 80 Fay-BRR)
  if (yvar %in% cppk_outcomes) {
    r_c <- run_modA_fe(
      dt, outcome = yvar, x_cols = c(typ_cols, ctrl_cols, "PV{pv}CPPK"), n_pv = 10L,
      meta = list(outcome = yvar, spec = "Spec_C_Plus_CPPK")
    )
    fe_trace_list[[length(fe_trace_list) + 1L]] <- r_c

    r_cc <- run_modA_fe(
      dt, outcome = yvar, x_cols = c(typ_ref_off, ctrl_cols, "PV{pv}CPPK"), n_pv = 10L,
      meta = list(outcome = yvar, spec = "Spec_C_Contrast_AugVsOff")
    )[term == "ai_is_aug_dom"]
    r_cc[, term := "aug_minus_off_contrast"]
    fe_trace_list[[length(fe_trace_list) + 1L]] <- r_cc
  }
}

fe_trace_dt <- rbindlist(fe_trace_list, use.names = TRUE, fill = TRUE)

# Append exact algebraic counterparts: rapid_guess_rate = 1 - rte (exact -beta, same se)
# and z-standardized effect sizes (beta / overall_sd, se / overall_sd)
sd_map <- unique(audit_dt[, .(outcome = metric, overall_sd)])
fe_trace_dt <- merge(fe_trace_dt, sd_map, by = "outcome", all.x = TRUE, sort = FALSE)
fe_trace_dt[, `:=`(
  beta_sd = beta / overall_sd,
  se_sd   = se / overall_sd
)]

rg_rows <- copy(fe_trace_dt[outcome %in% c("ldw_rte", "stu_rte")])
rg_rows[, `:=`(
  outcome = ifelse(outcome == "ldw_rte", "ldw_rapid_guess_rate", "stu_rapid_guess_rate"),
  beta    = -beta,
  t       = -t,
  beta_sd = -beta_sd
)]
fe_trace_dt <- rbindlist(list(fe_trace_dt, rg_rows), use.names = TRUE, fill = TRUE)
fwrite(fe_trace_dt, file.path(out_dir, "modA_fe_behavioral_traces.csv"))
message("Saved outputs/deep_dive/modA/modA_fe_behavioral_traces.csv")

# ==============================================================================
# STEP 5: 10-PV + 80-BRR Within-School FE Mediation Check (SCIE, READ, CMPS)
#   Comparing attenuation of Offloading-Dominant penalty & Aug-vs-Off gap by:
#     M0: Base (AI typology + demographics)
#     M1: + SELFREG (self-reported metacognitive / SRL)
#     M2: + Objective Behavioral Traces (stu_rte + ldw_rte + ldw_log_time_rel + ldw_log_actions_rel)
#     M3: + SELFREG + Objective Behavioral Traces
#   Evaluated on EXACT common non-singleton sample per domain (and also Full CBT STU_TT check)
# ==============================================================================
message("\n=== STEP 5: 10-PV + 80-BRR Mediation Analysis (SCIE, READ, CMPS) ===")

obj_ldw_cols <- c("stu_rte", "ldw_rte", "ldw_log_time_rel", "ldw_log_actions_rel")
obj_stu_cols <- c("stu_rte", "stu_log_time_rel")
med_list <- list()

for (dom in c("SCIE", "READ", "CMPS")) {
  # --- A. Exact Common LDW + STU_TT + SELFREG Sample ---
  keep_ldw_med <- get_analytic_mask(
    dt, pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols, "SELFREG", obj_ldw_cols),
    fe_col = "CNTSCHID", n_pv = 10L
  )
  sub_m <- dt[keep_ldw_med]

  specs_ldw <- list(
    M0_Base              = character(0),
    M1_Plus_SELFREG      = c("SELFREG"),
    M2_Plus_ObjTraces    = obj_ldw_cols,
    M3_Plus_Both         = c("SELFREG", obj_ldw_cols)
  )

  for (sp_nm in names(specs_ldw)) {
    add_x <- specs_ldw[[sp_nm]]
    r_ref_nr <- run_modA_fe(
      sub_m, outcome = dom, x_cols = c(typ_cols, ctrl_cols, add_x), n_pv = 10L,
      meta = list(sample_set = "Common_LDW_STUTT_SELFREG", domain = dom, spec = sp_nm)
    )
    r_ref_off <- run_modA_fe(
      sub_m, outcome = dom, x_cols = c(typ_ref_off, ctrl_cols, add_x), n_pv = 10L,
      meta = list(sample_set = "Common_LDW_STUTT_SELFREG", domain = dom, spec = sp_nm)
    )[term == "ai_is_aug_dom"]
    r_ref_off[, term := "aug_minus_off_contrast"]
    med_list[[length(med_list) + 1L]] <- rbindlist(list(r_ref_nr, r_ref_off), use.names = TRUE)
  }
  rm(sub_m)
  gc()

  # --- B. Full CBT Sample (STU_TT + SELFREG, ~550k students) ---
  keep_stu_med <- get_analytic_mask(
    dt, pv_prefix = dom,
    x_cols = c(typ_cols, ctrl_cols, "SELFREG", obj_stu_cols),
    fe_col = "CNTSCHID", n_pv = 10L
  )
  sub_s <- dt[keep_stu_med]

  specs_stu <- list(
    M0_Base              = character(0),
    M1_Plus_SELFREG      = c("SELFREG"),
    M2_Plus_STUTT        = obj_stu_cols,
    M3_Plus_Both         = c("SELFREG", obj_stu_cols)
  )

  for (sp_nm in names(specs_stu)) {
    add_x <- specs_stu[[sp_nm]]
    r_ref_nr <- run_modA_fe(
      sub_s, outcome = dom, x_cols = c(typ_cols, ctrl_cols, add_x), n_pv = 10L,
      meta = list(sample_set = "Full_CBT_STUTT_SELFREG", domain = dom, spec = sp_nm)
    )
    r_ref_off <- run_modA_fe(
      sub_s, outcome = dom, x_cols = c(typ_ref_off, ctrl_cols, add_x), n_pv = 10L,
      meta = list(sample_set = "Full_CBT_STUTT_SELFREG", domain = dom, spec = sp_nm)
    )[term == "ai_is_aug_dom"]
    r_ref_off[, term := "aug_minus_off_contrast"]
    med_list[[length(med_list) + 1L]] <- rbindlist(list(r_ref_nr, r_ref_off), use.names = TRUE)
  }
  rm(sub_s)
  gc()
}

med_dt <- rbindlist(med_list, use.names = TRUE, fill = TRUE)

# Compute exact % attenuation relative to M0_Base within each (sample_set, domain, term)
base_betas <- med_dt[spec == "M0_Base" & term %in% c("ai_is_off_dom", "ai_is_aug_dom", "aug_minus_off_contrast"),
                     .(sample_set, domain, term, beta_m0 = beta)]
med_dt <- merge(med_dt, base_betas, by = c("sample_set", "domain", "term"), all.x = TRUE, sort = FALSE)
med_dt[, pct_attenuation := ifelse(!is.na(beta_m0) & abs(beta_m0) > 1e-9,
                                   100.0 * (1.0 - beta / beta_m0), NA_real_)]

fwrite(med_dt, file.path(out_dir, "modA_mediation_10pv.csv"))
message("Saved outputs/deep_dive/modA/modA_mediation_10pv.csv")
} # end if (!plot_only)

# ==============================================================================
# STEP 6: Publication Figure 5 (outputs/figures/fig5_modA_behavioral_traces)
#   3 panels (a-c), no internal subplot titles, external bold lowercase tags,
#   Okabe-Ito palette, base device = pdf + 300 DPI png
# ==============================================================================
message("\n=== STEP 6: Rendering Publication Figure 5 ===")

fe_dt  <- fread(file.path(out_dir, "modA_fe_behavioral_traces.csv"))
med_dt <- fread(file.path(out_dir, "modA_mediation_10pv.csv"))

col_blue   <- "#0072B2"
col_verm   <- "#D55E00"
col_green  <- "#009E73"
col_orange <- "#E69F00"
col_purple <- "#CC79A7"
col_grey   <- "#4D4D4D"

theme_pub <- function(base_size = 8.4) {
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

# --- Panel a: Augmentation minus Offloading Contrast across Objective Behavioral Traces (SD units) ---
trace_order <- c(
  "stu_log_time_rel",
  "stu_rte",
  "ldw_la_log_actions_rel",
  "ldw_log_time_rel",
  "ldw_rte",
  "ldw_completion_rate"
)
trace_labels <- c(
  stu_log_time_rel       = "Survey log time\n(STU_TT)",
  stu_rte                = "Survey effort\n(STU_TT RTE)",
  ldw_la_log_actions_rel = "Interactive actions\n(LDW Learn/Apply)",
  ldw_log_time_rel       = "Exploration time\n(LDW log rel.)",
  ldw_rte                = "Cognitive effort\n(LDW RTE)",
  ldw_completion_rate    = "Task completion\n(LDW scored)"
)

pa_dt <- fe_dt[
  outcome %in% trace_order &
    spec %in% c("Spec_A_Contrast_AugVsOff", "Spec_C_Contrast_AugVsOff") &
    term == "aug_minus_off_contrast"
]
pa_dt[, `:=`(
  y_lab = factor(trace_labels[outcome], levels = rev(unname(trace_labels[trace_order]))),
  model = factor(
    ifelse(spec == "Spec_A_Contrast_AugVsOff", "School FE + Demo", "School FE + Demo + CPPK"),
    levels = c("School FE + Demo", "School FE + Demo + CPPK")
  ),
  ci_lo = beta_sd - 1.96 * se_sd,
  ci_hi = beta_sd + 1.96 * se_sd
)]

p_a <- ggplot(pa_dt, aes(x = beta_sd, y = y_lab, color = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.42) +
  geom_hline(yintercept = 4.5, linetype = "dotted", color = "#999999", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi),
                orientation = "y", width = 0.22, linewidth = 0.55,
                position = position_dodge(width = 0.48)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.48)) +
  scale_color_manual(values = c(
    "School FE + Demo"        = col_blue,
    "School FE + Demo + CPPK" = col_green
  )) +
  scale_shape_manual(values = c(
    "School FE + Demo"        = 16,
    "School FE + Demo + CPPK" = 18
  )) +
  scale_x_continuous(limits = c(-0.02, 0.17), breaks = seq(0, 0.16, 0.04)) +
  labs(x = "Augmentation minus Offloading gap (SD, 95% CI)", y = NULL) +
  theme_pub(8.2) +
  guides(color = guide_legend(nrow = 2))

# --- Panel b: AI Typology Profiles vs. Non/Rare on Key Objective Traces (SD units) ---
pb_outcomes <- c("stu_log_time_rel", "stu_rte", "ldw_log_time_rel", "ldw_rte")
pb_labels <- c(
  stu_log_time_rel = "Survey log time\n(STU_TT)",
  stu_rte          = "Survey effort\n(STU_TT RTE)",
  ldw_log_time_rel = "Exploration time\n(LDW log rel.)",
  ldw_rte          = "Cognitive effort\n(LDW RTE)"
)

pb_dt <- fe_dt[
  outcome %in% pb_outcomes &
    spec == "Spec_A_Demo" &
    term %in% c("ai_is_aug_dom", "ai_is_bal_hvy", "ai_is_off_dom")
]
pb_dt[, `:=`(
  y_lab = factor(pb_labels[outcome], levels = rev(unname(pb_labels[pb_outcomes]))),
  grp = factor(
    fcase(
      term == "ai_is_aug_dom", "Augmentation-dom.",
      term == "ai_is_bal_hvy", "Balanced / heavy",
      term == "ai_is_off_dom", "Offloading-dom."
    ),
    levels = c("Augmentation-dom.", "Balanced / heavy", "Offloading-dom.")
  ),
  ci_lo = beta_sd - 1.96 * se_sd,
  ci_hi = beta_sd + 1.96 * se_sd
)]

p_b <- ggplot(pb_dt, aes(x = beta_sd, y = y_lab, color = grp, shape = grp)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.42) +
  geom_hline(yintercept = 2.5, linetype = "dotted", color = "#999999", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi),
                orientation = "y", width = 0.22, linewidth = 0.55,
                position = position_dodge(width = 0.54)) +
  geom_point(size = 2.1, position = position_dodge(width = 0.54)) +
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
  scale_x_continuous(limits = c(-0.11, 0.14), breaks = seq(-0.10, 0.10, 0.05)) +
  labs(x = "Within-school FE gap vs. Non/Rare (SD, 95% CI)", y = NULL) +
  theme_pub(8.2) +
  guides(color = guide_legend(nrow = 2))

# --- Panel c: 10-PV Within-School FE Mediation Attenuation of Aug-minus-Off Gap ---
pc_dt <- med_dt[
  sample_set == "Common_LDW_STUTT_SELFREG" &
    term == "aug_minus_off_contrast" &
    spec %in% c("M1_Plus_SELFREG", "M2_Plus_ObjTraces", "M3_Plus_Both")
]
pc_dt[, `:=`(
  dom_f = factor(
    fcase(
      domain == "SCIE", "Science\n(SCIE)",
      domain == "READ", "Reading\n(READ)",
      domain == "CMPS", "LDW Prob. Solv.\n(CMPS)"
    ),
    levels = c("Science\n(SCIE)", "Reading\n(READ)", "LDW Prob. Solv.\n(CMPS)")
  ),
  med_f = factor(
    fcase(
      spec == "M1_Plus_SELFREG",   "+ Self-reported SRL",
      spec == "M2_Plus_ObjTraces", "+ Objective logs only",
      spec == "M3_Plus_Both",      "+ SRL & objective logs"
    ),
    levels = c("+ Self-reported SRL", "+ Objective logs only", "+ SRL & objective logs")
  ),
  lbl = sprintf("%.1f%%", pct_attenuation)
)]

p_c <- ggplot(pc_dt, aes(x = dom_f, y = pct_attenuation, fill = med_f)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.62, color = NA) +
  geom_text(aes(label = lbl),
            position = position_dodge(width = 0.78),
            vjust = -0.45, size = 2.35, color = "#222222", fontface = "bold") +
  scale_fill_manual(values = c(
    "+ Self-reported SRL"    = col_orange,
    "+ Objective logs only"  = col_blue,
    "+ SRL & objective logs" = col_green
  )) +
  scale_y_continuous(limits = c(0, 56), breaks = seq(0, 50, 10),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Attenuation of Aug - Off gap (%)") +
  theme_pub(8.2) +
  guides(fill = guide_legend(nrow = 2))

fig5 <- (p_a | p_b | p_c) +
  plot_layout(widths = c(1.06, 1.00, 1.14)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(face = "bold", size = 11, color = "#111111"),
      plot.margin = margin(t = 4, r = 6, b = 4, l = 4)
    )
  ) &
  theme(plot.tag = element_text(face = "bold", size = 11, color = "#111111"),
        plot.tag.position = c(0.01, 0.99))

pdf_path <- file.path(fig_dir, "fig5_modA_behavioral_traces.pdf")
png_path <- file.path(fig_dir, "fig5_modA_behavioral_traces.png")

ggsave(pdf_path, fig5, width = 11.4, height = 4.15, units = "in", device = pdf)
ggsave(png_path, fig5, width = 11.4, height = 4.15, units = "in", dpi = 300, bg = "white")
message("Saved ", pdf_path, " and ", png_path)

message(sprintf("\n=== Module A Complete in %.1f seconds ===", (proc.time() - t_start_all)[3]))
