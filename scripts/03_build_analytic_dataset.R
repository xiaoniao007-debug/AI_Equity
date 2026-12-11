#!/usr/bin/env Rscript
# 03_build_analytic_dataset.R
# Build clean, analysis-ready PISA 2025 data.table (.rds) datasets:
#   - data/processed/pisa2025_analytic.rds (student-level merged with SCH, TCH-school, TALIS 2024, WDI)
#   - data/processed/pisa2025_tch_school.rds (school-level aggregated TCH AI variables, 19 CNTs)

suppressPackageStartupMessages({
  library(haven)
  library(data.table)
})

base_dir <- "."
interim_dir <- file.path(base_dir, "data", "interim")
ext_dir <- file.path(base_dir, "data", "external")
proc_dir <- file.path(base_dir, "data", "processed")
dir.create(proc_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: weighted quantile (exact step function)
w_quantile <- function(x, w, probs) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (sum(ok) < 4) return(rep(NA_real_, length(probs)))
  x <- x[ok]; w <- w[ok]
  ord <- order(x)
  x <- x[ord]; w <- w[ord]
  cw <- cumsum(w) / sum(w)
  sapply(probs, function(p) x[which(cw >= p)[1]])
}

# Helper: strip haven_labelled to clean numeric
to_num <- function(x) as.numeric(haven::zap_labels(x))

message("=== 1. Building school-level TCH AI aggregates (19 CNTs) ===")
tch_cols <- c(
  "CNT", "CNTSCHID", "CNTTCHID",
  "TC045Q23", "TC045Q23DA", "TC045Q23DB", "TC185Q24DA", "TC220Q15DA"
)
tch_raw <- read_sav(file.path(interim_dir, "CY09_MS_TCH_PUF.sav"), col_select = all_of(tch_cols))
tch_dt <- data.table(
  CNT        = as.character(tch_raw$CNT),
  CNTSCHID   = to_num(tch_raw$CNTSCHID),
  CNTTCHID   = to_num(tch_raw$CNTTCHID),
  TC045Q23   = to_num(tch_raw$TC045Q23),
  # TC045Q23DA / DB: 1=Included, 2=Not selected -> recode to 1/0
  tch_ai_init = fifelse(to_num(tch_raw$TC045Q23DA) == 1, 1L,
                fifelse(to_num(tch_raw$TC045Q23DA) == 2, 0L, NA_integer_)),
  tch_ai_pd   = fifelse(to_num(tch_raw$TC045Q23DB) == 1, 1L,
                fifelse(to_num(tch_raw$TC045Q23DB) == 2, 0L, NA_integer_)),
  TC185Q24DA = to_num(tch_raw$TC185Q24DA),
  TC220Q15DA = to_num(tch_raw$TC220Q15DA)
)

tch_school <- tch_dt[!is.na(CNTSCHID), .(
  tch_n                = .N,
  tch_ai_use_mean      = mean(TC220Q15DA, na.rm = TRUE),
  tch_ai_use_wk_pct    = 100 * mean(TC220Q15DA >= 4, na.rm = TRUE),
  tch_ai_use_mo_pct    = 100 * mean(TC220Q15DA >= 3, na.rm = TRUE),
  tch_ai_need_mean     = mean(TC185Q24DA, na.rm = TRUE),
  tch_ai_need_high_pct = 100 * mean(TC185Q24DA >= 3, na.rm = TRUE),
  tch_ai_init_pct      = 100 * mean(tch_ai_init, na.rm = TRUE),
  tch_ai_pd_pct        = 100 * mean(tch_ai_pd, na.rm = TRUE),
  tch_ai_both_pct      = 100 * mean(TC045Q23 == 1, na.rm = TRUE)
), by = .(CNT, CNTSCHID)]

# Replace NaN with NA
for (col in setdiff(names(tch_school), c("CNT", "CNTSCHID", "tch_n"))) {
  set(tch_school, which(is.nan(tch_school[[col]])), col, NA_real_)
}
saveRDS(tch_school, file.path(proc_dir, "pisa2025_tch_school.rds"), compress = "xz")
message(sprintf("  Saved pisa2025_tch_school.rds: %d schools across %d CNTs",
                nrow(tch_school), uniqueN(tch_school$CNT)))
rm(tch_raw, tch_dt); gc()

message("\n=== 2. Reading & cleaning SCH file (90 CNTs) ===")
sc190_cols <- c("SC190Q01JA", "SC190Q02JA", "SC190Q05JA", "SC190Q06JA",
                "SC190Q07JA", "SC190Q08JA", "SC190Q09JA", "SC190Q10JA", "SC190Q11JA")
sch_cols <- c(
  "CNT", "CNTSCHID", "SC265Q13DA", sc190_cols,
  "SC262Q01DA", "DIGPREP", "AVLRSOFT",
  "SC001Q01TA", "SC013Q01TA", "SCHLTYPE",
  "W_NRASCHBWT", "SENSCWT"
)
sch_raw <- read_sav(file.path(interim_dir, "CY09_MS_SCH_PUF.sav"), col_select = all_of(sch_cols))
sch_dt <- data.table(
  CNT         = as.character(sch_raw$CNT),
  CNTSCHID    = to_num(sch_raw$CNTSCHID),
  SC265Q13DA  = to_num(sch_raw$SC265Q13DA),
  # High teacher AI PD: Most (3) or All/nearly all (4)
  sch_ai_pd_high = fifelse(to_num(sch_raw$SC265Q13DA) %in% c(3, 4), 1L,
                   fifelse(to_num(sch_raw$SC265Q13DA) %in% c(1, 2), 0L, NA_integer_)),
  # Any teacher AI PD: Some/Most/All (2,3,4) vs None/hardly any (1)
  sch_ai_pd_any  = fifelse(to_num(sch_raw$SC265Q13DA) %in% c(2, 3, 4), 1L,
                   fifelse(to_num(sch_raw$SC265Q13DA) == 1, 0L, NA_integer_)),
  # SC262Q01DA: 1=Yes, 2=No -> 1/0 (1:1 device)
  sch_1to1_dev   = fifelse(to_num(sch_raw$SC262Q01DA) == 1, 1L,
                   fifelse(to_num(sch_raw$SC262Q01DA) == 2, 0L, NA_integer_)),
  DIGPREP     = to_num(sch_raw$DIGPREP),
  AVLRSOFT    = to_num(sch_raw$AVLRSOFT),
  SC001Q01TA  = to_num(sch_raw$SC001Q01TA),
  SC013Q01TA  = to_num(sch_raw$SC013Q01TA),
  SCHLTYPE    = to_num(sch_raw$SCHLTYPE),
  W_NRASCHBWT = to_num(sch_raw$W_NRASCHBWT),
  SENSCWT     = to_num(sch_raw$SENSCWT)
)

# Recode SC190Q01JA-Q11JA (1=Yes -> 1, 2=No -> 0)
for (col in sc190_cols) {
  v <- to_num(sch_raw[[col]])
  sch_dt[, (col) := fifelse(v == 1, 1L, fifelse(v == 2, 0L, NA_integer_))]
}
sch_dt[, sch_phone_ban := SC190Q02JA]
sch_dt[, sch_written_pol := SC190Q01JA]
# Compute school digital policy index (mean across non-missing SC190 items if >=5 answered, scaled 0-1, plus sum 0-9)
sc190_mat <- as.matrix(sch_dt[, ..sc190_cols])
n_ans_190 <- rowSums(!is.na(sc190_mat))
sch_dt[, sch_dig_policy_idx := ifelse(n_ans_190 >= 5, rowMeans(sc190_mat, na.rm = TRUE), NA_real_)]
sch_dt[, sch_dig_policy_sum := ifelse(n_ans_190 >= 5, rowSums(sc190_mat, na.rm = TRUE), NA_real_)]

# Urbanicity: 1=Rural (<3k), 2-3=Town (3k-100k), 4-6=City (100k+)
sch_dt[, sch_urban := fcase(
  SC001Q01TA == 1, "Rural",
  SC001Q01TA %in% c(2, 3), "Town",
  SC001Q01TA %in% c(4, 5, 6), "City",
  default = NA_character_
)]
sch_dt[, sch_rural := fifelse(SC001Q01TA == 1, 1L, fifelse(SC001Q01TA %in% 2:6, 0L, NA_integer_))]

# Public vs Private: SC013Q01TA (1=Public -> 1, 2=Private -> 0)
sch_dt[, sch_public := fifelse(SC013Q01TA == 1, 1L, fifelse(SC013Q01TA == 2, 0L, NA_integer_))]
# Fallback check from SCHLTYPE (3=Public, 1/2=Private) only stored separately for transparency
sch_dt[, sch_public_from_type := fifelse(SCHLTYPE == 3, 1L, fifelse(SCHLTYPE %in% c(1, 2), 0L, NA_integer_))]

rm(sch_raw, sc190_mat); gc()
message(sprintf("  Cleaned SCH: %d schools across %d CNTs", nrow(sch_dt), uniqueN(sch_dt$CNT)))

message("\n=== 3. Reading & cleaning STU file (90 CNTs, 755,721 students) ===")
st432_cols <- c("ST432Q02DA", "ST432Q03DA", "ST432Q04DA", "ST432Q06DA")
pv_domains <- c("SCIE", "MATH", "READ", "CMPS", "CMOD", "CPRO", "CPPK")
pv_cols <- unlist(lapply(pv_domains, function(d) paste0("PV", 1:10, d)))
rep_wt_cols <- paste0("W_FSTURWT", 1:80)

stu_cols <- c(
  "CNT", "CNTRYID", "CNTSCHID", "CNTSTUID", "SUBNATIO", "OECD", "ADMINMODE",
  "Option_LDW", "Option_ICTQ", "Option_PQ",
  # Student AI & digital
  "ST438Q01DA", "ST438Q02DA", "ST438Q03DA", "ST438Q04DA", "AIUSESCH", "ST436Q16DA",
  "IC170Q10DA", "IC171Q10DA", "IC182Q05DA", "PA205Q13DA",
  # SRL / metacognition
  "SELFREG", "GOALSET", "PERSEV", "CURIO", "COGABIL", "ICTINFO", "ICTREG",
  "ST433Q06DA", st432_cols,
  # Background (use MALE, NOT ST004D01T!)
  "ESCS", "IMMIG", "MALE", "ST022Q01TA",
  # Plausible Values (70 cols)
  pv_cols,
  # Weights (82 cols)
  "W_FSTUWT", "SENWT", rep_wt_cols
)

stu_raw <- read_sav(file.path(interim_dir, "CY09_MS_STU_PUF.sav"), col_select = all_of(stu_cols))

# Convert directly to data.table with clean numeric vectors
dt <- data.table(
  CNT         = as.character(stu_raw$CNT),
  CNTRYID     = to_num(stu_raw$CNTRYID),
  CNTRY_NAME  = as.character(haven::as_factor(stu_raw$CNTRYID)),
  CNTSCHID    = to_num(stu_raw$CNTSCHID),
  CNTSTUID    = to_num(stu_raw$CNTSTUID),
  SUBNATIO    = as.character(stu_raw$SUBNATIO),
  OECD        = as.integer(to_num(stu_raw$OECD)),
  ADMINMODE   = as.character(haven::as_factor(stu_raw$ADMINMODE)),
  Option_LDW  = as.integer(to_num(stu_raw$Option_LDW)),
  Option_ICTQ = as.integer(to_num(stu_raw$Option_ICTQ)),
  Option_PQ   = as.integer(to_num(stu_raw$Option_PQ)),
  # Core AI items (1=Never..5=Every day)
  ST438Q01DA  = to_num(stu_raw$ST438Q01DA),
  ST438Q02DA  = to_num(stu_raw$ST438Q02DA),
  ST438Q03DA  = to_num(stu_raw$ST438Q03DA),
  ST438Q04DA  = to_num(stu_raw$ST438Q04DA),
  AIUSESCH    = to_num(stu_raw$AIUSESCH),
  ST436Q16DA  = to_num(stu_raw$ST436Q16DA),
  # ICTQ AI items (1-5 freq, 6=Not available)
  IC170Q10DA_raw = to_num(stu_raw$IC170Q10DA),
  IC171Q10DA_raw = to_num(stu_raw$IC171Q10DA),
  IC182Q05DA     = to_num(stu_raw$IC182Q05DA),
  # PQ AI item (1-4 ability, 5=Don't know)
  PA205Q13DA_raw = to_num(stu_raw$PA205Q13DA),
  # SRL / metacognition
  SELFREG     = to_num(stu_raw$SELFREG),
  GOALSET     = to_num(stu_raw$GOALSET),
  PERSEV      = to_num(stu_raw$PERSEV),
  CURIO       = to_num(stu_raw$CURIO),
  COGABIL     = to_num(stu_raw$COGABIL),
  ICTINFO     = to_num(stu_raw$ICTINFO),
  ICTREG      = to_num(stu_raw$ICTREG),
  # ST433Q06DA: 1=Strongly agree .. 4=Strongly disagree -> reverse-code (5 - x) so higher = tries hard on own
  ST433Q06DA_rev = 5 - to_num(stu_raw$ST433Q06DA),
  # Background
  ESCS        = to_num(stu_raw$ESCS),
  IMMIG       = as.integer(to_num(stu_raw$IMMIG)),
  MALE        = as.integer(to_num(stu_raw$MALE)),
  LANG_OTHER  = fifelse(to_num(stu_raw$ST022Q01TA) == 2, 1L,
                fifelse(to_num(stu_raw$ST022Q01TA) == 1, 0L, NA_integer_)),
  W_FSTUWT    = to_num(stu_raw$W_FSTUWT),
  SENWT       = to_num(stu_raw$SENWT)
)

# ST432 metacognitive strategy mean (1-4, higher = more frequent)
st432_mat <- cbind(
  to_num(stu_raw$ST432Q02DA),
  to_num(stu_raw$ST432Q03DA),
  to_num(stu_raw$ST432Q04DA),
  to_num(stu_raw$ST432Q06DA)
)
dt[, st432_metacog_mean := ifelse(rowSums(!is.na(st432_mat)) >= 3, rowMeans(st432_mat, na.rm = TRUE), NA_real_)]
rm(st432_mat)

# Add all 70 PVs and 80 replicate weights directly
for (col in c(pv_cols, rep_wt_cols)) {
  set(dt, j = col, value = to_num(stu_raw[[col]]))
}
rm(stu_raw); gc()

message("=== 4. Engineering AI use, quality index, typology, ICT/PQ recodes, and ESCS quartiles ===")
# Weekly+ binary indicators (>= 4 on 1-5 scale)
dt[, `:=`(
  ai_summ_wk     = fifelse(!is.na(ST438Q01DA), as.integer(ST438Q01DA >= 4), NA_integer_),
  ai_research_wk = fifelse(!is.na(ST438Q02DA), as.integer(ST438Q02DA >= 4), NA_integer_),
  ai_draft_wk    = fifelse(!is.na(ST438Q03DA), as.integer(ST438Q03DA >= 4), NA_integer_),
  ai_learn_wk    = fifelse(!is.na(ST438Q04DA), as.integer(ST438Q04DA >= 4), NA_integer_),
  ai_eval_often  = fifelse(!is.na(ST436Q16DA), as.integer(ST436Q16DA >= 3), NA_integer_)
)]

# Any weekly AI use (valid if at least one of ST438Q01-Q04 is non-missing)
n_st438_valid <- (!is.na(dt$ST438Q01DA)) + (!is.na(dt$ST438Q02DA)) + (!is.na(dt$ST438Q03DA)) + (!is.na(dt$ST438Q04DA))
max_st438 <- pmax(dt$ST438Q01DA, dt$ST438Q02DA, dt$ST438Q03DA, dt$ST438Q04DA, na.rm = TRUE)
max_st438[n_st438_valid == 0] <- NA_real_
dt[, ai_any_wk := fifelse(!is.na(max_st438), as.integer(max_st438 >= 4), NA_integer_)]
dt[, ai_any_mo := fifelse(!is.na(max_st438), as.integer(max_st438 >= 3), NA_integer_)]

# Continuous Augmentation-minus-Offloading Quality Index
dt[, ai_offload_mean := 0.5 * (ST438Q03DA + ST438Q01DA)]
dt[, ai_aug_mean     := 0.5 * (ST438Q04DA + ST438Q02DA)]
dt[, ai_qual_idx     := ST438Q04DA - 0.5 * (ST438Q03DA + ST438Q01DA)]

# Mutually exclusive 4-group typology (defined when all 4 ST438 items or Q01/Q03/Q04 are valid)
all3_valid <- !is.na(dt$ai_qual_idx) & !is.na(max_st438)
dt[, ai_typology := fcase(
  !all3_valid,                           NA_character_,
  max_st438 <= 2,                        "Non/Rare",
  ai_qual_idx >= 0.5,                    "Augmentation-Dominant",
  ai_qual_idx <= -0.5,                   "Offloading-Dominant",
  default =                              "Balanced/Heavy"
)]
dt[, ai_is_aug_dom := fifelse(!is.na(ai_typology), as.integer(ai_typology == "Augmentation-Dominant"), NA_integer_)]
dt[, ai_is_off_dom := fifelse(!is.na(ai_typology), as.integer(ai_typology == "Offloading-Dominant"), NA_integer_)]
dt[, ai_is_bal_hvy := fifelse(!is.na(ai_typology), as.integer(ai_typology == "Balanced/Heavy"), NA_integer_)]
dt[, ai_is_nonrare := fifelse(!is.na(ai_typology), as.integer(ai_typology == "Non/Rare"), NA_integer_)]

# ICTQ recodes: 6=Not available -> NA for ordinal frequency, separate availability indicator
dt[, `:=`(
  ic_ai_freq_sch  = fifelse(IC170Q10DA_raw %in% 1:5, IC170Q10DA_raw, NA_real_),
  ic_ai_avail_sch = fifelse(IC170Q10DA_raw %in% 1:5, 1L, fifelse(IC170Q10DA_raw == 6, 0L, NA_integer_)),
  ic_ai_freq_home = fifelse(IC171Q10DA_raw %in% 1:5, IC171Q10DA_raw, NA_real_),
  ic_ai_avail_home = fifelse(IC171Q10DA_raw %in% 1:5, 1L, fifelse(IC171Q10DA_raw == 6, 0L, NA_integer_))
)]

# PQ recode: 5=Don't know -> NA for ordinal ability, separate DK indicator
dt[, `:=`(
  pa_ai_ability = fifelse(PA205Q13DA_raw %in% 1:4, PA205Q13DA_raw, NA_real_),
  pa_ai_dk      = fifelse(PA205Q13DA_raw == 5, 1L, fifelse(PA205Q13DA_raw %in% 1:4, 0L, NA_integer_))
)]

# Immigrant binary flag (1=Immigrant 1st/2nd gen, 0=Native)
dt[, immig_any := fifelse(IMMIG %in% c(2L, 3L), 1L, fifelse(IMMIG == 1L, 0L, NA_integer_))]

# Within-country weighted ESCS quartiles (OECD standard)
dt[, escs_q_cnt := {
  qs <- w_quantile(ESCS, W_FSTUWT, c(0.25, 0.50, 0.75))
  if (any(is.na(qs))) {
    rep(NA_integer_, .N)
  } else {
    fcase(
      is.na(ESCS), NA_integer_,
      ESCS <= qs[1], 1L,
      ESCS <= qs[2], 2L,
      ESCS <= qs[3], 3L,
      default = 4L
    )
  }
}, by = CNT]

# School mean ESCS (weighted by W_FSTUWT within CNT + CNTSCHID, only where CNTSCHID is non-missing)
sch_escs_dt <- dt[!is.na(CNTSCHID) & !is.na(ESCS), .(
  sch_escs = weighted.mean(ESCS, W_FSTUWT, na.rm = TRUE),
  sch_n_stu = .N
), by = .(CNT, CNTSCHID)]
dt <- merge(dt, sch_escs_dt, by = c("CNT", "CNTSCHID"), all.x = TRUE, sort = FALSE)

message("=== 5. Merging SCH, TCH-school, TALIS 2024, and World Bank WDI ===")
# Merge SCH
dt <- merge(dt, sch_dt, by = c("CNT", "CNTSCHID"), all.x = TRUE, sort = FALSE)
# Merge TCH-school
dt <- merge(dt, tch_school, by = c("CNT", "CNTSCHID"), all.x = TRUE, sort = FALSE)

# Mapping key for Kosovo (PISA: KSV -> TALIS/WDI: XKX)
dt[, iso3_merge := fifelse(CNT == "KSV", "XKX", CNT)]

# Merge TALIS 2024 (national systems only, 1-to-1)
talis <- fread(file.path(ext_dir, "talis2024_country_summary.csv"))
talis_nat <- talis[is_subnational == FALSE | is_subnational == 0]
talis_keep <- setdiff(names(talis_nat), c("CNTRY", "is_subnational"))
talis_nat <- talis_nat[, ..talis_keep]
setnames(talis_nat, setdiff(names(talis_nat), "iso3_wdi"),
         paste0("talis_", setdiff(names(talis_nat), "iso3_wdi")))
dt <- merge(dt, talis_nat, by.x = "iso3_merge", by.y = "iso3_wdi", all.x = TRUE, sort = FALSE)

# Merge World Bank WDI (1-to-1)
wdi <- fread(file.path(ext_dir, "worldbank_wdi_macro.csv"))
wdi_keep <- c("iso3", "wb_region", "wb_income_level",
              "gdp_pcap_ppp_const2021", "log_gdp_pcap_ppp_const2021",
              "internet_users_pct", "gov_edu_exp_gdp_pct", "gov_edu_exp_gdp_pct_ext2015",
              "gini_index", "gini_index_ext2015")
wdi_sub <- wdi[, ..wdi_keep]
setnames(wdi_sub, setdiff(names(wdi_sub), "iso3"),
         paste0("wdi_", setdiff(names(wdi_sub), "iso3")))
dt <- merge(dt, wdi_sub, by.x = "iso3_merge", by.y = "iso3", all.x = TRUE, sort = FALSE)

# Clean sample indicators
dt[, `:=`(
  in_cbt_ai_sample  = as.integer(Option_LDW == 1 & !is.na(ai_qual_idx)),
  in_sch_merged     = as.integer(!is.na(CNTSCHID) & !is.na(W_NRASCHBWT)),
  in_talis_sample   = as.integer(!is.na(talis_ai_use_pct)),
  in_wdi_sample     = as.integer(!is.na(wdi_gdp_pcap_ppp_const2021))
)]

setorder(dt, CNT, CNTSCHID, CNTSTUID)

out_path <- file.path(proc_dir, "pisa2025_analytic.rds")
message("Saving pisa2025_analytic.rds (compress='gzip' for fast read/write)...")
saveRDS(dt, out_path, compress = "gzip")

# Summary diagnostics
message("\n=== Analytic Dataset Build Summary ===")
message(sprintf("Rows: %d | Cols: %d | Unique CNT: %d | Unique CNTSTUID: %d",
                nrow(dt), ncol(dt), uniqueN(dt$CNT), uniqueN(dt$CNTSTUID)))
message(sprintf("Valid ai_qual_idx: %d (%.1f%%) across %d CNTs",
                sum(!is.na(dt$ai_qual_idx)), 100 * mean(!is.na(dt$ai_qual_idx)),
                uniqueN(dt[!is.na(ai_qual_idx), CNT])))
message(sprintf("Merged SCH (non-missing W_NRASCHBWT): %d students across %d CNTs",
                sum(dt$in_sch_merged == 1), uniqueN(dt[in_sch_merged == 1, CNT])))
message(sprintf("Merged TCH-school: %d students across %d CNTs",
                sum(!is.na(dt$tch_n)), uniqueN(dt[!is.na(tch_n), CNT])))
message(sprintf("Merged TALIS 2024: %d students across %d CNTs",
                sum(dt$in_talis_sample == 1), uniqueN(dt[in_talis_sample == 1, CNT])))
message(sprintf("Merged WDI macro: %d students across %d CNTs",
                sum(dt$in_wdi_sample == 1), uniqueN(dt[in_wdi_sample == 1, CNT])))
message("4-group AI typology distribution (unweighted):")
print(dt[, .N, by = ai_typology][order(-N)])
message("Done! File size: ", round(file.info(out_path)$size / 1e6, 1), " MB")
