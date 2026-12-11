# Replication Package: Cognitive Augmentation Versus Task Offloading in Adolescent Generative AI Use and Critical Evaluation Worldwide

This repository provides the core statistical analysis code, country-level auxiliary datasets, and derived estimation result tables (CSV) accompanying our study of adolescent generative AI use in OECD PISA 2025, linked with OECD TALIS 2024, OECD PISA 2022/2018, the Anthropic Economic Index (August 2025), and World Bank World Development Indicators (WDI).

## Repository Structure

- `scripts/` — Core statistical R (4.5+) and Python (3.11+) scripts for data construction, Fay-BRR + 10-PV Rubin estimation, Oaxaca-Blinder and Fairlie decompositions, multi-estimator identification (Within-Student FE & Overlap-Weighted AIPW), behavioral log analysis, unconditional quantile regression, and random-effects meta-regression.
- `data/external/` — Clean country-level auxiliary CSVs (TALIS 2024 53-system teacher aggregates, World Bank WDI macro controls, OECD PISA 2022/2018 national benchmarks, Anthropic Economic Index August 2025 country metrics).
- `results/` — Derived statistical estimation CSVs organized by module (`baseline/`, `rq1/`–`rq4/`, `deep_dive/modA/`–`modH/`).

## Official Public Data Sources (Not Redistributed Here)

Large raw OECD SPSS Public Use Files (`.sav`, >1 GB) are not redistributed in this repository and should be downloaded directly from official portals and unpacked into `data/interim/`:

1. **OECD PISA 2025 Public Use Files** (`CY09_MS_STU_PUF.sav`, `CY09_MS_SCH_PUF.sav`, `CY09_MS_TCH_PUF.sav`, `CY09_MS_LDW_20260806.sav`, `CY09_MS_STU_TT_PUF.sav`):  
   https://www.oecd.org/en/about/programmes/pisa/data.html (Report DOI: https://doi.org/10.1787/73451bc5-en)
2. **OECD TALIS 2024 International Database**:  
   https://www.oecd.org/en/data/datasets/talis-2024-database.html (Report DOI: https://doi.org/10.1787/90df6235-en)
3. **OECD PISA 2022 & 2018 National Benchmarks**:  
   https://doi.org/10.1787/53f23881-en and https://ourworldindata.org/grapher/academic-performance
4. **Anthropic Economic Index (`release_2025_09_15`, Aug 4–11, 2025 Claude.ai logs)**:  
   https://huggingface.co/datasets/Anthropic/EconomicIndex
5. **World Bank World Development Indicators (WDI)**:  
   https://data.worldbank.org/ and https://api.worldbank.org/v2/

## Software Requirements

- **R (>= 4.4)**: `haven`, `data.table`, `Matrix`, `dplyr`
- **Python (>= 3.10)**: standard library only (`urllib`, `json`, `csv`)

## Execution Order

1. Verify the statistical engine: `Rscript scripts/test_lib_pisa_stats.R`
2. Fetch/verify macro controls (optional, already included in `data/external/`): `python3 scripts/02_fetch_macro_data.py`
3. Build analytic dataset & baseline:
   - `Rscript scripts/03_build_analytic_dataset.R`
   - `Rscript scripts/04_exploratory_baseline.R`
4. Run core RQ1–RQ4 analyses:
   - `Rscript scripts/05_rq1_equity_decomposition.R`
   - `Rscript scripts/06_rq2_achievement_ldw_fe.R`
   - `Rscript scripts/07_rq3_school_home_moderation.R`
   - `Rscript scripts/08_rq4_talis_pisa_linkage.R`
5. Run deep-dive identification, behavioral log, nonlinear, meta-regression, and cross-dataset modules:
   - `Rscript scripts/14_modA_behavioral_logs.R`
   - `Rscript scripts/15_modB_multi_estimator.R`
   - `Rscript scripts/16_modC_surface_quantile.R`
   - `Rscript scripts/17_modD_78cnt_metareg.R`
   - `Rscript scripts/18_modEF_regimes_lpa_intersectional.R`
   - `python3 scripts/19_modG1_pisa2022_did.py && Rscript scripts/19_modG1_pisa2022_did.R`
   - `python3 scripts/20_modG2_anthropic_triangulation.py && Rscript scripts/20_modG2_anthropic_triangulation.R`
   - `Rscript scripts/21_modH_ldw_transfer_gender.R`
