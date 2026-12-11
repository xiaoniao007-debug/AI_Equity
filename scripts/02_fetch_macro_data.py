#!/usr/bin/env python3
"""
02_fetch_macro_data.py

Prepares Level-3 external datasets for PISA 2025 Student AI Equity (RQ4 & multilevel models):
1. Extracts the deduplicated 53-system TALIS 2024 ISCED 2 teacher AI summary table
   (read-only from data/external/submission_EAIT/06_Replication_Package/)
   into data/external/talis2024_country_summary.csv.
2. Fetches World Bank WDI country-level macro indicators (latest non-null in 2022-2025;
   plus optional fallback year diagnostics) via the official World Bank REST API v2
   into data/external/worldbank_wdi_macro.csv.

Uses Python 3 standard library only (urllib.request, json, csv, math, pathlib).
"""

from __future__ import annotations

import csv
import json
import math
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(".")
OUT_DIR = ROOT / "data" / "external"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TALIS_SRC = Path(
    "data/external/submission_EAIT/"
    "06_Replication_Package/tables/sys53_with_attitudes_and_opt_nonadopters.csv"
)
TALIS_OUT = OUT_DIR / "talis2024_country_summary.csv"
WDI_OUT = OUT_DIR / "worldbank_wdi_macro.csv"

WB_BASE = "https://api.worldbank.org/v2"
DATE_RANGE = "2022:2025"
EXT_DATE_RANGE = "2015:2025"

INDICATORS = [
    ("NY.GDP.PCAP.PP.KD", "gdp_pcap_ppp_const2021"),
    ("NY.GDP.PCAP.PP.CD", "gdp_pcap_ppp_curr"),
    ("IT.NET.USER.ZS", "internet_users_pct"),
    ("SE.XPD.TOTL.GD.ZS", "gov_edu_exp_gdp_pct"),
    ("SI.POV.GINI", "gini_index"),
]

EXT_FALLBACK_INDICATORS = [
    ("SE.XPD.TOTL.GD.ZS", "gov_edu_exp_gdp_pct_ext2015"),
    ("SI.POV.GINI", "gini_index_ext2015"),
]

SUBNATIONAL_TALIS = {"CAB", "CSH"}


def http_get_json(url: str, retries: int = 3, timeout: int = 30):
    headers = {"User-Agent": "PISA2025-Student-AI-Equity-Research/1.0"}
    last_err = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def build_talis2024_summary() -> list[dict[str, str]]:
    if not TALIS_SRC.exists():
        raise FileNotFoundError(f"Read-only TALIS source not found: {TALIS_SRC}")

    keep_cols = [
        "CNTRY",
        "iso3_wdi",
        "is_subnational",
        "n_teachers",
        "n_schools",
        "n_valid_ai",
        "ai_use_pct",
        "ai_use_se",
        "ai_pl_pct",
        "ai_pl_se",
        "ai_pl_elig_pct",
        "ai_need_pct",
        "bar_infra_pct",
        "bar_infra_se",
        "bar_skill_pct",
        "bar_skill_se",
        "bar_ban_pct",
        "paired_si_pp",
        "paired_si_se",
        "n_nonuser_paired",
        "pos_belief_mean",
        "risk_belief_mean",
        "opt_nonadopter_pct",
        "n_att",
    ]

    rows: list[dict[str, str]] = []
    with TALIS_SRC.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            cnt = row["CNTRY"].strip()
            out_row = {k: row.get(k, "") for k in keep_cols if k != "is_subnational"}
            out_row["is_subnational"] = "1" if cnt in SUBNATIONAL_TALIS else "0"
            rows.append(out_row)

    rows.sort(key=lambda r: r["CNTRY"])
    with TALIS_OUT.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keep_cols)
        writer.writeheader()
        writer.writerows(rows)

    print(f"[TALIS 2024] Wrote {len(rows)} systems to {TALIS_OUT}")
    return rows


def fetch_wb_countries() -> dict[str, dict[str, str]]:
    url = f"{WB_BASE}/country?format=json&per_page=400"
    payload = http_get_json(url)
    meta, records = payload[0], payload[1]
    if meta.get("pages", 1) > 1:
        for page in range(2, meta["pages"] + 1):
            p = http_get_json(f"{url}&page={page}")
            records.extend(p[1])

    countries: dict[str, dict[str, str]] = {}
    for rec in records:
        region_id = (rec.get("region") or {}).get("id", "")
        if region_id == "NA":
            # Exclude World Bank regional/income aggregates
            continue
        iso3 = (rec.get("id") or "").strip().upper()
        if len(iso3) != 3:
            continue
        countries[iso3] = {
            "iso3": iso3,
            "country_name": (rec.get("name") or "").strip(),
            "wb_region": ((rec.get("region") or {}).get("value") or "").strip(),
            "wb_income_level": ((rec.get("incomeLevel") or {}).get("value") or "").strip(),
        }
    print(f"[WDI] Loaded {len(countries)} sovereign/economy entries (aggregates excluded)")
    return countries


def fetch_wdi_indicator_latest(
    indicator_code: str, date_range: str = DATE_RANGE
) -> dict[str, tuple[float, int]]:
    base_url = (
        f"{WB_BASE}/country/all/indicator/{indicator_code}"
        f"?format=json&date={date_range}&per_page=10000"
    )
    payload = http_get_json(base_url, timeout=45)
    meta, records = payload[0], payload[1] or []
    total_pages = int(meta.get("pages", 1))
    for page in range(2, total_pages + 1):
        p = http_get_json(f"{base_url}&page={page}", timeout=45)
        records.extend(p[1] or [])

    latest: dict[str, tuple[float, int]] = {}
    for rec in records:
        val = rec.get("value")
        iso3 = (rec.get("countryiso3code") or "").strip().upper()
        date_str = str(rec.get("date") or "").strip()
        if val is None or len(iso3) != 3 or not date_str.isdigit():
            continue
        year = int(date_str)
        fval = float(val)
        if iso3 not in latest or year > latest[iso3][1]:
            latest[iso3] = (fval, year)
    return latest


def build_wdi_macro() -> list[dict[str, str]]:
    countries = fetch_wb_countries()
    ind_results: dict[str, dict[str, tuple[float, int]]] = {}
    for code, col in INDICATORS:
        data = fetch_wdi_indicator_latest(code, DATE_RANGE)
        ind_results[col] = data
        n_cov = sum(1 for iso3 in countries if iso3 in data)
        print(f"[WDI] {code} ({col}): {n_cov}/{len(countries)} economies with 2022-2025 data")

    for code, col in EXT_FALLBACK_INDICATORS:
        data = fetch_wdi_indicator_latest(code, EXT_DATE_RANGE)
        ind_results[col] = data
        n_cov = sum(1 for iso3 in countries if iso3 in data)
        print(f"[WDI] {code} ({col}): {n_cov}/{len(countries)} economies with 2015-2025 data")

    all_cols = [col for _, col in INDICATORS] + [col for _, col in EXT_FALLBACK_INDICATORS]
    fieldnames = ["iso3", "country_name", "wb_region", "wb_income_level"]
    for col in all_cols:
        fieldnames.extend([col, f"{col}_year"])
    fieldnames.append("log_gdp_pcap_ppp_const2021")

    rows: list[dict[str, str]] = []
    for iso3 in sorted(countries.keys()):
        row: dict[str, str] = dict(countries[iso3])
        for col in all_cols:
            entry = ind_results[col].get(iso3)
            if entry is not None:
                row[col] = f"{entry[0]:.6f}".rstrip("0").rstrip(".")
                row[f"{col}_year"] = str(entry[1])
            else:
                row[col] = ""
                row[f"{col}_year"] = ""
        gdp_const = ind_results["gdp_pcap_ppp_const2021"].get(iso3)
        if gdp_const is not None and gdp_const[0] > 0:
            row["log_gdp_pcap_ppp_const2021"] = f"{math.log(gdp_const[0]):.6f}"
        else:
            row["log_gdp_pcap_ppp_const2021"] = ""
        rows.append(row)

    with WDI_OUT.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"[WDI] Wrote {len(rows)} economies to {WDI_OUT}")
    return rows


def main() -> None:
    talis_rows = build_talis2024_summary()
    wdi_rows = build_wdi_macro()

    # Cross-check TALIS iso3_wdi coverage in WDI
    wdi_by_iso3 = {r["iso3"]: r for r in wdi_rows}
    talis_isos = sorted({r["iso3_wdi"] for r in talis_rows})
    print("\n[Cross-check] WDI coverage among 53 TALIS systems:")
    for _, col in INDICATORS + EXT_FALLBACK_INDICATORS:
        n_ok = sum(1 for iso in talis_isos if iso in wdi_by_iso3 and wdi_by_iso3[iso][col] != "")
        missing = [iso for iso in talis_isos if iso not in wdi_by_iso3 or wdi_by_iso3[iso][col] == ""]
        print(f"  {col}: {n_ok}/{len(talis_isos)} | missing: {missing}")


if __name__ == "__main__":
    main()
