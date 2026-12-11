#!/usr/bin/env python3
"""
20_modG2_anthropic_triangulation.py
Downloads official Anthropic Economic Index (Release 2025-09-15; Claude.ai logs 2025-08-04 to 2025-08-11)
from Hugging Face (Anthropic/EconomicIndex) and builds a clean 1-row-per-country summary CSV:
  data/external/anthropic_economic_index_country_2025_08.csv
"""

import csv
import math
import os
import urllib.request
from collections import defaultdict

BASE_DIR = "."
EXT_DIR = os.path.join(BASE_DIR, "data", "external")
os.makedirs(EXT_DIR, exist_ok=True)

HF_BASE = "https://huggingface.co/datasets/Anthropic/EconomicIndex/resolve/main/"
RAW_FILE = os.path.join(EXT_DIR, "anthropic_economic_index_2025_08_raw.csv")
OUT_FILE = os.path.join(EXT_DIR, "anthropic_economic_index_country_2025_08.csv")

if not os.path.exists(RAW_FILE):
    url = HF_BASE + "release_2025_09_15/data/output/aei_enriched_claude_ai_2025-08-04_to_2025-08-11.csv"
    print(f"Downloading {url} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=90) as resp, open(RAW_FILE, "wb") as f:
        f.write(resp.read())
    print("Saved:", RAW_FILE)

# Aggregate country-level metrics
countries = defaultdict(dict)
collab_clusters = set()

with open(RAW_FILE, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    for row in reader:
        if row.get("geography") != "country":
            continue
        iso3 = row["geo_id"].strip()
        rec = countries[iso3]
        rec["iso3"] = iso3
        if row.get("geo_name"):
            rec["geo_name"] = row["geo_name"].strip()

        facet = row["facet"]
        var = row["variable"]
        cl = (row.get("cluster_name") or "").strip().lower()
        val_str = row.get("value", "")
        try:
            val = float(val_str)
        except ValueError:
            val = None

        if facet == "country":
            if var in (
                "gdp_per_working_age_capita",
                "usage_count",
                "usage_pct",
                "usage_per_capita",
                "usage_per_capita_index",
                "working_age_pop",
            ):
                rec[f"aei_{var}"] = val
            elif var == "usage_tier":
                rec["aei_usage_tier"] = row.get("cluster_name", "").strip()
        elif facet == "collaboration_automation_augmentation":
            if var in ("augmentation_pct", "automation_pct"):
                rec[f"aei_{var}"] = val
        elif facet == "collaboration" and var == "collaboration_pct":
            collab_clusters.add(cl)
            key = "aei_collab_" + cl.replace(" ", "_") + "_pct"
            rec[key] = val

print("Collaboration clusters found:", sorted(collab_clusters))

fieldnames = [
    "iso3",
    "geo_name",
    "aei_usage_tier",
    "aei_usage_count",
    "aei_usage_pct",
    "aei_usage_per_capita",
    "aei_usage_per_capita_index",
    "aei_log_aaui",
    "aei_working_age_pop",
    "aei_gdp_per_working_age_capita",
    "aei_augmentation_pct",
    "aei_automation_pct",
    "aei_aug_minus_auto_pp",
    "aei_aug_share_of_classified",
    "aei_collab_directive_pct",
    "aei_collab_feedback_loop_pct",
    "aei_collab_learning_pct",
    "aei_collab_task_iteration_pct",
    "aei_collab_validation_pct",
]

rows_out = []
for iso3 in sorted(countries.keys()):
    rec = countries[iso3]
    aaui = rec.get("aei_usage_per_capita_index")
    rec["aei_log_aaui"] = math.log(aaui) if (aaui is not None and aaui > 0) else ""
    aug = rec.get("aei_augmentation_pct")
    auto = rec.get("aei_automation_pct")
    if aug is not None and auto is not None:
        rec["aei_aug_minus_auto_pp"] = aug - auto
        tot = aug + auto
        rec["aei_aug_share_of_classified"] = (100.0 * aug / tot) if tot > 0 else ""
    else:
        rec["aei_aug_minus_auto_pp"] = ""
        rec["aei_aug_share_of_classified"] = ""
    rows_out.append({k: rec.get(k, "") for k in fieldnames})

with open(OUT_FILE, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(rows_out)

n_aug = sum(1 for r in rows_out if r["aei_augmentation_pct"] != "")
n_aaui = sum(1 for r in rows_out if r["aei_usage_per_capita_index"] not in ("", 0.0))
print(f"Saved {OUT_FILE}: {len(rows_out)} countries ({n_aug} with aug/auto splits, {n_aaui} with AAUI > 0)")

# Check overlap with PISA 2025 CBT-84
pisa_path = os.path.join(BASE_DIR, "outputs", "baseline", "country_ai_summary.csv")
with open(pisa_path, newline="", encoding="utf-8") as f:
    pisa_cnts = [r["CNT"] for r in csv.DictReader(f)]

iso_map = {"KSV": "XKX", "TAP": "TWN", "QCI": "CHN", "QUA": "UKR"}
matched_all = []
matched_aug = []
unmatched = []
aei_by_iso = {r["iso3"]: r for r in rows_out}
for c in pisa_cnts:
    iso = iso_map.get(c, c)
    if iso in aei_by_iso:
        matched_all.append((c, iso))
        if aei_by_iso[iso]["aei_augmentation_pct"] != "":
            matched_aug.append((c, iso))
    else:
        unmatched.append((c, iso))

print(f"PISA CBT-84 overlap: {len(matched_all)}/84 in AEI, {len(matched_aug)}/84 with non-missing aug/auto splits")
print("Unmatched:", unmatched)
