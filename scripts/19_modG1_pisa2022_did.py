#!/usr/bin/env python3
"""
19_modG1_pisa2022_did.py

Downloads official OECD PISA 2022 (and 2018 pre-trend) country-level mean scores
for Science, Reading, and Mathematics from Our World in Data's official OECD PISA
mirror, maps entity codes cleanly to PISA 2025 CNT codes, and writes
data/external/pisa2022_country_summary.csv.

Pure Python 3 standard library only.
"""

from __future__ import annotations

import csv
import io
import urllib.request
from pathlib import Path

ROOT = Path(".")
OUT_CSV = ROOT / "data" / "external" / "pisa2022_country_summary.csv"
PISA25_CSV = ROOT / "outputs" / "baseline" / "country_ai_summary.csv"

OWID_URLS = {
    "scie": "https://ourworldindata.org/grapher/academic-performance.csv?sex=both&subject=science",
    "read": "https://ourworldindata.org/grapher/academic-performance.csv?sex=both&subject=reading",
    "math": "https://ourworldindata.org/grapher/academic-performance.csv?sex=both&subject=mathematics",
}

# Explicit mapping from OWID Code/Entity to PISA 2025 CNT codes where they differ
CODE_TO_CNT = {
    "OWID_KOS": "KSV",
    "TWN": "TAP",
}

ENTITY_TO_CNT = {
    "Kosovo": "KSV",
    "Taiwan": "TAP",
    "Chinese Taipei": "TAP",
    "Hong Kong": "HKG",
    "Macao": "MAC",
    "Palestine": "PSE",
    "Palestinian territories": "PSE",
    "Baku (Azerbaijan)": "AZE",
    "Ukrainian regions (18 of 27)": "QUA",
}


def fetch_owid_csv(url: str) -> list[dict[str, str]]:
    req = urllib.request.Request(url, headers={"User-Agent": "PISA2025-Student-AI-Equity/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        text = resp.read().decode("utf-8")
    return list(csv.DictReader(io.StringIO(text)))


def main() -> None:
    pisa25_cnts = set()
    with PISA25_CSV.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            pisa25_cnts.add(r["CNT"].strip())

    records: dict[str, dict[str, str]] = {}

    for dom, url in OWID_URLS.items():
        rows = fetch_owid_csv(url)
        val_col = list(rows[0].keys())[3]
        for r in rows:
            yr = r["Year"].strip()
            if yr not in ("2022", "2018"):
                continue
            ent = r["Entity"].strip()
            code = r["Code"].strip()
            val = r[val_col].strip()
            if not val:
                continue
            cnt = CODE_TO_CNT.get(code, ENTITY_TO_CNT.get(ent, code))
            if not cnt:
                continue
            key = cnt
            if key not in records:
                records[key] = {
                    "CNT": cnt,
                    "owid_entity": ent,
                    "owid_code": code,
                    "pisa2022_scie": "",
                    "pisa2022_read": "",
                    "pisa2022_math": "",
                    "pisa2018_scie": "",
                    "pisa2018_read": "",
                    "pisa2018_math": "",
                    "source": "OECD PISA 2022 Results (Vol. I) via OWID academic-performance",
                }
            records[key][f"pisa{yr}_{dom}"] = f"{float(val):.4f}"

    # Keep rows that have PISA 2022 scores
    out_rows = [r for r in records.values() if r["pisa2022_scie"] or r["pisa2022_math"] or r["pisa2022_read"]]
    out_rows.sort(key=lambda r: (r["CNT"] == "", r["CNT"], r["owid_entity"]))

    fieldnames = [
        "CNT", "owid_entity", "owid_code",
        "pisa2022_scie", "pisa2022_read", "pisa2022_math",
        "pisa2018_scie", "pisa2018_read", "pisa2018_math",
        "source",
    ]
    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(out_rows)

    matched = sorted(r["CNT"] for r in out_rows if r["CNT"] in pisa25_cnts)
    unmatched_22 = [(r["CNT"], r["owid_entity"]) for r in out_rows if r["CNT"] not in pisa25_cnts]
    unmatched_25 = sorted(pisa25_cnts - set(matched))
    print(f"[PISA 2022] Saved {len(out_rows)} economies to {OUT_CSV}")
    print(f"[Overlap] Matched with PISA 2025 CBT-84: {len(matched)} economies")
    print(f"  In PISA 2022 but not CBT-84 ({len(unmatched_22)}): {unmatched_22}")
    print(f"  In CBT-84 but not PISA 2022 ({len(unmatched_25)}): {unmatched_25}")


if __name__ == "__main__":
    main()
