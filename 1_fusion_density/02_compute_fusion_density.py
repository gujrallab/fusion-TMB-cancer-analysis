#!/usr/bin/env python3
"""
Integrate Mitelman-derived fusion counts with FHCC cohort and St. Jude cohort
data, merge with SEER incidence rates, and compute age-adjusted fusion density.

Source hierarchy (no pooling across sources):
  1. Mitelman Database  → denominator: SEER age-adjusted annual US cases
  2. St. Jude cohort    → denominator: cohort sample count (7 pediatric types)
  3. FHCC cohort        → denominator: cohort sample count (14 rare types)

Inputs (from ../data/):
  seer_incidence.csv           -- SEER age-adjusted incidence + annual US cases
  age_by_category.csv          -- median age at diagnosis per category
  fhcc_fusion_counts.csv       -- FHCC TRACER cohort fusion counts (pre-computed)
  stjude_fusion_rates.csv      -- St. Jude cohort fusion rates (pre-computed)

Requires in this directory (output of 01_map_mitelman.py):
  mitelman_fusion_counts.csv

Output:
  fusion_density_table.csv     -- one row per cancer category with fusion density,
                                  incidence, rarity tier, age, and age-adjusted residual
"""

import csv
import math
from pathlib import Path

HERE     = Path(__file__).parent
DATA     = HERE.parent / "data"
FIGURES  = HERE.parent / "figures"
FIGURES.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# Load SEER incidence
# ---------------------------------------------------------------------------
seer = {}
with open(DATA / "seer_incidence.csv", newline="") as f:
    for row in csv.DictReader(f):
        cat = row["Category"].strip()
        annual = row.get("Annual_Cases_US") or row.get("Annual_Cases_US/No_of_samples_cohort", "")
        seer[cat] = {
            "Annual_Cases_US":        float(annual),
            "Incidence_Rate_per_100k": float(row["Incidence_Rate_per_100k"]),
        }

# ---------------------------------------------------------------------------
# Load age at diagnosis
# ---------------------------------------------------------------------------
age_map = {}
with open(DATA / "age_by_category.csv", newline="") as f:
    for row in csv.DictReader(f):
        age_map[row["Category"].strip()] = float(row["Median_Age"])

# ---------------------------------------------------------------------------
# Load fusion counts (Mitelman DB counts from previous step)
# ---------------------------------------------------------------------------
mitelman_counts = {}
mitelman_path = HERE / "mitelman_fusion_counts.csv"
if not mitelman_path.exists():
    raise FileNotFoundError("Run 01_map_mitelman.py first to generate mitelman_fusion_counts.csv")
with open(mitelman_path, newline="") as f:
    for row in csv.DictReader(f):
        mitelman_counts[row["Category"].strip()] = int(row["Fusion_Event_Count"])

# ---------------------------------------------------------------------------
# Load FHCC and St. Jude pre-computed counts
# (raw RNA-seq data are available on request per the manuscript)
# ---------------------------------------------------------------------------
FHCC_CATEGORIES = {
    "Adenoid Cystic Carcinoma", "Adult-type Granulosa Cell Tumor of the Ovary",
    "Chondrosarcoma", "Epitheloid Hemangioendothelioma (EHE)",
    "Fibrolamellar Carcinoma (FLC)", "Glioblastoma (GBM)",
    "High-Grade Serous Ovarian Cancer (HGSOC)", "Intrahepatic Cholangiocarcinoma (ICC)",
    "Leiomyosarcoma (LMS)", "Liposarcoma (LIPO)",
    "Ovarian Sex Cord-Stromal Tumor (non-GCT)", "Pleomorphic Sarcoma",
    "Pleomorphic Xanthoastrocytoma (PXA)", "Squamous Cell Carcinoma (SCC)",
}

fusion_counts = dict(mitelman_counts)

# St. Jude replaces Mitelman for Wilms Tumor (larger curated cohort, ≥5 split reads)
STJUDE_OVERRIDE = {"Wilms Tumor"}

with open(DATA / "stjude_fusion_rates.csv", newline="") as f:
    for row in csv.DictReader(f):
        cat = row["Category"].strip()
        count = int(row["Fusion_Count"])
        n = int(row["N_Samples"])
        if cat in STJUDE_OVERRIDE or cat not in fusion_counts:
            # Store count and denominator as tuple for rate computation
            fusion_counts[cat] = ("St. Jude cohort", count, n)

with open(DATA / "fhcc_fusion_counts.csv", newline="") as f:
    for row in csv.DictReader(f):
        cat = row["Category"].strip()
        if cat not in FHCC_CATEGORIES:
            continue
        if cat not in fusion_counts:
            fusion_counts[cat] = ("FHCC cohort", int(row["High_Conf_Fusions"]),
                                  int(row["N_Samples"]))

# ---------------------------------------------------------------------------
# Compute fusion density per category
# ---------------------------------------------------------------------------
def classify_rarity(rate):
    if rate < 1:   return "Ultra Rare (<1/100k)"
    if rate < 6:   return "Rare (1-6/100k)"
    return "Common (>=6/100k)"

rows_out = []
missing  = []

for cat, value in fusion_counts.items():
    s = seer.get(cat)
    if not s:
        missing.append(cat)
        continue

    if isinstance(value, tuple):
        source, count, denom = value
        rate_per_1000 = count / denom * 1000 if denom else 0
    else:
        count = value
        denom = s["Annual_Cases_US"]
        rate_per_1000 = count / denom * 1000 if denom else 0
        source = "Mitelman DB"

    rows_out.append({
        "Category":                cat,
        "Fusion_Event_Count":      count,
        "Denominator":             denom,
        "Incidence_Rate_per_100k": s["Incidence_Rate_per_100k"],
        "Fusion_per_1000_cases":   rate_per_1000,
        "Rarity":                  classify_rarity(s["Incidence_Rate_per_100k"]),
        "Data_Source":             source,
        "Median_Age":              age_map.get(cat, ""),
    })

# ---------------------------------------------------------------------------
# Age-adjust fusion density via linear regression on log10 values
# ---------------------------------------------------------------------------
fit_rows = [r for r in rows_out
            if r["Median_Age"] != "" and r["Fusion_per_1000_cases"] > 0]

ages    = [float(r["Median_Age"])           for r in fit_rows]
log_fus = [math.log10(r["Fusion_per_1000_cases"]) for r in fit_rows]

n    = len(ages)
xbar = sum(ages) / n
ybar = sum(log_fus) / n
b1   = sum((x - xbar) * (y - ybar) for x, y in zip(ages, log_fus)) / \
       sum((x - xbar) ** 2 for x in ages)
b0   = ybar - b1 * xbar

residual_map = {}
for r in fit_rows:
    predicted = b0 + b1 * float(r["Median_Age"])
    residual_map[r["Category"]] = math.log10(r["Fusion_per_1000_cases"]) - predicted

for r in rows_out:
    r["Resid_Fusion_AgeAdj"] = residual_map.get(r["Category"], "")

rows_out.sort(key=lambda r: r["Incidence_Rate_per_100k"])

# ---------------------------------------------------------------------------
# Write output
# ---------------------------------------------------------------------------
fieldnames = [
    "Category", "Fusion_Event_Count", "Denominator",
    "Incidence_Rate_per_100k", "Fusion_per_1000_cases",
    "Rarity", "Data_Source", "Median_Age", "Resid_Fusion_AgeAdj",
]
out_path = HERE / "fusion_density_table.csv"
with open(out_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(rows_out)

print(f"Written: {out_path}  ({len(rows_out)} categories)")
if missing:
    print(f"WARNING: {len(missing)} categories had no SEER incidence match: {missing}")
