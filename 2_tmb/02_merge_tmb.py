#!/usr/bin/env python3
"""
Merge GDC-derived TMB with literature WES/WGS values into a single per-category
TMB table aligned to SEER categories.

GDC sources (from 01_download_gdc_tmb.py):
  tcga_tmb_per_case.csv, extra_tmb_per_case.csv

Pre-computed subset assignments (in ../data/):
  subset_tmb_per_case.csv     — LMS, GBM, MDS, MPN, PTCL subsets from BEATAML/HCMI/CPTAC/RC-PTCL
  tcga_chol_case_site.csv     — splits TCGA-CHOL into ICC vs Gallbladder
  tcga_hnsc_case_site.csv     — TCGA-HNSC split to oral/pharynx only (excludes Larynx)

Literature WES/WGS values (in ../data/):
  literature_tmb_wesonly.csv  — for cancer types without a GDC WXS cohort

Output:
  tmb_by_category.csv         — per-category: N, Median, Q25, Q75, incidence, age, residual
"""

import csv, math, statistics
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE.parent / "data"


def quantile(data, q):
    s   = sorted(data)
    idx = q * (len(s) - 1)
    lo  = int(idx)
    hi  = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (idx - lo)


# ---------------------------------------------------------------------------
# Category mapping tables
# ---------------------------------------------------------------------------
TCGA_TO_SEER = {
    "TCGA-ACC":  "Adrenocortical Carcinoma",
    "TCGA-BLCA": "Urinary Bladder",
    "TCGA-BRCA": "Breast",
    "TCGA-CESC": "Cervix Uteri",
    "TCGA-COAD": "Colon and Rectum",
    "TCGA-DLBC": "Diffuse Large B-Cell Lymphoma (DLBCL)",
    "TCGA-ESCA": "Esophagus",
    "TCGA-GBM":  "Brain and Other Nervous System",
    "TCGA-KICH": "Chromophobe Renal Cell Carcinoma",
    "TCGA-KIRC": "Clear Cell Renal Cell Carcinoma",
    "TCGA-KIRP": "Papillary Renal Cell Carcinoma",
    "TCGA-LAML": "Acute Myeloid Leukemia (AML)",
    "TCGA-LGG":  "Brain and Other Nervous System",
    "TCGA-LIHC": "Liver and Intrahepatic Bile Duct",
    "TCGA-LUAD": "Lung and Bronchus",
    "TCGA-LUSC": "Lung and Bronchus",
    "TCGA-MESO": "Mesothelioma",
    "TCGA-OV":   "Ovary",
    "TCGA-PAAD": "Pancreas",
    "TCGA-PCPG": "Pheochromocytoma and Paraganglioma",
    "TCGA-PRAD": "Prostate",
    "TCGA-READ": "Colon and Rectum",
    "TCGA-SARC": "Soft Tissue including Heart",
    "TCGA-SKCM": "Melanoma of the Skin",
    "TCGA-STAD": "Stomach",
    "TCGA-TGCT": "Testis",
    "TCGA-THCA": "Thyroid",
    "TCGA-THYM": "Thymoma",
    "TCGA-UCEC": "Endometrial Carcinoma",
    "TCGA-UCS":  "Uterine Carcinosarcoma",
    "TCGA-UVM":  "Melanoma, Eye (Uveal)",
    "MMRF-COMMPASS":      "Multiple Myeloma",
    "TARGET-ALL-P2":      "Acute Lymphoblastic Leukemia (ALL)",
    "TARGET-ALL-P3":      "Acute Lymphoblastic Leukemia (ALL)",
    "TARGET-NBL":         "Neuroblastoma",
    "TARGET-OS":          "Osteosarcoma",
    "TARGET-WT":          "Wilms Tumor",
    "BEATAML1.0-COHORT":  "Acute Myeloid Leukemia (AML)",
    "CGCI-BLGSP":         "Burkitt Lymphoma",
}

SUBSET_TO_SEER = {
    "TCGA-SARC_LMS": "Leiomyosarcoma (LMS)",
    "HCMI-CMDC_LMS": "Leiomyosarcoma (LMS)",
    "HCMI-CMDC_GBM": "Glioblastoma (GBM)",
    "CPTAC-3_GBM":   "Glioblastoma (GBM)",
    "BEATAML_MDS":   "Myelodysplastic Syndrome (MDS)",
    "BEATAML_MPN":   "Myeloproliferative Neoplasm (MPN)",
    "RC-PTCL_PTCL":  "Peripheral T-Cell Lymphoma",
}

CHOL_SITE_TO_SEER = {
    "Intrahepatic bile duct": "Intrahepatic Cholangiocarcinoma (ICC)",
    "Liver":                  "Intrahepatic Cholangiocarcinoma (ICC)",
    "Extrahepatic bile duct": "Gallbladder and Other Biliary",
    "Head of pancreas":       "Gallbladder and Other Biliary",
}

HNSC_EXCLUDE_SITES = {"Larynx"}

# ---------------------------------------------------------------------------
# Load SEER incidence
# ---------------------------------------------------------------------------
seer = {}
with open(DATA / "seer_incidence.csv", newline="") as f:
    for row in csv.DictReader(f):
        cat    = row["Category"].strip()
        annual = row.get("Annual_Cases_US") or row.get("Annual_Cases_US/No_of_samples_cohort", "")
        seer[cat] = {
            "Annual_Cases_US":         float(annual),
            "Incidence_Rate_per_100k": float(row["Incidence_Rate_per_100k"]),
        }

# ---------------------------------------------------------------------------
# Build case → SEER category mapping
# ---------------------------------------------------------------------------
chol_site, hnsc_site = {}, {}
with open(DATA / "tcga_chol_case_site.csv", newline="") as f:
    for r in csv.DictReader(f):
        chol_site[r["Case_ID"]] = r["Tissue_Or_Organ_Of_Origin"]
with open(DATA / "tcga_hnsc_case_site.csv", newline="") as f:
    for r in csv.DictReader(f):
        hnsc_site[r["Case_ID"]] = r["Primary_Site"]

case_map = {}   # case_id → (seer_category, source_label)

# 1. Subsets first (most specific)
with open(DATA / "subset_tmb_per_case.csv", newline="") as f:
    for r in csv.DictReader(f):
        lbl = r["Source_Label"]
        if lbl in SUBSET_TO_SEER:
            case_map[r["Case_ID"]] = (SUBSET_TO_SEER[lbl], lbl)

# 2. TCGA cases
tcga_file = HERE / "tcga_tmb_per_case.csv"
if tcga_file.exists():
    with open(tcga_file, newline="") as f:
        for r in csv.DictReader(f):
            cid, proj = r["Case_ID"], r["Project"]
            if cid in case_map:
                continue
            if proj == "TCGA-CHOL":
                site = chol_site.get(cid, "")
                cat  = CHOL_SITE_TO_SEER.get(site)
                if cat:
                    case_map[cid] = (cat, f"TCGA-CHOL")
            elif proj == "TCGA-HNSC":
                site = hnsc_site.get(cid, "")
                if site and site not in HNSC_EXCLUDE_SITES:
                    case_map[cid] = ("Oral Cavity and Pharynx", "TCGA-HNSC")
            elif proj == "TCGA-SARC":
                if cid not in case_map:
                    case_map[cid] = ("Soft Tissue including Heart", "TCGA-SARC")
            elif proj in TCGA_TO_SEER:
                case_map[cid] = (TCGA_TO_SEER[proj], proj)

# 3. Extra GDC projects
extra_file = HERE / "extra_tmb_per_case.csv"
if extra_file.exists():
    with open(extra_file, newline="") as f:
        for r in csv.DictReader(f):
            cid, proj = r["Case_ID"], r["Project"]
            if cid in case_map:
                continue
            if proj in TCGA_TO_SEER:
                case_map[cid] = (TCGA_TO_SEER[proj], proj)

# ---------------------------------------------------------------------------
# Accumulate TMB values by SEER category
# ---------------------------------------------------------------------------
cat_tmb      = defaultdict(list)
cat_projects = defaultdict(set)

for fname in [HERE / "tcga_tmb_per_case.csv", HERE / "extra_tmb_per_case.csv"]:
    if not fname.exists():
        print(f"WARNING: {fname} not found — run 01_download_gdc_tmb.py first")
        continue
    with open(fname, newline="") as f:
        for r in csv.DictReader(f):
            cid = r["Case_ID"]
            if cid in case_map:
                cat, lbl = case_map[cid]
                cat_tmb[cat].append(float(r["TMB_per_Mb"]))
                cat_projects[cat].add(lbl)

with open(DATA / "subset_tmb_per_case.csv", newline="") as f:
    for r in csv.DictReader(f):
        lbl = r["Source_Label"]
        if lbl in SUBSET_TO_SEER:
            cat = SUBSET_TO_SEER[lbl]
            cat_tmb[cat].append(float(r["TMB_per_Mb"]))
            cat_projects[cat].add(r["Project"])

# ---------------------------------------------------------------------------
# Add literature WES/WGS values for categories without GDC data
# ---------------------------------------------------------------------------
with open(DATA / "literature_tmb_wesonly.csv", newline="") as f:
    for row in csv.DictReader(f):
        cat = row["Category"].strip()
        if cat in cat_tmb:
            continue   # GDC data takes precedence
        median_s = row["Median_TMB"].strip()
        if not median_s:
            continue
        cat_tmb[cat]      = [float(median_s)]  # single point for literature entries
        cat_projects[cat] = {row["Cohort_Source"].strip()}

# ---------------------------------------------------------------------------
# Load age
# ---------------------------------------------------------------------------
age_map = {}
with open(DATA / "age_by_category.csv", newline="") as f:
    for r in csv.DictReader(f):
        age_map[r["Category"].strip()] = float(r["Median_Age"])

# ---------------------------------------------------------------------------
# Build per-category summary rows
# ---------------------------------------------------------------------------
rows = []
covered = set()
for cat, vals in sorted(cat_tmb.items()):
    if cat not in seer:
        continue
    n  = len(vals)
    median = statistics.median(vals)
    q25    = quantile(vals, 0.25) if n > 1 else ""
    q75    = quantile(vals, 0.75) if n > 1 else ""
    rows.append({
        "Category":                cat,
        "N_Samples":               n,
        "Median_TMB":              median,
        "Q25_TMB":                 q25,
        "Q75_TMB":                 q75,
        "Cohort_Source":           "|".join(sorted(cat_projects[cat])),
        "Incidence_Rate_per_100k": seer[cat]["Incidence_Rate_per_100k"],
        "Annual_Cases_US":         seer[cat]["Annual_Cases_US"],
        "Median_Age":              age_map.get(cat, ""),
        "Data_Source_Type":        "GDC" if n > 1 else "Literature-reported",
    })
    covered.add(cat)

# ---------------------------------------------------------------------------
# Age-adjust TMB (regress log10 TMB on median age, report residuals)
# ---------------------------------------------------------------------------
fit_rows = [r for r in rows
            if r["Median_Age"] != "" and r["Median_TMB"] > 0]
ages    = [float(r["Median_Age"])     for r in fit_rows]
log_tmb = [math.log10(r["Median_TMB"]) for r in fit_rows]
n       = len(ages)
xbar    = sum(ages) / n
ybar    = sum(log_tmb) / n
b1      = sum((x - xbar)*(y - ybar) for x, y in zip(ages, log_tmb)) / \
          sum((x - xbar)**2 for x in ages)
b0      = ybar - b1 * xbar

for r in rows:
    if r["Median_Age"] != "" and r["Median_TMB"] > 0:
        pred = b0 + b1 * float(r["Median_Age"])
        r["Resid_TMB_AgeAdj"] = math.log10(r["Median_TMB"]) - pred
    else:
        r["Resid_TMB_AgeAdj"] = ""

rows.sort(key=lambda r: r["Incidence_Rate_per_100k"])

# ---------------------------------------------------------------------------
# Write output
# ---------------------------------------------------------------------------
fieldnames = [
    "Category", "N_Samples", "Median_TMB", "Q25_TMB", "Q75_TMB",
    "Cohort_Source", "Data_Source_Type",
    "Incidence_Rate_per_100k", "Annual_Cases_US",
    "Median_Age", "Resid_TMB_AgeAdj",
]
out_path = HERE / "tmb_by_category.csv"
with open(out_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(rows)

print(f"Written: {out_path}  ({len(rows)} categories)")
