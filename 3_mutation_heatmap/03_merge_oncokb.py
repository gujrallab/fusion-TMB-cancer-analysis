#!/usr/bin/env python3
"""
Merge GDC, cBioPortal, and FHCC WES OncoKB per-sample mutation data into a
single wide-format matrix (rows = samples, columns = OncoKB genes, values = 0/1).

Inputs:
  oncokb_gdc_per_case.csv    — from 01_download_gdc_oncokb.py
  oncokb_cbio_per_sample.csv — from 02_download_cbio_oncokb.py
  ../data/fhcc_wes_oncokb.csv  — pre-computed FHCC WES per-sample gene flags
                                  (raw WES files are available upon reasonable
                                   request per the manuscript)

Output:
  oncokb_per_sample_all.csv  — wide matrix used by 04_plot_figure3a.py
"""

import csv
from collections import defaultdict
from pathlib import Path

HERE     = Path(__file__).parent
DATA     = HERE.parent / "data"
OUT_CSV  = HERE / "oncokb_per_sample_all.csv"

ONCOKB_SET = set()
with open(DATA / "cancerGeneList.csv") as f:
    for row in csv.DictReader(f):
        g = row.get("Hugo Symbol", "").strip()
        if g:
            ONCOKB_SET.add(g)

all_samples = []  # list of (sample_id, seer_category, source_label, gene_set)

# ---------------------------------------------------------------------------
# 1. GDC
# ---------------------------------------------------------------------------
gdc_file = HERE / "oncokb_gdc_per_case.csv"
if not gdc_file.exists():
    print(f"WARNING: {gdc_file} not found — run 01_download_gdc_oncokb.py first")
else:
    sample_data = defaultdict(lambda: {"seer": "", "lbl": "", "genes": set()})
    with open(gdc_file) as f:
        for r in csv.DictReader(f):
            cid = r["Case_ID"]
            sample_data[cid]["seer"] = r["SEER_Category"]
            sample_data[cid]["lbl"]  = r["Source_Label"]
            if r["Gene"]:
                sample_data[cid]["genes"].add(r["Gene"])
    for sid, d in sample_data.items():
        all_samples.append((sid, d["seer"], d["lbl"], d["genes"]))
    print(f"GDC: {len(sample_data):,} cases")

# ---------------------------------------------------------------------------
# 2. cBioPortal
# ---------------------------------------------------------------------------
cbio_file = HERE / "oncokb_cbio_per_sample.csv"
if not cbio_file.exists():
    print(f"WARNING: {cbio_file} not found — run 02_download_cbio_oncokb.py first")
else:
    sample_data = defaultdict(lambda: {"seer": "", "lbl": "", "genes": set()})
    with open(cbio_file) as f:
        for r in csv.DictReader(f):
            sid = r["Sample_ID"]
            sample_data[sid]["seer"] = r["SEER_Category"]
            sample_data[sid]["lbl"]  = r["Source_Label"]
            if r["Gene"]:
                sample_data[sid]["genes"].add(r["Gene"])
    for sid, d in sample_data.items():
        all_samples.append((sid, d["seer"], d["lbl"], d["genes"]))
    print(f"cBioPortal: {len(sample_data):,} samples")

# ---------------------------------------------------------------------------
# 3. FHCC WES (pre-computed; raw files available on request)
# ---------------------------------------------------------------------------
fhcc_file = DATA / "fhcc_wes_oncokb.csv"
if not fhcc_file.exists():
    print(f"WARNING: {fhcc_file} not found")
else:
    with open(fhcc_file) as f:
        reader = csv.DictReader(f)
        gene_cols = [c for c in reader.fieldnames
                     if c not in ("Sample_ID", "SEER_Category", "Source_Label")]
        fhcc_count = 0
        for row in reader:
            genes = {g for g in gene_cols if row.get(g) == "1"}
            all_samples.append((row["Sample_ID"], row["SEER_Category"],
                                 row["Source_Label"], genes))
            fhcc_count += 1
    print(f"FHCC WES: {fhcc_count} samples")

print(f"\nTotal: {len(all_samples):,} samples", flush=True)

# ---------------------------------------------------------------------------
# Determine final gene column set and write wide matrix
# ---------------------------------------------------------------------------
all_genes = ONCOKB_SET & {g for _, _, _, genes in all_samples for g in genes}
gene_cols  = sorted(all_genes)

meta_cols = ["Sample_ID", "SEER_Category", "Source_Label"]
with open(OUT_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(meta_cols + gene_cols)
    for sid, seer, lbl, genes in sorted(all_samples, key=lambda x: (x[1], x[0])):
        w.writerow([sid, seer, lbl] + [1 if g in genes else 0 for g in gene_cols])

print(f"Saved: {OUT_CSV}")
print(f"  {len(all_samples):,} samples × {len(gene_cols)} OncoKB gene columns")
