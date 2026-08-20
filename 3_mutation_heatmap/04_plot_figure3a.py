#!/usr/bin/env python3
"""
Figure 3a — Pan-cancer gene mutation heatmap.

Exact copy of TMB/15d_gene_mutation_plots_cgc.py with adjusted paths.

Gene ranking uses ALL categories (GDC + MSK + FHCC + EXT) — this matches
the production script and determines which top-25 genes appear.

Input:
  oncokb_per_sample_all.csv          — same directory (copy of individual-mutations/)
  ../data/cancerGeneList.csv         — CGC gene list
  ../data/seer_incidence.csv         — SEER incidence values

Outputs (../figures/):
  figure3a_heatmap.{png,svg}
"""

import os, csv, numpy as np
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.cm as cm
import matplotlib.patches as mpatches

from matplotlib import rcParams
rcParams["font.family"]     = "sans-serif"
rcParams["font.sans-serif"] = ["Liberation Sans", "Arial", "DejaVu Sans"]
rcParams["svg.fonttype"]    = "none"

HERE    = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "..", "figures")
os.makedirs(OUT_DIR, exist_ok=True)

def out(name):
    return os.path.join(OUT_DIR, name)

# ── Rarity colours ────────────────────────────────────────────────────────────
RARITY_COLORS = {
    "Common":     "#1f77b4",
    "Rare":       "#ff7f0e",
    "Ultra Rare": "#d62728",
}

def get_rarity(inc):
    if inc >= 6:  return "Common"
    if inc >= 1:  return "Rare"
    return "Ultra Rare"

# ── Load cancer gene census list ──────────────────────────────────────────────
CGC_PATH = os.path.join(HERE, "..", "data", "cancerGeneList.csv")
CGC_GENES = set()
with open(CGC_PATH) as f:
    reader = csv.DictReader(f)
    for row in reader:
        g = row.get("Hugo Symbol", "").strip()
        if g:
            CGC_GENES.add(g)
print(f"Cancer gene list loaded: {len(CGC_GENES)} genes")

# ── Cancer categories ─────────────────────────────────────────────────────────
WES_CATS = [
    "Acute Lymphoblastic Leukemia (ALL)", "Acute Myeloid Leukemia (AML)",
    "Adrenocortical Carcinoma", "Brain and Other Nervous System", "Breast",
    "Burkitt Lymphoma", "Cervix Uteri", "Chromophobe Renal Cell Carcinoma",
    "Clear Cell Renal Cell Carcinoma", "Colon and Rectum",
    "Diffuse Large B-Cell Lymphoma (DLBCL)", "Endometrial Carcinoma", "Esophagus",
    "Gallbladder and Other Biliary", "Glioblastoma (GBM)",
    "Leiomyosarcoma (LMS)",
    "Liver and Intrahepatic Bile Duct", "Lung and Bronchus",
    "Melanoma of the Skin", "Melanoma, Eye (Uveal)", "Mesothelioma",
    "Multiple Myeloma", "Myelodysplastic Syndrome (MDS)",
    "Myeloproliferative Neoplasm (MPN)", "Neuroblastoma",
    "Oral Cavity and Pharynx", "Osteosarcoma", "Ovary", "Pancreas",
    "Peripheral T-Cell Lymphoma", "Pheochromocytoma and Paraganglioma",
    "Papillary Renal Cell Carcinoma", "Prostate",
    "Soft Tissue including Heart", "Stomach", "Testis",
    "Thymoma", "Thyroid", "Urinary Bladder", "Uterine Carcinosarcoma", "Wilms Tumor",
    "Intrahepatic Cholangiocarcinoma (ICC)",
    # FHCC cohort WES data
    "Fibrolamellar Carcinoma (FLC)", "Ewing Sarcoma",
    "Pleomorphic Sarcoma",
    "Pancreatic Neuroendocrine Tumor (pNET)",
    # External WGS/WES (non-FHCC, non-MSK)
    "Hepatoblastoma", "Rhabdoid Tumor",
    # MSK-IMPACT panel data
    "Adenoid Cystic Carcinoma", "Epitheloid Hemangioendothelioma (EHE)",
    "Low-Grade Appendiceal Mucinous Neoplasm (LAMN)", "Solitary Fibrous Tumor",
    "Salivary Gland", "Gastrointestinal Neuroendocrine Tumor", "Merkel Cell Carcinoma",
    "Uterine Serous Carcinoma", "Angiosarcoma",
    "Low-Grade Serous Ovarian Cancer", "Anal Cancer",
    "Extrahepatic Cholangiocarcinoma", "Uterine Leiomyosarcoma",
]
WES_SET = set(WES_CATS)

_FHCC_CATS = {"Fibrolamellar Carcinoma (FLC)"}
_MIXED_CATS = set()
_EXT_CATS = {
    "Hepatoblastoma",
    "Ewing Sarcoma",
    "Pleomorphic Sarcoma",
    "Rhabdoid Tumor",
}
_MSK_CATS = {
    "Adenoid Cystic Carcinoma", "Epitheloid Hemangioendothelioma (EHE)",
    "Low-Grade Appendiceal Mucinous Neoplasm (LAMN)", "Solitary Fibrous Tumor",
    "Salivary Gland", "Gastrointestinal Neuroendocrine Tumor", "Merkel Cell Carcinoma",
    "Uterine Serous Carcinoma", "Angiosarcoma",
    "Low-Grade Serous Ovarian Cancer", "Anal Cancer",
    "Extrahepatic Cholangiocarcinoma", "Uterine Leiomyosarcoma",
    "Pancreatic Neuroendocrine Tumor (pNET)",
    "Myelodysplastic Syndrome (MDS)",
    "Acute Myeloid Leukemia (AML)",
}

GDC_CATS = {c for c in WES_CATS if c not in _FHCC_CATS and c not in _MSK_CATS and c not in _EXT_CATS and c not in _MIXED_CATS}

DATA_SOURCE = {cat: "GDC" for cat in GDC_CATS}
for cat in _FHCC_CATS:
    DATA_SOURCE[cat] = "FHCC"
for cat in _MSK_CATS:
    DATA_SOURCE[cat] = "MSK"
for cat in _EXT_CATS:
    DATA_SOURCE[cat] = "EXT"
for cat in _MIXED_CATS:
    DATA_SOURCE[cat] = "MIXED"

INCIDENCE = {
    "Breast": 132.5, "Prostate": 123.2, "Lung and Bronchus": 47.2,
    "Colon and Rectum": 37.6, "Endometrial Carcinoma": 26.7,
    "Melanoma of the Skin": 22.3,
    "Clear Cell Renal Cell Carcinoma": 11.7,
    "Uterine Carcinosarcoma": 1.4,
    "Papillary Renal Cell Carcinoma": 2.7, "Chromophobe Renal Cell Carcinoma": 0.9,
    "Urinary Bladder": 17.9, "Pancreas": 13.9, "Thyroid": 13.7,
    "Oral Cavity and Pharynx": 11.7, "Ovary": 10.4,
    "Liver and Intrahepatic Bile Duct": 9.5, "Cervix Uteri": 7.7,
    "Stomach": 7.5, "Brain and Other Nervous System": 6.1, "Testis": 6.1,
    "Esophagus": 4.2, "Glioblastoma (GBM)": 3.21,
    "Soft Tissue including Heart": 3.5, "Gallbladder and Other Biliary": 1.2,
    "Leiomyosarcoma (LMS)": 0.3, "Melanoma, Eye (Uveal)": 0.56,
    "Mesothelioma": 0.6, "Pheochromocytoma and Paraganglioma": 0.55,
    "Osteosarcoma": 0.34, "Adrenocortical Carcinoma": 0.1,
    "Neuroblastoma": 0.21, "Thymoma": 0.15, "Wilms Tumor": 0.15,
    "Multiple Myeloma": 7.4, "Acute Myeloid Leukemia (AML)": 4.4,
    "Diffuse Large B-Cell Lymphoma (DLBCL)": 5.6,
    "Myelodysplastic Syndrome (MDS)": 4.0,
    "Myeloproliferative Neoplasm (MPN)": 3.5,
    "Acute Lymphoblastic Leukemia (ALL)": 1.9,
    "Peripheral T-Cell Lymphoma": 1.0, "Burkitt Lymphoma": 0.4,
    "Intrahepatic Cholangiocarcinoma (ICC)": 1.80,
    "Pleomorphic Sarcoma": 0.50, "Low-Grade Appendiceal Mucinous Neoplasm (LAMN)": 0.30,
    "Ewing Sarcoma": 0.12, "Rhabdoid Tumor": 0.02, "Fibrolamellar Carcinoma (FLC)": 0.02,
    "Extrahepatic Cholangiocarcinoma": 1.0, "Uterine Leiomyosarcoma": 0.50,
    "Epitheloid Hemangioendothelioma (EHE)": 0.01,
    "Pancreatic Neuroendocrine Tumor (pNET)": 0.48,
    "Hepatoblastoma": 0.05,
    "Adenoid Cystic Carcinoma": 0.3,
    "Salivary Gland": 1.1,
    "Gastrointestinal Neuroendocrine Tumor": 3.56,
    "Merkel Cell Carcinoma": 0.7,
    "Uterine Serous Carcinoma": 1.9,
    "Angiosarcoma": 0.09,
    "Solitary Fibrous Tumor": 0.1,
    "Low-Grade Serous Ovarian Cancer": 0.21,
    "Anal Cancer": 2.0,
}

INCIDENCE_CSV = os.path.join(HERE, "..", "data", "seer_incidence.csv")
if os.path.exists(INCIDENCE_CSV):
    with open(INCIDENCE_CSV, newline="") as f:
        for row in csv.DictReader(f):
            cat = row.get("Category", "")
            val = row.get("Incidence_Rate_per_100k", "")
            if cat in INCIDENCE and val:
                INCIDENCE[cat] = float(val)

def _tier_key(cat):
    inc = INCIDENCE.get(cat, 0)
    tier = 0 if inc >= 6 else (1 if inc >= 1 else 2)
    return (tier, -inc)

ORDERED_CATS = sorted(WES_CATS, key=_tier_key)
N_CATS = len(ORDERED_CATS)

def _rarity(cat):
    return get_rarity(INCIDENCE.get(cat, 0))

N_COMMON = sum(1 for c in ORDERED_CATS if _rarity(c) == "Common")
N_RARE   = sum(1 for c in ORDERED_CATS if _rarity(c) == "Rare")

# ── Load oncokb_per_sample_all.csv ───────────────────────────────────────────
print("Loading oncokb_per_sample_all.csv …", flush=True)
CSV_PATH = os.path.join(HERE, "oncokb_per_sample_all.csv")

with open(CSV_PATH) as f:
    headers = next(csv.reader(f))
gene_cols_all = headers[3:]
cgc_in_csv    = [g for g in gene_cols_all if g in CGC_GENES]
print(f"  {len(cgc_in_csv)} CGC genes in CSV")

EXCLUDED_SOURCES = {"FHCC_HB"}

cat_nmut = defaultdict(lambda: defaultdict(int))
cat_ntot = defaultdict(int)
with open(CSV_PATH) as f:
    for row in csv.DictReader(f):
        cat = row["SEER_Category"]
        if cat not in WES_SET:
            continue
        if row["Source_Label"] in EXCLUDED_SOURCES:
            continue
        cat_ntot[cat] += 1
        for g in cgc_in_csv:
            if row[g] == "1":
                cat_nmut[cat][g] += 1

cat_total = dict(cat_ntot)

# Top 25 CGC genes by total mutated cases — ALL categories (GDC + MSK + FHCC + EXT)
gene_total_mut = defaultdict(int)
for cat in WES_CATS:
    for gene, n in cat_nmut.get(cat, {}).items():
        gene_total_mut[gene] += n

TOP25        = [g for g, _ in sorted(gene_total_mut.items(), key=lambda x: -x[1])[:25]]
TOP25_COUNTS = [gene_total_mut[g] for g in TOP25]
N_GENES      = 25

print(f"Top 25 CGC genes: {TOP25}")

# Percentage matrix [N_CATS × N_GENES]
pct_mat = np.zeros((N_CATS, N_GENES))
for i, cat in enumerate(ORDERED_CATS):
    tot = cat_total.get(cat, 0)
    for j, gene in enumerate(TOP25):
        n = cat_nmut[cat].get(gene, 0)
        pct_mat[i, j] = n / tot * 100 if tot > 0 else 0.0

# ── Shared style constants ────────────────────────────────────────────────────
CMAP       = cm.YlOrRd
VMAX       = 100.0
NORM       = mcolors.Normalize(vmin=0, vmax=VMAX)
TILE_EC    = "black"
TILE_LW    = 0.4
BG_COLOR   = "#d9d9d9"

def cell_color(pct):
    return CMAP(NORM(min(pct, VMAX)))

def rarity_color(cat):
    return RARITY_COLORS[get_rarity(INCIDENCE.get(cat, 0))]

def make_ylabels(cats):
    return [f"{c}  (n={cat_ntot.get(c, 0):,})" for c in cats]

YLABELS = make_ylabels(ORDERED_CATS)

SOURCE_TILE_X   = -1.45
SOURCE_TILE_W   = 0.70
SOURCE_TILE_COL = {"FHCC": "#e07b39", "GDC": "#aaaaaa", "MSK": "#4393c3", "EXT": "#9970ab", "MIXED": "#74c476"}

def style_heatmap_axes(ax, x_fontsize=11, y_fontsize=10):
    ax.set_xlim(SOURCE_TILE_X - 0.15, N_GENES - 0.5)
    ax.set_ylim(-0.5, N_CATS - 0.5)
    ax.invert_yaxis()
    ax.set_xticks(np.arange(N_GENES))
    ax.set_xticklabels(TOP25, rotation=45, ha="right", fontsize=x_fontsize)
    ax.set_yticks(np.arange(N_CATS))
    ax.set_yticklabels(YLABELS, fontsize=y_fontsize)
    ax.tick_params(axis="both", which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for sep in (N_COMMON - 0.5, N_COMMON + N_RARE - 0.5):
        ax.axhline(sep, color="#333333", linewidth=1.6, linestyle="--", zorder=10)

def color_ylabels(ax, cats):
    for tick, cat in zip(ax.get_yticklabels(), cats):
        tick.set_color(rarity_color(cat))

def draw_source_tiles(ax, cats):
    for i, cat in enumerate(cats):
        src   = DATA_SOURCE.get(cat, "GDC")
        color = SOURCE_TILE_COL[src]
        ax.add_patch(plt.Rectangle(
            (SOURCE_TILE_X, i - 0.5), SOURCE_TILE_W, 1.0,
            fc=color, ec="black", lw=0.4, zorder=5, clip_on=False))

def rarity_legend(ax, fig, fontsize=18):
    handles = [mpatches.Patch(color=RARITY_COLORS[r],
                              label={"Common": "Common (≥6/100k)",
                                     "Rare": "Rare (1–6/100k)",
                                     "Ultra Rare": "Ultra Rare (<1/100k)"}[r])
               for r in ("Common", "Rare", "Ultra Rare")]
    handles += [
        mpatches.Patch(color=SOURCE_TILE_COL["GDC"],   label="GDC/TCGA (WES)"),
        mpatches.Patch(color=SOURCE_TILE_COL["FHCC"],  label="FHCC cohort + GDC/TCGA (WES)"),
        mpatches.Patch(color=SOURCE_TILE_COL["MSK"],   label="MSK-IMPACT (panel)"),
        mpatches.Patch(color=SOURCE_TILE_COL["EXT"],   label="Other WES/WGS"),
    ]
    leg = ax.legend(handles=handles, loc="lower left",
                    bbox_to_anchor=(0.0, 1.01), ncol=7,
                    fontsize=fontsize, frameon=False,
                    title="Rarity tier / Data source",
                    borderaxespad=0)
    return leg

# ═══════════════════════════════════════════════════════════════════════════════
# PLOT — Heatmap with percentage numbers (CGC genes)
# ═══════════════════════════════════════════════════════════════════════════════
fig3, ax3 = plt.subplots(figsize=(28, 22.7))

X = np.arange(N_GENES + 1) - 0.5
Y = np.arange(N_CATS + 1) - 0.5
mesh = ax3.pcolormesh(X, Y, pct_mat, cmap=CMAP, vmin=0, vmax=VMAX,
                      edgecolors=TILE_EC, linewidth=TILE_LW)
ax3.invert_yaxis()

for i in range(N_CATS):
    for j in range(N_GENES):
        pct = pct_mat[i, j]
        if pct == 0:
            continue
        txt = "<1%" if pct < 1 else f"{pct:.0f}%"
        col = "white" if pct >= VMAX * 0.55 else "black"
        ax3.text(j, i, txt, ha="center", va="center", fontsize=18,
                 color=col, fontweight="bold", zorder=5)

style_heatmap_axes(ax3, x_fontsize=29, y_fontsize=24)
color_ylabels(ax3, ORDERED_CATS)
draw_source_tiles(ax3, ORDERED_CATS)

cb3 = fig3.colorbar(mesh, ax=ax3, fraction=0.022, pad=0.01, shrink=0.45)
cb3.set_label("% samples mutated", fontsize=20)
cb3.ax.tick_params(labelsize=18)

rarity_legend(ax3, fig3, fontsize=18)

plt.tight_layout(pad=1.5)
fig3.savefig(out("figure3a_heatmap.png"), dpi=300, bbox_inches="tight", facecolor="white")
fig3.savefig(out("figure3a_heatmap.svg"), bbox_inches="tight", facecolor="white")
plt.close(fig3)
print("Saved figure3a_heatmap")
print(f"\nAll outputs in: {OUT_DIR}")
