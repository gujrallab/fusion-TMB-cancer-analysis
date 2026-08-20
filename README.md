# Oncogenic Fusion Density and Mutational Burden Across Cancer Types

Reproducibility code for the manuscript:

> **Oncogenic Fusion Density and Mutational Burden Across Cancer Types**

This directory contains all scripts needed to reproduce the main and
supplementary figures. Run each module in the order shown; earlier modules
produce intermediate files that later modules read.

---

## Requirements

### Python ≥ 3.10

Install the three required packages:

```
pip install numpy>=1.24 matplotlib>=3.7 scipy>=1.10
```

All network calls (GDC API, cBioPortal API) use `urllib` from the Python
standard library — no additional HTTP client is needed.

### R ≥ 4.4

Install required packages inside R:

```r
install.packages(c("ggplot2", "ggrepel", "ggsignif", "dplyr", "tidyr", "scales"))
```

On the Fred Hutch HPC cluster, load R before running any Rscript:

```bash
module load R/4.4.2-gfbf-2024a
```

---

## Data required before running

### Mitelman Database (Module 1 only)

Download the gene-fusion export from https://mitelmandatabase.isb-cgc.org:

1. Go to the MitelmanDB search page → Gene Fusions → Export All → CSV
2. Save as `code/1_fusion_density/mitelmandb_genefusion.csv`

This file is not redistributed here because MitelmanDB requires a download
agreement. All other inputs are in `code/data/`.

### Controlled-access cohorts

FHCC TRACER RNA-seq fusion counts (`data/fhcc_fusion_counts.csv`) and
OncoKB WES mutation flags (`data/fhcc_wes_oncokb.csv`) are pre-computed
summaries derived from controlled-access data. The raw files are available
on reasonable request (gujrallab@fredhutch.org). St. Jude fusion rates
(`data/stjude_fusion_rates.csv`) are likewise pre-computed.

---

## Module 1 — Fusion Density (Figures 1b, 1c, 1d, 1e + Supp S1–S3)

Run in order from `code/1_fusion_density/`:

```bash
python 01_map_mitelman.py
python 02_compute_fusion_density.py
Rscript 03_plot_figure1b.R
Rscript 03b_plot_figure1cde.R
Rscript 04_plot_supplementary_fusion.R
```

**`01_map_mitelman.py`** maps each row in the Mitelman export to one of
69 SEER cancer categories using a traceback-first mapping strategy. Produces:
- `mitelman_category_mapping.csv`
- `mitelman_fusion_counts.csv`

**`02_compute_fusion_density.py`** merges Mitelman + FHCC + St. Jude counts
with SEER incidence, assigns rarity tiers, and produces the canonical
analysis table used by all downstream plotting scripts.
Produces: `merged_analysis_table.csv` (copied to `analysis/`)

**`03_plot_figure1b.R`** — Figure 1b: age-adjusted fusion density vs incidence
scatter with overall regression line and per-source-cohort shape encoding.

**`03b_plot_figure1cde.R`** — Figures 1c, 1d, 1e:
- Fig 1c: violin of **age-adjusted** fusion density by rarity tier (KW + pairwise Wilcoxon)
- Fig 1d: scatter of **age-adjusted** fusion density vs incidence, split by tumor type (Solid/Blood)
- Fig 1e: violin of **age-adjusted** fusion density by tumor type (Wilcoxon)

**`04_plot_supplementary_fusion.R`** — Supplementary figures:
- Supp Fig S1: raw (unadjusted) scatter with per-rarity tier regression lines and annotated r per tier
- Supp Fig S2: unadjusted scatter with 6 pediatric cancer types removed (DSRCT, Rhabdomyosarcoma, Ewing Sarcoma, Hepatoblastoma, Neuroblastoma, Wilms Tumor)
- Supp Fig S3: **age-adjusted** scatter with per-rarity tier regression lines and annotated r per tier

Outputs: `figures/figure1b.{svg,png}`, `figures/figure1c.{svg,png}`,
         `figures/figure1d.{svg,png}`, `figures/figure1e.{svg,png}`,
         `figures/suppfig_fusion_S1.{svg,png}`,
         `figures/suppfig_fusion_S2_scatter.{svg,png}`,
         `figures/suppfig_fusion_S3_scatter.{svg,png}`

---

## Module 2 — Tumor Mutational Burden (Figures 2a, 2b + Supp S4, S5)

### How TMB is downloaded

`01_download_gdc_tmb.py` queries the **GDC REST API** (`/ssm_occurrences`)
for all 33 TCGA projects plus eight non-TCGA GDC cohorts (MMRF-COMMPASS,
TARGET-ALL-P2/P3, TARGET-NBL, TARGET-OS, TARGET-WT, BEATAML1.0-COHORT,
CGCI-BLGSP). For each project it:

1. Queries `/cases` (filtered to `experimental_strategy=WXS`) to get the WXS
   case list.
2. Queries `/ssm_occurrences` in chunks of 200 cases, requesting VEP impact
   and canonical-transcript annotation.
3. Counts only **canonical-transcript HIGH/MODERATE VEP-impact** variants per case.
4. Divides by **38 Mb** (standard non-synonymous WES exome size) to yield
   TMB in mutations/Mb.

The script is resume-aware: it writes results per project so an interrupted
run can continue from the last completed project. Expected runtime: **2–4 hours**.

Run in order from `code/2_tmb/`:

```bash
python 01_download_gdc_tmb.py     # ~2–4 h (GDC API)
python 02_merge_tmb.py
Rscript 03_plot_figure2.R
Rscript 04_plot_supplementary_tmb.R
```

**`02_merge_tmb.py`** assigns cases to SEER categories (TCGA-CHOL split into
ICC/Gallbladder, TCGA-HNSC restricted to oral/pharynx, TCGA-SARC LMS subset),
merges with literature WES TMB values, computes Q25/median/Q75, and
age-adjusts. Produces: `tcga_tmb_by_seer_category_wesonly.csv`

**`03_plot_figure2.R`** — Figures 2a and 2b:
- Fig 2a: TMB vs incidence scatter (unadjusted), colored by rarity tier
- Fig 2b: fusion density vs TMB scatter (unadjusted), shape = `TMB_Data_Source`
  (GDC=circle, PCAWG/cBioPortal-derived=triangle, Literature-reported=square)

**`04_plot_supplementary_tmb.R`** — Supplementary figures:
- Supp Fig S4: **age-adjusted** TMB vs incidence by rarity tier, per-tier regression lines
- Supp Fig S5: TCGA-only cases, **age-adjusted** fusion density vs TMB (r≈0.40)

Outputs: `figures/figure2a.{svg,png}`, `figures/figure2b.{svg,png}`,
         `figures/suppfig_tmb_S4_by_rarity.{svg,png}`,
         `figures/suppfig_tmb_S5_tcga_ageadj.{svg,png}`

---

## Module 3 — Mutation Heatmap (Figure 3a)

### How GDC and cBioPortal mutations are downloaded

**GDC (`01_download_gdc_oncokb.py`)** — queries `/ssm_occurrences` for each
GDC project, filtered to the ~700 genes in the OncoKB cancer gene census
(`data/cancerGeneList.csv`). For each case it records which OncoKB genes
carry ≥1 somatic mutation (any VEP impact, canonical transcript preferred).
Cases with no OncoKB mutation are recorded with `Gene=""`. The script uses
the per-case SEER category mapping derived from the TMB download and handles
special splits (TCGA-CHOL intrahepatic/extrahepatic, TCGA-SARC LMS subset,
BEATAML MDS/MPN subsets, TCGA-LIHC FLC cases). Resume-aware by case.
Expected runtime: **4–8 hours**.

**cBioPortal (`02_download_cbio_oncokb.py`)** — queries the **cBioPortal
REST API** (`/molecular-profiles/{id}/mutations/fetch`) with `projection=DETAILED`
for 20 cohorts not covered by GDC: 13 MSK-IMPACT 50k subsets (Adenoid Cystic,
Salivary Gland, GI-NET, Merkel Cell, Appendiceal, Uterine Serous, Angiosarcoma,
SFT, LGSOC, Anal Cancer, Extrahepatic Cholangiocarcinoma, Uterine LMS, pNET),
EHE (MSK soft tissue 2025), Hepatoblastoma (DKFZ pediatric), Ewing Sarcoma
(Institut Curie), Rhabdoid Tumor (two cohorts), and MPN/MDS (CIMR/MSKCC).
Filters mutations client-side to OncoKB genes. Resume-aware by `Source_Label`.
Expected runtime: **1–2 hours**.

Run in order from `code/3_mutation_heatmap/`:

```bash
python 01_download_gdc_oncokb.py     # ~4–8 h; requires Module 2 output
python 02_download_cbio_oncokb.py    # ~1–2 h
python 03_merge_oncokb.py
python 04_plot_figure3a.py
```

**`03_merge_oncokb.py`** merges GDC, cBioPortal, and FHCC WES OncoKB data.
Produces: `oncokb_per_sample_all.csv`

**`04_plot_figure3a.py`** — Figure 3a: pan-cancer mutation frequency heatmap
(62 categories × top-25 OncoKB genes by GDC prevalence; categories ordered
by incidence tier, genes ordered by pan-cancer frequency).

Outputs: `figures/figure3a_heatmap.{svg,png}`

---

## Module 4 — Structural Type Analysis (Figure 4a)

Run from `code/4_structural_type/`:

```bash
Rscript 01_plot_figure4a.R
```

**`01_plot_figure4a.R`** reads the pre-computed fusion detail table
(`../data/fusion_reference_detail.csv`) and plots the frequency of Kinase
and Transcription Factor (TF) gene partners across rarity tiers.

- Fusions with ≥1 Kinase gene at either 5′ or 3′ position are counted as
  "Kinase"; likewise for TF. Denominator = total fusions per tier.
- Grouped bar chart with whole-number percentage labels.

Output: `figures/figure4a_gene_role_bars.{svg,png}`

---
