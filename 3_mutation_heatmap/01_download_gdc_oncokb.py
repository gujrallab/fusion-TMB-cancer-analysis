#!/usr/bin/env python3
"""
Download per-case OncoKB gene mutation presence from GDC for all projects
used in the Figure 3a mutation heatmap.

For each case, queries ssm_occurrences filtered to OncoKB-annotated genes
and records which genes are mutated per case.

Input (from ../data/):
  cancerGeneList.csv      — OncoKB cancer gene census (Hugo symbols)
  subset_tmb_per_case.csv — pre-computed subset assignments (LMS, GBM, MDS, etc.)
  tcga_chol_case_site.csv — TCGA-CHOL intrahepatic vs extrahepatic split
  (tcga_tmb_per_case.csv from ../2_tmb/ is used for case-to-project mapping)

Output:
  oncokb_gdc_per_case.csv — (Case_ID, SEER_Category, Source_Label, Gene)
                             one row per (case, gene) pair; cases with no
                             OncoKB mutation get one row with Gene=""
"""

import json, csv, time
from collections import defaultdict
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import URLError

HERE      = Path(__file__).parent
DATA      = HERE.parent / "data"
TMB_DIR   = HERE.parent / "2_tmb"
OUT_FILE  = HERE / "oncokb_gdc_per_case.csv"
GDC_SSM   = "https://api.gdc.cancer.gov/ssm_occurrences"
GDC_CASES = "https://api.gdc.cancer.gov/cases"
PAGE_SIZE = 10000

# ---------------------------------------------------------------------------
# Load OncoKB gene set
# ---------------------------------------------------------------------------
ONCOKB_GENES = []
with open(DATA / "cancerGeneList.csv") as f:
    for row in csv.DictReader(f):
        g = row.get("Hugo Symbol", "").strip()
        if g:
            ONCOKB_GENES.append(g)
ONCOKB_SET = set(ONCOKB_GENES)
print(f"OncoKB genes: {len(ONCOKB_GENES)}")

# ---------------------------------------------------------------------------
# Category mappings
# ---------------------------------------------------------------------------
TCGA_TO_SEER = {
    "TCGA-ACC":  ("Adrenocortical Carcinoma",              "TCGA-ACC"),
    "TCGA-BLCA": ("Urinary Bladder",                       "TCGA-BLCA"),
    "TCGA-BRCA": ("Breast",                                "TCGA-BRCA"),
    "TCGA-CESC": ("Cervix Uteri",                          "TCGA-CESC"),
    "TCGA-COAD": ("Colon and Rectum",                      "TCGA-COAD"),
    "TCGA-DLBC": ("Diffuse Large B-Cell Lymphoma (DLBCL)", "TCGA-DLBC"),
    "TCGA-ESCA": ("Esophagus",                             "TCGA-ESCA"),
    "TCGA-GBM":  ("Brain and Other Nervous System",        "TCGA-GBM"),
    "TCGA-HNSC": ("Oral Cavity and Pharynx",               "TCGA-HNSC"),
    "TCGA-KICH": ("Chromophobe Renal Cell Carcinoma",      "TCGA-KICH"),
    "TCGA-KIRC": ("Clear Cell Renal Cell Carcinoma",       "TCGA-KIRC"),
    "TCGA-KIRP": ("Papillary Renal Cell Carcinoma",        "TCGA-KIRP"),
    "TCGA-LAML": ("Acute Myeloid Leukemia (AML)",          "TCGA-LAML"),
    "TCGA-LGG":  ("Brain and Other Nervous System",        "TCGA-LGG"),
    "TCGA-LIHC": ("Liver and Intrahepatic Bile Duct",      "TCGA-LIHC"),
    "TCGA-LUAD": ("Lung and Bronchus",                     "TCGA-LUAD"),
    "TCGA-LUSC": ("Lung and Bronchus",                     "TCGA-LUSC"),
    "TCGA-MESO": ("Mesothelioma",                          "TCGA-MESO"),
    "TCGA-OV":   ("Ovary",                                 "TCGA-OV"),
    "TCGA-PAAD": ("Pancreas",                              "TCGA-PAAD"),
    "TCGA-PCPG": ("Pheochromocytoma and Paraganglioma",    "TCGA-PCPG"),
    "TCGA-PRAD": ("Prostate",                              "TCGA-PRAD"),
    "TCGA-READ": ("Colon and Rectum",                      "TCGA-READ"),
    "TCGA-SKCM": ("Melanoma of the Skin",                  "TCGA-SKCM"),
    "TCGA-STAD": ("Stomach",                               "TCGA-STAD"),
    "TCGA-TGCT": ("Testis",                                "TCGA-TGCT"),
    "TCGA-THCA": ("Thyroid",                               "TCGA-THCA"),
    "TCGA-THYM": ("Thymoma",                               "TCGA-THYM"),
    "TCGA-UCEC": ("Endometrial Carcinoma",                 "TCGA-UCEC"),
    "TCGA-UCS":  ("Uterine Carcinosarcoma",                "TCGA-UCS"),
    "TCGA-UVM":  ("Melanoma, Eye (Uveal)",                 "TCGA-UVM"),
}
EXTRA_TO_SEER = {
    "MMRF-COMMPASS": ("Multiple Myeloma",                          "MMRF-COMMPASS"),
    "TARGET-ALL-P2": ("Acute Lymphoblastic Leukemia (ALL)",        "TARGET-ALL-P2"),
    "TARGET-ALL-P3": ("Acute Lymphoblastic Leukemia (ALL)",        "TARGET-ALL-P3"),
    "TARGET-NBL":    ("Neuroblastoma",                             "TARGET-NBL"),
    "TARGET-OS":     ("Osteosarcoma",                              "TARGET-OS"),
    "TARGET-WT":     ("Wilms Tumor",                               "TARGET-WT"),
    "CGCI-BLGSP":    ("Burkitt Lymphoma",                          "CGCI-BLGSP"),
}
SUBSET_TO_SEER = {
    "BEATAML_MDS":   ("Myelodysplastic Syndrome (MDS)",      "BEATAML_MDS"),
    "BEATAML_MPN":   ("Myeloproliferative Neoplasm (MPN)",   "BEATAML_MPN"),
    "TCGA-SARC_LMS": ("Leiomyosarcoma (LMS)",                "TCGA-SARC_LMS"),
    "HCMI-CMDC_LMS": ("Leiomyosarcoma (LMS)",                "HCMI-CMDC_LMS"),
    "HCMI-CMDC_GBM": ("Glioblastoma (GBM)",                  "HCMI-CMDC_GBM"),
    "CPTAC-3_GBM":   ("Glioblastoma (GBM)",                  "CPTAC-3_GBM"),
    "RC-PTCL_PTCL":  ("Peripheral T-Cell Lymphoma",          "RC-PTCL_PTCL"),
}
CHOL_SITE_ICC = {"Intrahepatic bile duct", "Liver"}
GDC_FLC_CASES = {   # TCGA-LIHC cases confirmed as FLC by DNAJB1::PRKACA fusion
    '1983fade-44f1-41e0-8983-f2ce8d649655', '520a709a-87f6-4f3d-b2a2-9192e3b65c5b',
    '8574d285-e02a-4d2b-931b-73556a9fda02', 'c6a74db2-cf97-4c7b-be8c-557ee27e1d43',
    'd3d3dba9-139e-4f57-ac70-b741553d1687', 'd504ee30-6955-4a7b-9311-55ad3decadd5',
}

# ---------------------------------------------------------------------------
# Build case_id → (SEER_category, source_label)
# ---------------------------------------------------------------------------
chol_site = {}
with open(DATA / "tcga_chol_case_site.csv") as f:
    for r in csv.DictReader(f):
        chol_site[r["Case_ID"]] = r["Tissue_Or_Organ_Of_Origin"]

case_map = {}
case_to_project = {}

with open(DATA / "subset_tmb_per_case.csv") as f:
    for r in csv.DictReader(f):
        lbl = r["Source_Label"]
        if lbl in SUBSET_TO_SEER:
            case_map[r["Case_ID"]] = SUBSET_TO_SEER[lbl]
        case_to_project[r["Case_ID"]] = r["Project"]

for fname in [TMB_DIR / "tcga_tmb_per_case.csv", TMB_DIR / "extra_tmb_per_case.csv"]:
    if not fname.exists():
        print(f"WARNING: {fname} not found — run ../2_tmb/01_download_gdc_tmb.py first")
        continue
    with open(fname) as f:
        for r in csv.DictReader(f):
            cid, proj = r["Case_ID"], r["Project"]
            case_to_project[cid] = proj
            if cid in case_map:
                continue
            if cid in GDC_FLC_CASES:
                case_map[cid] = ("Fibrolamellar Carcinoma (FLC)", "GDC_FLC")
            elif proj == "TCGA-CHOL":
                site = chol_site.get(cid, "")
                cat  = ("Intrahepatic Cholangiocarcinoma (ICC)" if site in CHOL_SITE_ICC
                        else "Gallbladder and Other Biliary")
                case_map[cid] = (cat, "TCGA-CHOL")
            elif proj == "TCGA-SARC":
                case_map[cid] = ("Soft Tissue including Heart", "TCGA-SARC")
            elif proj in TCGA_TO_SEER:
                case_map[cid] = TCGA_TO_SEER[proj]
            elif proj in EXTRA_TO_SEER:
                case_map[cid] = EXTRA_TO_SEER[proj]

print(f"Total case → SEER mappings: {len(case_map):,}")

# ---------------------------------------------------------------------------
# Group cases by GDC project for API queries
# ---------------------------------------------------------------------------
project_cases = defaultdict(set)
for cid in case_map:
    proj = case_to_project.get(cid)
    if proj:
        project_cases[proj].add(cid)

# ---------------------------------------------------------------------------
# GDC query helpers
# ---------------------------------------------------------------------------
def gdc_post(api, payload, retries=4):
    data = json.dumps(payload).encode()
    req  = Request(api, data=data, headers={"Content-Type": "application/json"})
    for attempt in range(retries):
        try:
            with urlopen(req, timeout=90) as resp:
                return json.loads(resp.read())
        except URLError as e:
            if attempt == retries - 1:
                raise
            time.sleep(15 * (attempt + 1))


def get_oncokb_mutations(project_id, case_subset=None):
    case_genes = defaultdict(set)
    filter_content = [
        {"op": "=",  "content": {"field": "case.project.project_id",             "value": project_id}},
        {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": ONCOKB_GENES}},
    ]
    if case_subset:
        filter_content.append(
            {"op": "in", "content": {"field": "case.case_id", "value": list(case_subset)}}
        )
    payload = {
        "filters": {"op": "and", "content": filter_content},
        "fields":  "case.case_id,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.is_canonical",
        "size":    PAGE_SIZE, "from": 0,
    }
    resp  = gdc_post(GDC_SSM, payload)
    total = resp["data"]["pagination"]["total"]
    pages = (total + PAGE_SIZE - 1) // PAGE_SIZE
    print(f"  {project_id}: {total:,} OncoKB SSMs → {pages} pages", flush=True)

    def collect(hits):
        for hit in hits:
            cid = hit["case"]["case_id"]
            for cons in hit.get("ssm", {}).get("consequence", []):
                gene = (cons.get("transcript", {}).get("gene") or {}).get("symbol", "")
                if gene in ONCOKB_SET:
                    case_genes[cid].add(gene)

    collect(resp["data"]["hits"])
    for page in range(1, pages):
        payload["from"] = page * PAGE_SIZE
        collect(gdc_post(GDC_SSM, payload)["data"]["hits"])
        time.sleep(0.1)
    return dict(case_genes)


# ---------------------------------------------------------------------------
# Resume-aware download
# ---------------------------------------------------------------------------
done_cases = set()
if OUT_FILE.exists():
    with open(OUT_FILE) as f:
        for r in csv.DictReader(f):
            done_cases.add(r["Case_ID"])
    print(f"Resuming: {len(done_cases)} cases already downloaded")
else:
    with open(OUT_FILE, "w", newline="") as f:
        csv.writer(f).writerow(["Case_ID", "SEER_Category", "Source_Label", "Gene"])

for project_id, case_ids in sorted(project_cases.items()):
    remaining = case_ids - done_cases
    if not remaining:
        print(f"SKIP {project_id} (all {len(case_ids)} done)")
        continue
    print(f"\n[{project_id}] {len(remaining)} cases remaining", flush=True)

    case_genes = get_oncokb_mutations(
        project_id,
        case_subset=remaining if len(remaining) < 500 else None
    )
    if len(remaining) >= 500:
        case_genes = {cid: g for cid, g in case_genes.items() if cid in case_ids}

    with open(OUT_FILE, "a", newline="") as f:
        w = csv.writer(f)
        for cid in remaining:
            seer, lbl = case_map[cid]
            genes = case_genes.get(cid, set())
            if genes:
                for gene in sorted(genes):
                    w.writerow([cid, seer, lbl, gene])
            else:
                w.writerow([cid, seer, lbl, ""])
    done_cases.update(remaining)
    time.sleep(0.5)

print(f"\nDone. Output: {OUT_FILE}  ({len(done_cases):,} cases)")
