#!/usr/bin/env python3
"""
Download per-case non-synonymous somatic mutation counts from GDC for all
TCGA projects plus selected non-TCGA GDC projects, and compute TMB.

TMB = canonical-transcript HIGH/MODERATE VEP-impact somatic mutations / 38 Mb
(standard non-synonymous WES TMB; excludes synonymous variants).

Projects downloaded:
  TCGA (33)        → TCGA-ACC … TCGA-UVM
  MMRF-COMMPASS    → Multiple Myeloma
  TARGET-ALL-P2/3  → Acute Lymphoblastic Leukemia (ALL)
  TARGET-NBL       → Neuroblastoma
  TARGET-OS        → Osteosarcoma
  TARGET-WT        → Wilms Tumor
  BEATAML1.0-COHORT→ Acute Myeloid Leukemia / MDS / MPN
  CGCI-BLGSP       → Burkitt Lymphoma

Outputs (written to this directory):
  tcga_tmb_per_case.csv    — one row per TCGA WXS case
  extra_tmb_per_case.csv   — one row per non-TCGA GDC WXS case
"""

import json, time, csv
from collections import defaultdict
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import URLError

HERE          = Path(__file__).parent
CASES_API     = "https://api.gdc.cancer.gov/cases"
SSM_API       = "https://api.gdc.cancer.gov/ssm_occurrences"
EXOME_SIZE_MB = 38.0
PAGE_SIZE     = 10000
CHUNK         = 200
IMPACTFUL     = {"HIGH", "MODERATE"}
FIELDS        = ("case.case_id,"
                 "ssm.consequence.transcript.annotation.vep_impact,"
                 "ssm.consequence.transcript.is_canonical")

TCGA_PROJECTS = [
    "TCGA-ACC", "TCGA-BLCA", "TCGA-BRCA", "TCGA-CESC", "TCGA-CHOL",
    "TCGA-COAD", "TCGA-DLBC", "TCGA-ESCA", "TCGA-GBM", "TCGA-HNSC",
    "TCGA-KICH", "TCGA-KIRC", "TCGA-KIRP", "TCGA-LAML", "TCGA-LGG",
    "TCGA-LIHC", "TCGA-LUAD", "TCGA-LUSC", "TCGA-MESO", "TCGA-OV",
    "TCGA-PAAD", "TCGA-PCPG", "TCGA-PRAD", "TCGA-READ", "TCGA-SARC",
    "TCGA-SKCM", "TCGA-STAD", "TCGA-TGCT", "TCGA-THCA", "TCGA-THYM",
    "TCGA-UCEC", "TCGA-UCS", "TCGA-UVM",
]

EXTRA_PROJECTS = [
    "MMRF-COMMPASS", "TARGET-ALL-P2", "TARGET-ALL-P3",
    "TARGET-NBL", "TARGET-OS", "TARGET-WT",
    "BEATAML1.0-COHORT", "CGCI-BLGSP",
]


def gdc_post(api, payload, retries=3):
    data = json.dumps(payload).encode()
    req  = Request(api, data=data, headers={"Content-Type": "application/json"})
    for attempt in range(retries):
        try:
            with urlopen(req, timeout=60) as resp:
                return json.loads(resp.read())
        except URLError as e:
            if attempt == retries - 1:
                raise
            time.sleep(5 * (attempt + 1))


def get_wxs_cases(project_id):
    payload = {
        "filters": {"op": "and", "content": [
            {"op": "=", "content": {"field": "project.project_id",          "value": project_id}},
            {"op": "=", "content": {"field": "files.experimental_strategy", "value": "WXS"}},
        ]},
        "fields": "case_id",
        "size": PAGE_SIZE, "from": 0,
    }
    resp = gdc_post(CASES_API, payload)
    total = resp["data"]["pagination"]["total"]
    ids = {h["case_id"] for h in resp["data"]["hits"]}
    for page in range(1, (total + PAGE_SIZE - 1) // PAGE_SIZE):
        payload["from"] = page * PAGE_SIZE
        ids |= {h["case_id"] for h in gdc_post(CASES_API, payload)["data"]["hits"]}
    return ids


def is_impactful(hit):
    cons  = hit.get("ssm", {}).get("consequence", [])
    canon = [c["transcript"] for c in cons if c["transcript"].get("is_canonical")]
    t     = canon[0] if canon else (cons[0]["transcript"] if cons else None)
    return t and t.get("annotation", {}).get("vep_impact") in IMPACTFUL


def get_mutation_counts(case_ids):
    case_counts = {cid: 0 for cid in case_ids}
    for i in range(0, len(sorted(case_ids)), CHUNK):
        chunk   = sorted(case_ids)[i:i + CHUNK]
        payload = {
            "filters": {"op": "in", "content": {"field": "case.case_id", "value": chunk}},
            "fields": FIELDS, "size": PAGE_SIZE, "from": 0,
        }
        resp  = gdc_post(SSM_API, payload)
        total = resp["data"]["pagination"]["total"]
        pages = (total + PAGE_SIZE - 1) // PAGE_SIZE
        for page in range(pages):
            if page > 0:
                payload["from"] = page * PAGE_SIZE
                resp = gdc_post(SSM_API, payload)
            for hit in resp["data"]["hits"]:
                if is_impactful(hit):
                    case_counts[hit["case"]["case_id"]] += 1
    return case_counts


def download_projects(project_ids, out_file):
    all_rows = []
    for project_id in project_ids:
        wxs_cases = get_wxs_cases(project_id)
        print(f"  {project_id}: {len(wxs_cases)} WXS cases", flush=True)
        counts = get_mutation_counts(wxs_cases)
        for cid, n in counts.items():
            all_rows.append({
                "Project":        project_id,
                "Case_ID":        cid,
                "Mutation_Count": n,
                "TMB_per_Mb":     n / EXOME_SIZE_MB,
            })

    with open(out_file, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["Project", "Case_ID", "Mutation_Count", "TMB_per_Mb"])
        w.writeheader()
        w.writerows(sorted(all_rows, key=lambda r: (r["Project"], r["Case_ID"])))
    print(f"Wrote {len(all_rows)} cases → {out_file}")


if __name__ == "__main__":
    print("=== TCGA projects ===")
    download_projects(TCGA_PROJECTS, HERE / "tcga_tmb_per_case.csv")
    print("\n=== Non-TCGA GDC projects ===")
    download_projects(EXTRA_PROJECTS, HERE / "extra_tmb_per_case.csv")
