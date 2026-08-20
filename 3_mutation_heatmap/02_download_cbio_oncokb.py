#!/usr/bin/env python3
"""
Download per-sample OncoKB gene mutation presence from cBioPortal for cancer
types not covered by GDC, including MSK-IMPACT panel categories and selected
external WGS/WES cohorts.

Input (from ../data/):
  cancerGeneList.csv   — OncoKB cancer gene census

Output:
  oncokb_cbio_per_sample.csv — (Sample_ID, Study_ID, SEER_Category, Source_Label, Gene)
"""

import json, csv, time
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import URLError

HERE     = Path(__file__).parent
DATA     = HERE.parent / "data"
OUT_FILE = HERE / "oncokb_cbio_per_sample.csv"
CBIO     = "https://www.cbioportal.org/api"
PAGE     = 10000

ONCOKB_SET = set()
with open(DATA / "cancerGeneList.csv") as f:
    for row in csv.DictReader(f):
        g = row.get("Hugo Symbol", "").strip()
        if g:
            ONCOKB_SET.add(g)
print(f"OncoKB genes: {len(ONCOKB_SET)}")

# (study_id, mol_profile_id, clinical_attr, type_values, source_label, seer_category)
# clinical_attr=None → all samples from study
TARGETS = [
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Adenoid Cystic Carcinoma"], "MSK_ACC", "Adenoid Cystic Carcinoma"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Salivary Gland Cancer","Salivary Duct Carcinoma",
      "Mammary Analogue Secretory Carcinoma of Salivary Gland Origin"],
     "MSK_SGC", "Salivary Gland"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Gastrointestinal Neuroendocrine Tumor","Gastrointestinal Neuroendocrine Tumors",
      "Small Bowel Well-Differentiated Neuroendocrine Tumor"],
     "MSK_GINET", "Gastrointestinal Neuroendocrine Tumor"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Merkel Cell Carcinoma"], "MSK_MCC", "Merkel Cell Carcinoma"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Appendiceal Cancer","Mucinous Adenocarcinoma of the Appendix"],
     "MSK_APPX", "Low-Grade Appendiceal Mucinous Neoplasm (LAMN)"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Uterine Serous Carcinoma/Uterine Papillary Serous Carcinoma"],
     "MSK_USC", "Uterine Serous Carcinoma"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Angiosarcoma"], "MSK_ANGS", "Angiosarcoma"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Solitary Fibrous Tumor/Hemangiopericytoma"], "MSK_SFT", "Solitary Fibrous Tumor"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Low-Grade Serous Ovarian Cancer"], "MSK_LGSOC", "Low-Grade Serous Ovarian Cancer"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Anal Squamous Cell Carcinoma","Anal Cancer"], "MSK_ANASC", "Anal Cancer"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Extrahepatic Cholangiocarcinoma"], "MSK_EHCH", "Extrahepatic Cholangiocarcinoma"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Uterine Leiomyosarcoma"], "MSK_ULMS", "Uterine Leiomyosarcoma"),
    ("msk_impact_50k_2026", "msk_impact_50k_2026_mutations", "CANCER_TYPE_DETAILED",
     ["Pancreatic Neuroendocrine Tumor","Well-Differentiated Pancreatic Neuroendocrine Tumor"],
     "MSK_PNET", "Pancreatic Neuroendocrine Tumor (pNET)"),
    ("soft_tissue_msk_2025", "soft_tissue_msk_2025_mutations", "CANCER_TYPE_DETAILED",
     ["Epithelioid Hemangioendothelioma"], "MSK_EHE", "Epitheloid Hemangioendothelioma (EHE)"),
    ("pediatric_dkfz_2017", "pediatric_dkfz_2017_mutations", "CANCER_TYPE",
     ["Hepatoblastoma"], "DKFZ_HB", "Hepatoblastoma"),
    (None, "es_iocurie_2014_mutations",  None, None, "ES_CURIE", "Ewing Sarcoma"),
    (None, "rt_target_2018_pub_mutations", None, None, "RT_TARGET", "Rhabdoid Tumor"),
    (None, "mrt_bcgsc_2016_mutations",   None, None, "MRT_BCGSC", "Rhabdoid Tumor"),
    (None, "mpn_cimr_2013_mutations",    None, None, "MPN_CIMR",  "Myeloproliferative Neoplasm (MPN)"),
    (None, "mds_mskcc_2020_mutations",   None, None, "MSKCC_MDS", "Myelodysplastic Syndrome (MDS)"),
]


def api_get(path, retries=4):
    req = Request(CBIO + path, headers={"Accept": "application/json"})
    for attempt in range(retries):
        try:
            with urlopen(req, timeout=60) as resp:
                return json.loads(resp.read())
        except URLError as e:
            if attempt == retries - 1:
                raise
            time.sleep(20 * (attempt + 1))


def api_post(path, body, retries=4):
    data = json.dumps(body).encode()
    req  = Request(CBIO + path, data=data,
                   headers={"Accept": "application/json", "Content-Type": "application/json"})
    for attempt in range(retries):
        try:
            with urlopen(req, timeout=90) as resp:
                return json.loads(resp.read())
        except URLError as e:
            if attempt == retries - 1:
                raise
            time.sleep(20 * (attempt + 1))


def get_samples_by_attr(study_id, clinical_attr, target_types):
    target_set = {t.lower() for t in target_types}
    results, page = [], 0
    while True:
        path = (f"/studies/{study_id}/clinical-data"
                f"?clinicalAttributeId={clinical_attr}&pageSize={PAGE}&pageNumber={page}")
        data = api_get(path)
        results.extend(d["sampleId"] for d in data
                       if d.get("clinicalAttributeId") == clinical_attr
                       and d["value"].lower() in target_set)
        if len(data) < PAGE:
            break
        page += 1
        time.sleep(0.2)
    return results


def get_all_samples(study_id):
    results, page = [], 0
    while True:
        data = api_get(f"/studies/{study_id}/samples?pageSize=500&pageNumber={page}")
        results.extend(d["sampleId"] for d in data)
        if len(data) < 500:
            break
        page += 1
        time.sleep(0.1)
    return results


def fetch_mutations(mol_profile_id, sample_ids):
    sample_genes = {sid: set() for sid in sample_ids}
    for i in range(0, len(sample_ids), PAGE):
        chunk = sample_ids[i:i + PAGE]
        data  = api_post(
            f"/molecular-profiles/{mol_profile_id}/mutations/fetch?projection=DETAILED",
            {"sampleIds": chunk}
        )
        for m in data:
            sid  = m.get("sampleId", "")
            gene = (m.get("gene") or {}).get("hugoGeneSymbol", "")
            if sid in sample_genes and gene in ONCOKB_SET:
                sample_genes[sid].add(gene)
        time.sleep(0.2)
    return sample_genes


# Resume-aware
done_labels = set()
if OUT_FILE.exists():
    with open(OUT_FILE) as f:
        for r in csv.DictReader(f):
            done_labels.add(r["Source_Label"])
    print(f"Resuming: {len(done_labels)} source labels done")
else:
    with open(OUT_FILE, "w", newline="") as f:
        csv.writer(f).writerow(["Sample_ID", "Study_ID", "SEER_Category", "Source_Label", "Gene"])

for study_id, mol_profile_id, clinical_attr, type_values, source_label, seer_cat in TARGETS:
    if source_label in done_labels:
        print(f"SKIP {source_label}")
        continue
    print(f"\n[{source_label}] → {seer_cat}", flush=True)
    eff_study = study_id or mol_profile_id.rsplit("_mutations", 1)[0]

    if clinical_attr is None:
        sample_ids = get_all_samples(eff_study)
    else:
        sample_ids = get_samples_by_attr(study_id, clinical_attr, type_values)
    print(f"  {len(sample_ids)} samples")
    if not sample_ids:
        done_labels.add(source_label)
        continue

    sample_genes = fetch_mutations(mol_profile_id, sample_ids)
    with open(OUT_FILE, "a", newline="") as f:
        w = csv.writer(f)
        for sid, genes in sorted(sample_genes.items()):
            if genes:
                for gene in sorted(genes):
                    w.writerow([sid, eff_study, seer_cat, source_label, gene])
            else:
                w.writerow([sid, eff_study, seer_cat, source_label, ""])
    done_labels.add(source_label)

print(f"\nDone. Output: {OUT_FILE}")
