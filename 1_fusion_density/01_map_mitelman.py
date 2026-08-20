#!/usr/bin/env python3
"""
Map each (Tumor Morphology, Tumor Location) combination in the Mitelman Database
CSV to a harmonized SEER cancer category and sum fusion-event counts per category.

Input:
  mitelmandb_genefusion.csv   -- downloaded from https://mitelmandatabase.isb-cgc.org
                                  (Export > Gene Fusions; includes Count column)

Outputs (written to this directory):
  mitelman_category_mapping.csv      -- every unique morphology/location combo → category
  mitelman_fusion_counts.csv         -- fusion-event counts summed per category
"""

import csv
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).parent
SRC  = HERE / "mitelmandb_genefusion.csv"

EXCLUDE = "EXCLUDE"

# ---------------------------------------------------------------------------
# Hematologic malignancies: assigned by morphology, regardless of location
# ---------------------------------------------------------------------------
HEME_MORPH_MAP = {
    "Acute lymphoblastic leukemia/lymphoblastic lymphoma": "Acute Lymphoblastic Leukemia (ALL)",

    "Acute myeloid leukemia, NOS":                              "Acute Myeloid Leukemia (AML)",
    "Acute myeloblastic leukemia with maturation (FAB type M2)":"Acute Myeloid Leukemia (AML)",
    "Acute myelomonocytic leukemia (FAB type M4)":              "Acute Myeloid Leukemia (AML)",
    "Acute promyelocytic leukemia (FAB type M3)":               "Acute Myeloid Leukemia (AML)",
    "Acute myeloblastic leukemia without maturation (FAB type M1)": "Acute Myeloid Leukemia (AML)",
    "Acute monoblastic leukemia (FAB type M5)":                 "Acute Myeloid Leukemia (AML)",
    "Acute megakaryoblastic leukemia (FAB type M7)":            "Acute Myeloid Leukemia (AML)",
    "Acute myeloblastic leukemia with minimal differentiation (FAB type M0)": "Acute Myeloid Leukemia (AML)",
    "Acute monoblastic leukemia with differentiation (FAB type M5b)":         "Acute Myeloid Leukemia (AML)",
    "Acute erythroleukemia (FAB type M6)":                      "Acute Myeloid Leukemia (AML)",
    "Acute monoblastic leukemia without differentiation (FAB type M5a)":      "Acute Myeloid Leukemia (AML)",
    "Acute myeloid leukemia, special type":                     "Acute Myeloid Leukemia (AML)",
    "Acute eosinophilic leukemia":                              "Acute Myeloid Leukemia (AML)",
    "Acute basophilic leukemia":                                "Acute Myeloid Leukemia (AML)",
    "Acute undifferentiated leukemia":                          "Acute Myeloid Leukemia (AML)",

    "Multiple myeloma": "Multiple Myeloma",

    "Chronic myeloid leukemia, aberrant translocation": "Chronic Myeloid Leukemia (CML)",
    "Chronic myeloid leukemia, t(9;22)":                "Chronic Myeloid Leukemia (CML)",

    "Diffuse large B-cell lymphoma":        "Diffuse Large B-Cell Lymphoma (DLBCL)",
    "Chronic lymphocytic leukemia":         "Chronic Lymphocytic Leukemia (CLL)",
    "Follicular lymphoma":                  "Follicular Lymphoma",
    "Burkitt lymphoma/leukemia":            "Burkitt Lymphoma",
    "Mantle cell lymphoma":                 "Mantle Cell Lymphoma",

    "Myelodysplastic syndrome, NOS":                     "Myelodysplastic Syndrome (MDS)",
    "Refractory anemia with excess blasts-2":            "Myelodysplastic Syndrome (MDS)",
    "Refractory anemia with excess blasts-1":            "Myelodysplastic Syndrome (MDS)",
    "Refractory anemia with excess of blasts (FAB)":     "Myelodysplastic Syndrome (MDS)",
    "Refractory anemia with ringed sideroblasts":        "Myelodysplastic Syndrome (MDS)",
    "Refractory anemia":                                 "Myelodysplastic Syndrome (MDS)",
    "Refractory cytopenia with multilineage dysplasia":  "Myelodysplastic Syndrome (MDS)",

    "Mycosis fungoides/Sézary syndrome": "Cutaneous T-Cell Lymphoma (Mycosis Fungoides/Sezary)",

    "Anaplastic large cell lymphoma, systemic type":  "Anaplastic Large Cell Lymphoma (ALCL)",
    "Anaplastic large cell lymphoma, cutaneous type": "Anaplastic Large Cell Lymphoma (ALCL)",

    "Peripheral T-cell lymphoma, unspecified": "Peripheral T-Cell Lymphoma",

    "Myeloproliferative neoplasm, NOS":                            "Myeloproliferative Neoplasm (MPN)",
    "Myeloproliferative neoplasm, special type":                   "Myeloproliferative Neoplasm (MPN)",
    "Chronic eosinophilic leukemia/hypereosinophilic syndrome":    "Myeloproliferative Neoplasm (MPN)",
    "Chronic myelomonocytic leukemia":                             "Myeloproliferative Neoplasm (MPN)",
    "Atypical chronic myeloid leukemia":                           "Myeloproliferative Neoplasm (MPN)",
    "Polycythemia vera":                                           "Myeloproliferative Neoplasm (MPN)",
    "Idiopathic myelofibrosis":                                    "Myeloproliferative Neoplasm (MPN)",
    "Essential thrombocythemia":                                   "Myeloproliferative Neoplasm (MPN)",
    "Chronic neutrophilic leukemia":                               "Myeloproliferative Neoplasm (MPN)",

    "Hodgkin disease, NOS":                  "Hodgkin Lymphoma",
    "Hodgkin disease, nodular sclerosis":    "Hodgkin Lymphoma",
    "Hodgkin disease, lymphocyte predominance": "Hodgkin Lymphoma",
    "Hodgkin disease, mixed cellularity":    "Hodgkin Lymphoma",

    "Neuroblastoma": "Neuroblastoma",
}

# ---------------------------------------------------------------------------
# Sarcomas: assigned by morphology regardless of anatomic site
# ---------------------------------------------------------------------------
SARCOMA_MORPH_MAP = {
    "Ewing sarcoma":                          "Ewing Sarcoma",
    "Osteosarcoma, NOS":                      "Osteosarcoma",
    "Osteosarcoma, small cell":               "Osteosarcoma",
    "Spindle cell/sclerosing rhabdomyosarcoma": "Rhabdomyosarcoma",
    "Alveolar rhabdomyosarcoma":              "Rhabdomyosarcoma",
    "Embryonal rhabdomyosarcoma":             "Rhabdomyosarcoma",
    "Rhabdomyosarcoma, NOS":                  "Rhabdomyosarcoma",
    "Pleomorphic rhabdomyosarcoma":           "Rhabdomyosarcoma",
    "Synovial sarcoma":                       "Synovial Sarcoma",
    "Solitary fibrous tumor":                 "Solitary Fibrous Tumor",
    "Myoepithelioma/myoepithelial carcinoma/mixed tumor": "Myoepithelial Carcinoma",
    "Wilms tumor":                            "Wilms Tumor",
}

# "Embryonal nervous system tumor, special type" maps differently by location
EMBRYONAL_NS_TUMOR_LOCATION_MAP = {
    "Adrenal":              "Neuroblastoma",
    "Intraabdominal":       "Neuroblastoma",
    "Brain":                "Brain and Other Nervous System",
    "Spinal cord":          "Brain and Other Nervous System",
    "Cerebellum":           "Brain and Other Nervous System",
    "Pineal body":          "Brain and Other Nervous System",
    "Brain stem":           "Brain and Other Nervous System",
    "Nasal cavity/Paranasal sinuses": "Nasal Cavity and Paranasal Sinuses",
}

# ---------------------------------------------------------------------------
# Solid tumors: assigned by anatomic location
# ---------------------------------------------------------------------------
LOCATION_MAP = {
    "Breast":                   "Breast",
    "Lung":                     "Lung and Bronchus",
    "Prostate":                 "Prostate",
    "Brain":                    "Brain and Other Nervous System",
    "Spinal cord":              "Brain and Other Nervous System",
    "Cerebellum":               "Brain and Other Nervous System",
    "Pineal body":              "Brain and Other Nervous System",
    "Brain stem":               "Brain and Other Nervous System",
    "Ovary":                    "Ovary",
    "Uterus, cervix":           "Cervix Uteri",
    "Bladder":                  "Urinary Bladder",
    "Liver":                    "Liver and Intrahepatic Bile Duct",
    "Stomach":                  "Stomach",
    "Soft tissue":              "Soft Tissue including Heart",
    "Heart":                    "Soft Tissue including Heart",
    "Kidney":                   "Kidney and Renal Pelvis",
    "Large intestine":          "Colon and Rectum",
    "Small intestine":          "Small Intestine",
    "Oesophagus":               "Esophagus",
    "Nasopharynx":              "Nasopharynx",
    "Thyroid":                  "Thyroid",
    "Pancreas":                 "Pancreas",
    "Oral cavity":              "Oral Cavity and Pharynx",
    "Oro- and hypopharynx":     "Oral Cavity and Pharynx",
    "Tongue":                   "Oral Cavity and Pharynx",
    "Skeleton":                 "Bones and Joints",
    "Salivary gland":           "Salivary Gland",
    "Gallbladder/Biliary system": "Gallbladder and Other Biliary",
    "Testis":                   "Testis",
    "Nasal cavity/Paranasal sinuses": "Nasal Cavity and Paranasal Sinuses",
}


def assign_category(morph, loc):
    if morph in HEME_MORPH_MAP:
        return HEME_MORPH_MAP[morph]
    if morph in SARCOMA_MORPH_MAP:
        return SARCOMA_MORPH_MAP[morph]
    if morph == "Embryonal nervous system tumor, special type":
        return EMBRYONAL_NS_TUMOR_LOCATION_MAP.get(loc, EXCLUDE)
    if "Mesothelioma" in morph:
        return "Mesothelioma"
    if loc == "Uterus, corpus":
        if morph == "Adenocarcinoma":
            return "Endometrial Carcinoma"
        elif morph == "Malignant epithelial tumor, special type":
            return "Uterine Carcinosarcoma"
        return EXCLUDE
    if loc == "Adrenal":
        if morph in ("Adenocarcinoma", "Malignant epithelial tumor, special type",
                     "Carcinoma, NOS", "Nonneoplastic epithelial disorder/lesion"):
            return "Adrenocortical Carcinoma"
        return EXCLUDE
    if loc == "Skin":
        if morph in ("Malignant melanoma", "Melanocytic neoplasm, special type"):
            return "Melanoma of the Skin"
        return EXCLUDE
    if loc == "Eye":
        if morph == "Malignant melanoma":
            return "Melanoma, Eye (Uveal)"
        return EXCLUDE
    return LOCATION_MAP.get(loc, EXCLUDE)


def main():
    if not SRC.exists():
        raise FileNotFoundError(
            f"{SRC} not found.\n"
            "Download the Mitelman Database gene-fusion table from:\n"
            "  https://mitelmandatabase.isb-cgc.org  (Export > Gene Fusions)\n"
            "and place it as mitelmandb_genefusion.csv in this directory."
        )

    combo_counts = defaultdict(int)
    with open(SRC, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            m = row["Tumor Morphology"].strip()
            l = row["Tumor Location"].strip()
            combo_counts[(m, l)] += int(row["Count"])

    cat_totals = defaultdict(int)
    mapping_rows = []
    for (m, l), c in sorted(combo_counts.items(), key=lambda x: -x[1]):
        cat = assign_category(m, l)
        mapping_rows.append([m, l, c, cat])
        cat_totals[cat] += c

    with open(HERE / "mitelman_category_mapping.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Tumor Morphology", "Tumor Location", "Count", "Category"])
        w.writerows(mapping_rows)

    excluded = cat_totals.pop(EXCLUDE, 0)
    total = sum(cat_totals.values()) + excluded
    print(f"Total fusion-event records: {total:,}")
    print(f"Excluded (ambiguous/unmapped): {excluded:,} ({100*excluded/total:.1f}%)")
    print(f"Retained across {len(cat_totals)} categories")

    with open(HERE / "mitelman_fusion_counts.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Category", "Fusion_Event_Count"])
        for cat, c in sorted(cat_totals.items(), key=lambda x: -x[1]):
            w.writerow([cat, c])

    print("\nOutputs written:")
    print(f"  mitelman_category_mapping.csv")
    print(f"  mitelman_fusion_counts.csv")


if __name__ == "__main__":
    main()
