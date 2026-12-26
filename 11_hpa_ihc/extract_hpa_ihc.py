# -*- coding: utf-8 -*-
"""Extract patient-level and summary immunohistochemistry (IHC) tables for PRMT2, CMTM8 and
SERPINB6 from the Human Protein Atlas (HPA) version 26 XML files.

Input : raw/PRMT2.xml, raw/CMTM8.xml, raw/SERPINB6.xml
        (downloaded from https://www.proteinatlas.org/ENSG00000160310.xml,
         https://www.proteinatlas.org/ENSG00000170293.xml and
         https://www.proteinatlas.org/ENSG00000124570.xml; entry version 26)
Output: hpa_cervical_cancer_patient_level.csv, hpa_normal_cervix.csv,
        hpa_summary_by_antibody.csv, hpa_parsed.json (in this folder)

Run  : python extract_hpa_ihc.py
"""
import csv
import json
import os
from collections import Counter

from lxml import etree

BASE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(BASE, "raw")

GENE_INFO = {
    "PRMT2": ("ENSG00000160310", "P55345"),
    "CMTM8": ("ENSG00000170293", "Q8IZV2"),
    "SERPINB6": ("ENSG00000124570", "P35237"),
}


def tx(el):
    return (el.text or "").strip() if el is not None else ""


def parse_patient(pat):
    d = {"sex": tx(pat.find("sex")), "age": tx(pat.find("age")),
         "patientId": tx(pat.find("patientId")), "level": {}, "samples": []}
    for l in pat.findall("level"):
        d["level"][l.get("type")] = tx(l)
    for s in pat.findall("sample"):
        sn = [(x.get("tissueDescription"), x.get("snomedCode")) for x in s.findall(".//snomed")]
        urls = [tx(u) for u in s.findall(".//imageUrl")]
        d["samples"].append({"snomed": sn, "imageUrls": urls})
    return d


def join_hist(p):
    ms = sorted(set(sn[0] for s in p["samples"] for sn in s["snomed"]
                    if sn[1] and sn[1].startswith("M-")))
    h = [x for x in ms if any(k in x.lower() for k in
                              ("carcinoma", "adenocarcinoma", "tumour", "tumor", "neoplas"))]
    if any("Adenocarcinoma" in x for x in h) and any("Squamous" in x for x in h):
        return "Adenocarcinoma, NOS + Squamous cell carcinoma, NOS"
    if any("Adenocarcinoma" in x for x in h):
        return "Adenocarcinoma, NOS"
    if any("Squamous" in x for x in h):
        return "Squamous cell carcinoma, NOS"
    return "; ".join(h) if h else "Not recorded"


# ------------------------------------------------------------------ parse XML
parsed = {}
for g in ["PRMT2", "CMTM8", "SERPINB6"]:
    entry = etree.parse(os.path.join(RAW, f"{g}.xml")).getroot().find("entry")
    rec = {"gene": g, "ensembl": GENE_INFO[g][0], "uniprot": GENE_INFO[g][1],
           "version": entry.get("version"), "antibodies": []}
    ihc = [s for s in entry if s.tag == "tissueExpression"
           and s.get("technology") == "IHC"][0]
    rec["overall_summary"] = tx(ihc.find("summary"))
    v = ihc.find("verification")
    rec["reliability"] = {"level": tx(v),
                          "description": v.get("description") if v is not None else ""}
    for ab in entry.findall("antibody"):
        a = {"id": ab.get("id"), "rrid": ab.get("RRID"), "clonality": ab.get("clonality"),
             "normal_cervix": None, "cancer": None}
        for te in ab.findall("tissueExpression"):
            assay = te.get("assayType")
            if assay == "tissue":
                for d in te.findall("data"):
                    if tx(d.find("tissue")).lower() == "cervix":
                        cells = [{"cellType": tx(tc.find("cellType")),
                                  "staining": tx(tc.find("level[@type='staining']")),
                                  "intensity": tx(tc.find("level[@type='intensity']")),
                                  "quantity": tx(tc.find("quantity")),
                                  "location": tx(tc.find("location"))}
                                 for tc in d.findall("tissueCell")]
                        pats = [parse_patient(p) for p in d.findall("patient")]
                        a["normal_cervix"] = {"cells": cells, "patients": pats}
            elif assay == "cancer":
                for d in te.findall("data"):
                    if tx(d.find("tissue")).lower() == "cervical cancer":
                        tc = [{"cellType": tx(x.find("cellType")),
                               "levels": [(l.get("type"), l.get("count"), tx(l))
                                          for l in x.findall("level")]}
                              for x in d.findall("tissueCell")]
                        pats = [parse_patient(p) for p in d.findall("patient")]
                        a["cancer"] = {"tissueCell": tc, "patients": pats,
                                       "summary_ab": tx(te.find("summary"))}
        rec["antibodies"].append(a)
    parsed[g] = rec

with open(os.path.join(BASE, "hpa_parsed.json"), "w", encoding="utf-8") as fh:
    json.dump(parsed, fh, ensure_ascii=False, indent=1)

# ------------------------------------------------------------------ cancer patient-level
rows = []
for g in ["PRMT2", "CMTM8", "SERPINB6"]:
    rec = parsed[g]
    rel = rec["reliability"]["level"]
    for ab in rec["antibodies"]:
        if not ab.get("cancer"):
            continue
        for p in ab["cancer"]["patients"]:
            allsn = sorted(set(sn[0] for s in p["samples"] for sn in s["snomed"]))
            urls = [u for s in p["samples"] for u in s["imageUrls"]]
            rows.append({
                "Gene": g, "Ensembl": GENE_INFO[g][0], "UniProt": GENE_INFO[g][1],
                "Antibody": ab["id"], "RRID": ab["rrid"],
                "HPA antibody reliability (gene level)": rel,
                "Tissue set": "Cervical cancer", "Patient ID": p["patientId"],
                "Sex": p["sex"], "Age": p["age"],
                "Histology (derived from HPA SNOMED terms)": join_hist(p),
                "SNOMED terms (HPA)": "; ".join(allsn),
                "Staining": p["level"].get("staining", ""),
                "Intensity": p["level"].get("intensity", ""),
                "Quantity": p["level"].get("quantity", ""),
                "Location": p["level"].get("location", ""),
                "n images": len(urls),
                "Image URLs (HPA)": " | ".join(urls),
            })
with open(os.path.join(BASE, "hpa_cervical_cancer_patient_level.csv"), "w",
          encoding="utf-8-sig", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

# ------------------------------------------------------------------ normal cervix
nrows = []
for g in ["PRMT2", "CMTM8", "SERPINB6"]:
    rec = parsed[g]
    for ab in rec["antibodies"]:
        nc = ab.get("normal_cervix")
        if not nc:
            continue
        for p in nc["patients"]:
            urls = [u for s in p["samples"] for u in s["imageUrls"]]
            for c in nc["cells"]:
                nrows.append({
                    "Gene": g, "Ensembl": GENE_INFO[g][0], "Antibody": ab["id"],
                    "RRID": ab["rrid"],
                    "HPA antibody reliability (gene level)": rec["reliability"]["level"],
                    "Tissue set": "Normal cervix", "Patient ID": p["patientId"],
                    "Sex": p["sex"], "Age": p["age"], "Cell type": c["cellType"],
                    "Staining": c["staining"], "Intensity": c["intensity"],
                    "Quantity": c["quantity"], "Location": c["location"],
                    "Image URLs (HPA)": " | ".join(urls),
                })
with open(os.path.join(BASE, "hpa_normal_cervix.csv"), "w",
          encoding="utf-8-sig", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(nrows[0].keys()))
    w.writeheader()
    w.writerows(nrows)

# ------------------------------------------------------------------ summary by antibody
summ = []
for g in ["PRMT2", "CMTM8", "SERPINB6"]:
    rec = parsed[g]
    for ab in rec["antibodies"]:
        if not ab.get("cancer"):
            continue
        pats = ab["cancer"]["patients"]
        st = Counter(p["level"].get("staining") for p in pats)
        hist = Counter(join_hist(p) for p in pats)
        nc = ab.get("normal_cervix")
        norm = {}
        if nc:
            for c in nc["cells"]:
                norm[c["cellType"]] = (f'{c["staining"]} ({c["intensity"]}; '
                                       f'{c["quantity"]}; {c["location"]})')
        adc = []
        for p in pats:
            if "Adenocarcinoma" in join_hist(p):
                adc.append(f'{p["patientId"]} {p["level"].get("staining").lower()} '
                           f'({p["level"].get("intensity").lower()})')
        summ.append({
            "Gene": g, "Ensembl": GENE_INFO[g][0], "UniProt": GENE_INFO[g][1],
            "Antibody": ab["id"], "RRID": ab["rrid"],
            "HPA antibody reliability (gene level)": rec["reliability"]["level"],
            "HPA reliability description": rec["reliability"]["description"].strip(),
            "Normal cervix, glandular cells": norm.get("Glandular cells", "Not recorded"),
            "Normal cervix, squamous epithelial cells": norm.get("Squamous epithelial cells", "Not recorded"),
            "Cervical cancer patients (n)": len(pats),
            "High (n)": st.get("High", 0), "Medium (n)": st.get("Medium", 0),
            "Low (n)": st.get("Low", 0), "Not detected (n)": st.get("Not detected", 0),
            "Squamous cell carcinoma, NOS (n)": hist.get("Squamous cell carcinoma, NOS", 0),
            "Adenocarcinoma, NOS (n)": hist.get("Adenocarcinoma, NOS", 0) + hist.get("Adenocarcinoma, NOS + Squamous cell carcinoma, NOS", 0),
            "Adenocarcinoma patients: staining (patient ID)": "; ".join(adc),
        })
with open(os.path.join(BASE, "hpa_summary_by_antibody.csv"), "w",
          encoding="utf-8-sig", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(summ[0].keys()))
    w.writeheader()
    w.writerows(summ)

print("cancer patient-antibody records:", len(rows),
      "| unique patients:", len(set(r["Patient ID"] for r in rows)))
print("normal cervix records:", len(nrows))
print("summary rows:", len(summ))
print("unique adenocarcinoma patients:",
      sorted(set(r["Patient ID"] for r in rows
                 if "Adenocarcinoma" in r["Histology (derived from HPA SNOMED terms)"])))