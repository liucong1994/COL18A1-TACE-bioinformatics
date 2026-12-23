#!/usr/bin/env python3
"""Public HPA IHC and paired DIA-MS protein-level validation with lineage accounting."""
from pathlib import Path
from bs4 import BeautifulSoup
import json,re
import pandas as pd
import numpy as np
from scipy import stats

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"results"/"protein_validation"; OUT.mkdir(parents=True,exist_ok=True)
source=BASE/"data"/"HPA_COL18A1_liver_cancer_detailed.html"
soup=BeautifulSoup(source.read_text(encoding="utf-8"),"html.parser")
rows=[]
for a in soup.select("a.imid"):
    img=a.find("img"); title=img.get("title","") if img else ""
    if "Antibody staining:" not in title: continue
    def extract(pattern):
        m=re.search(pattern,title); return m.group(1) if m else ""
    histology="HCC" if "Carcinoma, Hepatocellular" in title else "iCCA" if "Cholangiocarcinoma" in title else "Other"
    imid=next((c.replace("imid_","") for c in a.get("class",[]) if c.startswith("imid_")),"")
    rows.append({"image_id":imid,"patient_id":extract(r"Patient id:</b>\s*(\d+)"),"sex":extract(r"<b>(Female|Male),"),
        "age":int(extract(r"age\s*(\d+)") or -1),"histology":histology,
        "antibody_staining":extract(r"Antibody staining:</b>\s*([^<]+)"),"intensity":extract(r"Intensity:</b>\s*([^<]+)"),
        "quantity":extract(r"Quantity:</b>\s*([^<]+)"),"location":extract(r"Location:</b>\s*([^<]+)"),
        "antibody":"HPA030933","image_url":"https:"+a.get("href",""),
        "record_url":f"https://www.proteinatlas.org/ENSG00000182871-COL18A1/cancer/liver+cancer#imid_{imid}"})
images=pd.DataFrame(rows)
assert len(images)==22 and images.histology.isin(["HCC","iCCA"]).all()
images.to_csv(OUT/"HPA_IHC_COL18A1_all_images.csv",index=False)
patients=images.drop_duplicates(["patient_id","histology"],keep="first").copy()
assert len(patients)==12 and (patients.histology=="HCC").sum()==8
patients.to_csv(OUT/"HPA_IHC_COL18A1_patient_level.csv",index=False)
summary=[]
for hist in ["HCC","iCCA","Combined_liver_cancer"]:
    q=patients if hist=="Combined_liver_cancer" else patients[patients.histology.eq(hist)]
    counts=q.antibody_staining.value_counts()
    summary.append({"group":hist,"n_patients":len(q),"high":int(counts.get("High",0)),"medium":int(counts.get("Medium",0)),
        "low":int(counts.get("Low",0)),"not_detected":int(counts.get("Not detected",0)),
        "high_or_medium_n":int(q.antibody_staining.isin(["High","Medium"]).sum()),
        "high_or_medium_percent":100*q.antibody_staining.isin(["High","Medium"]).mean()})
groups=pd.DataFrame(summary); groups.to_csv(OUT/"HPA_IHC_COL18A1_group_summary.csv",index=False)
combined=groups[groups.group.eq("Combined_liver_cancer")].iloc[0]
assert (combined.high,combined.medium,combined.not_detected)==(4,7,1), "Official HPA summary mismatch"

# DIA-MS values were extracted from the official HPA page and paired by anonymized patient ID.
d=pd.read_csv(OUT/"HPA_ProteinTalks_HCC_paired_COL18A1.csv")
w=d.pivot(index="patient",columns="tissue",values="log2_protein_intensity").dropna()
delta=w["Tumor"]-w["Non-tumor"]
rng=np.random.default_rng(42)
meds=np.array([np.median(rng.choice(delta.to_numpy(),len(delta),replace=True)) for _ in range(10000)])
ms={"n_pairs":len(delta),"tumor_median":float(w["Tumor"].median()),"nontumor_median":float(w["Non-tumor"].median()),
    "paired_median_difference":float(delta.median()),"paired_mean_difference":float(delta.mean()),
    "median_bootstrap_CI95_low":float(np.quantile(meds,.025)),"median_bootstrap_CI95_high":float(np.quantile(meds,.975)),
    "wilcoxon_p":float(stats.wilcoxon(delta).pvalue),"n_tumor_higher":int((delta>0).sum()),"n_tumor_lower":int((delta<0).sum()),
    "analysis":"Prespecified single-target paired Wilcoxon signed-rank; no proteome-wide multiplicity claim",
    "direction_note":"Protein abundance was higher in tumor than adjacent non-tumor, discordant with the TCGA mRNA decrease"}
w.to_csv(OUT/"HPA_ProteinTalks_HCC_paired_wide.csv")
(OUT/"HPA_ProteinTalks_HCC_summary.json").write_text(json.dumps(ms,indent=2),encoding="utf-8")
summary_out={"IHC":{"antibody":"HPA030933","groups":summary,
    "interpretation":"Protein detection in public IHC; single-marker images do not establish CAF/TEC co-localization or TACE response"},
    "DIA_MS":ms,"shared_limitations":[
    "HPA IHC and ProteinTalks-DB are not TACE-treated cohorts and cannot validate TACE response",
    "COL18A1 protein measurements do not quantify endostatin cleavage or circulating endostatin",
    "ProteinTalks-DB has no associated patient clinical annotations"],
    "source_urls":["https://www.proteinatlas.org/ENSG00000182871-COL18A1/cancer/liver+cancer#IHC",
                   "https://www.proteinatlas.org/ENSG00000182871-COL18A1/cancer/liver+cancer#ptdb_hcc",
                   "https://doi.org/10.1038/s41586-026-10660-y"]}
(OUT/"protein_validation_summary.json").write_text(json.dumps(summary_out,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps(summary_out,ensure_ascii=False,indent=2))
