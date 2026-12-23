#!/usr/bin/env python3
"""CPTAC-LIHC COL18A1 nRPX paired analysis with explicit mRNA/OS availability limits."""
from pathlib import Path
from bs4 import BeautifulSoup
import json,sys
import numpy as np
import pandas as pd
from scipy import stats
BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"results"/"v3"/"cptac_protein"; OUT.mkdir(parents=True,exist_ok=True)
source=BASE/"data"/"HPA_COL18A1_liver_cancer_detailed.html"
soup=BeautifulSoup(source.read_text(encoding="utf-8"),"html.parser")
t=soup.find(id="cptac_liver_hc").find_next("table").find("table")
rows=[]
for tr in t.find("tbody").find_all("tr"):
    v=[x.get_text(strip=True) for x in tr.find_all("td")]
    if len(v)==3: rows.append(v)
d=pd.DataFrame(rows,columns=["aliquot_submitter_id","HPA_sample_type","nRPX_log2_ratio"])
d["nRPX_log2_ratio"]=pd.to_numeric(d.nRPX_log2_ratio)
assert len(d)==330 and d.aliquot_submitter_id.nunique()==330
bio=pd.DataFrame(json.loads((BASE/"data"/"PDC000198_biospecimen.json").read_text())["data"]["biospecimenPerStudy"])
x=d.merge(bio,on="aliquot_submitter_id",how="left",validate="one_to_one",indicator=True)
assert x._merge.eq("both").all()
assert ((x.HPA_sample_type.eq("Tumor")&x.sample_type.eq("Primary Tumor"))|(x.HPA_sample_type.eq("Non-tumor")&x.sample_type.eq("Solid Tissue Normal"))).all()
x["patient"]=x.case_submitter_id.astype(str)
x["tissue"]=x.HPA_sample_type.map({"Tumor":"Tumor","Non-tumor":"Adjacent non-tumor"})
keep=["patient","aliquot_submitter_id","sample_submitter_id","tissue","nRPX_log2_ratio","sample_type","disease_type","primary_site"]
x[keep].sort_values(["patient","tissue"]).to_csv(OUT/"CPTAC_COL18A1_nRPX_sample_level.csv",index=False)
w=x.pivot(index="patient",columns="tissue",values="nRPX_log2_ratio").dropna()
assert len(w)==160 and w.index.nunique()==160
w=w[["Adjacent non-tumor","Tumor"]]
w["Tumor_minus_adjacent"]=w.Tumor-w["Adjacent non-tumor"]
w.to_csv(OUT/"CPTAC_COL18A1_nRPX_paired.csv")
delta=w.Tumor_minus_adjacent
rng=np.random.default_rng(20261220)
meds=np.array([np.median(rng.choice(delta.to_numpy(),len(delta),replace=True)) for _ in range(10000)])
summary={"resource":"HPA v26 CPTAC-LIHC nRPX mapped to PDC000198 biospecimen records","n_samples":len(x),"n_complete_PDC_case_pairs":len(w),
    "tumor_n":int(x.tissue.eq("Tumor").sum()),"adjacent_n":int(x.tissue.eq("Adjacent non-tumor").sum()),
    "all_sample_ids_mapped":True,"tissue_mapping_concordant":True,"nRPX_definition":"Log-transformed CPTAC protein ratios, displayed by HPA to one decimal place",
    "pairing_rule":"Full 165-versus-165 unpaired comparison follows the HPA CPTAC method; only 160 two-sample PDC case IDs enter the paired sensitivity analysis. Ten samples without a within-case counterpart are not paired by sample-number sequence.",
    "tumor_median":float(w.Tumor.median()),"adjacent_median":float(w["Adjacent non-tumor"].median()),
    "paired_median_difference":float(delta.median()),"paired_mean_difference":float(delta.mean()),
    "median_bootstrap_CI95_low":float(np.quantile(meds,.025)),"median_bootstrap_CI95_high":float(np.quantile(meds,.975)),
    "paired_wilcoxon_p":float(stats.wilcoxon(delta).pvalue),"unpaired_ranksum_sensitivity_p":float(stats.mannwhitneyu(w.Tumor,w["Adjacent non-tumor"],alternative="two-sided").pvalue),
    "n_tumor_higher":int((delta>0).sum()),"n_tumor_lower":int((delta<0).sum()),"n_no_difference":int((delta==0).sum()),
    "mRNA_status":"Not analyzed: no verified patient-matched transcriptome matrix was obtained",
    "OS_status":"Not analyzed: PDC clinicalPerStudy returned no usable days_to_death or follow-up records",
    "TACE_status":"No TACE-response labels; this is not a TACE validation cohort",
    "precision_limit":"HPA page values are rounded to one decimal; paired analysis is target-specific and does not claim proteome-wide multiple-testing inference",
    "source_page":"https://www.proteinatlas.org/ENSG00000182871-COL18A1/cancer/liver+cancer#cptac_liver_hc",
    "PDC_study":"https://pdc.cancer.gov/pdc/study/PDC000198"}
(OUT/"CPTAC_COL18A1_protein_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
clinical=json.loads((BASE/"data"/"PDC000198_clinical.json").read_text())["data"]["clinicalPerStudy"]
audit=[]
for field in ["days_to_death","age_at_index","tumor_stage","ishak_fibrosis_score"]:
    n=sum(c.get(field) not in [None,"","Not Reported","not reported"] for c in clinical)
    audit.append({"field":field,"PDC_records":len(clinical),"usable_n":n,"missing_n":len(clinical)-n,"analysis_decision":"Not estimable"})
audit.append({"field":"follow_ups","PDC_records":len(clinical),"usable_n":sum(bool(c["follow_ups"]) for c in clinical),"missing_n":sum(not bool(c["follow_ups"]) for c in clinical),"analysis_decision":"Overall survival not estimable"})
audit.append({"field":"Patient-matched transcriptome","PDC_records":len(clinical),"usable_n":0,"missing_n":len(clinical),"analysis_decision":"mRNA-protein correlation not performed"})
pd.DataFrame(audit).to_csv(OUT/"CPTAC_data_availability_audit.csv",index=False)
print(json.dumps(summary,indent=2))
