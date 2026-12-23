#!/usr/bin/env python3
"""交付前自动核验：样本数、关键估计、CV重复数、图像格式与工作簿可读性。"""
from pathlib import Path
import json
import pandas as pd
from PIL import Image
from openpyxl import load_workbook

BASE=Path(__file__).resolve().parents[1]; TAB=BASE/"results"/"tables"; FIG=BASE/"figures"
checks=[]
def check(name,condition,detail=""):
    checks.append({"check":name,"passed":bool(condition),"detail":detail})

m1=pd.read_csv(TAB/"TableS1_GSE89377_samples.csv"); m2=pd.read_csv(TAB/"TableS2_GSE104580_samples.csv")
check("GSE89377_n107",len(m1)==107,str(m1.group.value_counts().to_dict()))
check("GSE104580_n147",len(m2)==147,str(m2.group.value_counts().to_dict()))
check("TACE_group_81_66",m2.group.value_counts().to_dict()=={"Response":81,"Nonresponse":66})
a=pd.read_csv(TAB/"Table2_GSE89377_collagen.csv"); b=pd.read_csv(TAB/"Table3_GSE104580_collagen.csv")
for g in ["COL18A1","COL4A5","COL1A1"]:
    check(f"GSE89377_{g}_QC",a.loc[a.gene.eq(g),"expression_qc_pass"].iloc[0])
    check(f"GSE104580_{g}_QC",b.loc[b.gene.eq(g),"expression_qc_pass"].iloc[0])
a_ci=a.dropna(subset=["Cirrhosis_vs_Normal_log2FC","CS_log2FC_CI_low","CS_log2FC_CI_high"])
b_ci=b.dropna(subset=["NR_vs_Response_log2FC","log2FC_CI_low","log2FC_CI_high"])
b_auc=b.dropna(subset=["AUC_response","AUC_CI_low","AUC_CI_high"])
check("CS_effect_within_CI",((a_ci.Cirrhosis_vs_Normal_log2FC>=a_ci.CS_log2FC_CI_low)&(a_ci.Cirrhosis_vs_Normal_log2FC<=a_ci.CS_log2FC_CI_high)).all())
check("TACE_effect_within_CI",((b_ci.NR_vs_Response_log2FC>=b_ci.log2FC_CI_low)&(b_ci.NR_vs_Response_log2FC<=b_ci.log2FC_CI_high)).all())
check("AUC_bounds",((b_auc.AUC_response>=0)&(b_auc.AUC_response<=1)&(b_auc.AUC_CI_low>=0)&(b_auc.AUC_CI_high<=1)&(b_auc.AUC_response>=b_auc.AUC_CI_low)&(b_auc.AUC_response<=b_auc.AUC_CI_high)).all())
cv=pd.read_csv(TAB/"TableS11_nested_CV_repeats.csv")
check("nested_CV_20_repeats",cv.groupby("model")["repeat"].nunique().eq(20).all(),str(cv.groupby("model").size().to_dict()))
sc=pd.read_json(BASE/"results"/"scrna_qc.json",typ="series")
check("single_cell_4729",int(sc.annotated_cells_used)==4729)
check("single_cell_3HCC_4iCCA",int(sc.HCC_patients)==3 and int(sc.iCCA_patients)==4)
tq=json.loads((BASE/"results"/"tcga_qc.json").read_text(encoding="utf-8"))
check("TCGA_matrix_20530x423",tq["expression_genes"]==20530 and tq["expression_samples_total"]==423,f"{tq['expression_genes']}x{tq['expression_samples_total']}")
check("TCGA_371_tumor_50_normal",tq["n_primary_tumor"]==371 and tq["n_normal"]==50)
check("TCGA_other_2_documented",tq["n_other_excluded"]==2 and len(tq["other_sample_ids"])==2,str(tq["other_sample_ids"]))
ish=pd.read_csv(TAB/"Table10_TCGA_Ishak_negative_control.csv")
check("TCGA_Ishak_matched",len(ish)==1 and int(ish.iloc[0].n)>0,f"n={int(ish.iloc[0].n)}")
cox=pd.read_csv(TAB/"Table11_TCGA_overall_survival_Cox.csv")
check("TCGA_OS_univariable_and_adjusted",set(cox.model)=={"Univariable","Adjusted_available_clinical"})
cp=pd.read_csv(TAB/"Table12_CellPhoneDB_COL18A1_integrin.csv")
check("CellPhoneDB_16_direct_results",len(cp)==16)
check("CellPhoneDB_alpha1beta1_replicated",len(cp[(cp.interacting_pair=="COL18A1_integrin_a1b1_complex")&(cp.permutation_p<.05)&(cp.interaction_mean>0)])==4)
check("CellPhoneDB_complete_outputs",all((BASE/"results"/"cellphonedb"/s/f"statistical_analysis_{k}_GSE125449.txt").exists() for s in ["HCC","all"] for k in ["means","pvalues","significant_means","interaction_scores"]))
check("Spatial_feasibility_recorded",(TAB/"TableS21_spatial_data_feasibility.csv").exists())
check("MR_feasibility_recorded",(TAB/"TableS26_COL18A1_MR_feasibility.csv").exists() and (BASE/"data"/"GTEx_v8_liver_egenes.json").exists())
check("Dimred_coordinates_4729",(BASE/"data"/"processed"/"GSE125449_dimred_coordinates.csv").exists() and len(pd.read_csv(BASE/"data"/"processed"/"GSE125449_dimred_coordinates.csv"))==4729)
figure_names=["Fig1_Study_design","Fig2_GSE89377_collagen_remodeling","Fig3_GSE104580_TACE_collagen","Fig4_Integrated_candidate_and_microenvironment","Fig5_GSE125449_single_cell_source","Fig6_TCGA_supportive_analyses","Fig7_CellPhoneDB_COL18A1_integrin","FigS1_sample_quality_control","FigS2_probe_sensitivity","FigS3_GSE125449_tSNE_COL18A1","FigS4_GSE125449_patient_distribution"]
for name in figure_names:
    for ext in ["pdf","svg","png","tiff"]: check(f"{name}_{ext}",(FIG/f"{name}.{ext}").exists() and (FIG/f"{name}.{ext}").stat().st_size>1000)
    with Image.open(FIG/f"{name}.png") as im: check(f"{name}_resolution",im.width>=2000 and im.width*im.height>=3000000,f"{im.width}x{im.height}")
wb=load_workbook(BASE/"results"/"生信分析结果总表.xlsx",read_only=True)
check("workbook_sheets",len(wb.sheetnames)>=15,str(len(wb.sheetnames)))
summary={"all_passed":all(x["passed"] for x in checks),"n_checks":len(checks),"n_failed":sum(not x["passed"] for x in checks),"checks":checks}
(BASE/"results"/"validation_summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps({"all_passed":summary["all_passed"],"n_checks":len(checks),"n_failed":summary["n_failed"]},ensure_ascii=False,indent=2))
if not summary["all_passed"]:
    print([x for x in checks if not x["passed"]])
    raise SystemExit(1)
