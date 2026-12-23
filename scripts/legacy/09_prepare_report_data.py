#!/usr/bin/env python3
"""从最终统计表提取报告所需数值，避免手工转录错误。"""
from pathlib import Path
import json
import pandas as pd
BASE=Path(__file__).resolve().parents[1]; TAB=BASE/"results"/"tables"; OUT=BASE/"report"
OUT.mkdir(exist_ok=True)
a=pd.read_csv(TAB/"Table2_GSE89377_collagen.csv").set_index("gene")
b=pd.read_csv(TAB/"Table3_GSE104580_collagen.csv").set_index("gene")
s=pd.read_csv(TAB/"Table4_GSE125449_celltype_summary.csv")
mod=pd.read_csv(TAB/"Table5_GSE104580_microenvironment_modules.csv").set_index("module")
mod893=pd.read_csv(TAB/"TableS18_GSE89377_microenvironment_modules.csv").set_index("module")
adj=pd.read_csv(TAB/"Table6_GSE104580_composition_adjusted_models.csv")
cv=pd.read_csv(TAB/"Table7_GSE104580_candidate_models_nestedCV.csv").set_index("model")
q=json.loads((BASE/"results"/"qc_summary.json").read_text())

def rec(df,g,cols): return {c:(None if pd.isna(df.loc[g,c]) else float(df.loc[g,c])) for c in cols}
def scr(scope,ct):
    r=s[(s.scope==scope)&(s.gene=="COL18A1")&(s.cell_type==ct)].iloc[0]
    return {"mean":float(r.mean_log2CPM1),"pct":float(r.pct_expressing),"n_cells":int(r.n_cells)}
def adjrec(model):
    r=adj[(adj.model==model)&(adj.term=="COL18A1")].iloc[0]
    return {c:float(r[c]) for c in ["OR_per_SD","OR_CI_low","OR_CI_high","pvalue"]}
tcga_file=BASE/"results"/"tcga_qc.json"
tcga={}
if tcga_file.exists():
    tq=json.loads(tcga_file.read_text(encoding="utf-8"))
    tn=pd.read_csv(TAB/"Table8_TCGA_tumor_normal.csv").set_index("gene")
    tm=pd.read_csv(TAB/"Table9_TCGA_microenvironment_correlations.csv").set_index("module")
    ish=pd.read_csv(TAB/"Table10_TCGA_Ishak_negative_control.csv").iloc[0]
    coxdf=pd.read_csv(TAB/"Table11_TCGA_overall_survival_Cox.csv")
    osdata=pd.read_csv(TAB/"TableS16_TCGA_OS_data.csv")
    phdf=pd.read_csv(TAB/"TableS15_TCGA_PH_assumption_check.csv")
    from statsmodels.duration.survfunc import survdiff
    stat,lrp=survdiff(osdata.OS_time_days,osdata.OS_event,osdata.COL18A1_group.eq("High").astype(int))
    def coxrec(model):
        r=coxdf[(coxdf.model==model)&(coxdf.term=="COL18A1_z")].iloc[0]
        return {c:(int(r[c]) if c in ["n","events"] else float(r[c])) for c in ["n","events","HR","HR_CI_low","HR_CI_high","pvalue"]}
    ph_uni=float(phdf[(phdf.model=="Univariable")&(phdf.term=="COL18A1_z")].PH_check_p.iloc[0])
    ph_adj=float(phdf[(phdf.model=="Adjusted_available_clinical")&(phdf.term=="COL18A1_z")].PH_check_p.iloc[0])
    tcga={"qc":tq,"COL18A1_tumor_normal":rec(tn,"COL18A1",["n_tumor","n_normal","n_pairs","paired_mean_difference","paired_difference_CI_low","paired_difference_CI_high","paired_Wilcoxon_p","paired_padj_BH"]),
          "endothelial":rec(tm,"Endothelial",["COL18A1_spearman_rho","pvalue","padj_BH","n_tumor"]),
          "ishak":{"n":int(ish.n),"rho":float(ish.spearman_rho),"p":float(ish.pvalue)},
          "os_univariable":coxrec("Univariable"),"os_adjusted":coxrec("Adjusted_available_clinical"),"logrank_p":float(lrp),"PH_min_p":float(phdf.PH_check_p.min()),"PH_COL18A1_univariable_p":ph_uni,"PH_COL18A1_adjusted_p":ph_adj}
cp={}
cpfile=TAB/"Table12_CellPhoneDB_COL18A1_integrin.csv"
if cpfile.exists():
    dcp=pd.read_csv(cpfile)
    def cprec(scope,direction):
        r=dcp[(dcp.scope==scope)&(dcp.direction==direction)&(dcp.interacting_pair=="COL18A1_integrin_a1b1_complex")].iloc[0]
        return {"mean":float(r.interaction_mean),"p":float(r.permutation_p),"padj":float(r.padj_BH_within_scope_all_CAF_TEC)}
    support=pd.read_csv(TAB/"TableS25_COL18A1_integrin_expression_support.csv")
    def pct(gene,ct):
        return float(support[(support.scope=="HCC")&(support.gene==gene)&(support.cell_type==ct)].pct_expressing.iloc[0])
    coll=pd.read_csv(TAB/"TableS23_CellPhoneDB_CAF_TEC_collagen.csv")
    cp={"HCC_CAF_TEC":cprec("HCC","CAF|TEC"),"HCC_TEC_CAF":cprec("HCC","TEC|CAF"),
        "all_CAF_TEC":cprec("all","CAF|TEC"),"all_TEC_CAF":cprec("all","TEC|CAF"),
        "HCC_significant_collagen_pairs":int(((coll.scope=="HCC")&coll.passes_p005).sum()),
        "pct":{g:{ct:pct(g,ct) for ct in ["CAF","TEC"]} for g in ["COL18A1","ITGA1","ITGB1"]}}
data={
 "qc":q,
 "tcga":tcga,
 "cellphone":cp,
 "fibrosis":{g:rec(a,g,["Cirrhosis_vs_Normal_log2FC","CS_log2FC_CI_low","CS_log2FC_CI_high","CS_pvalue","CS_padj_collagen","CS_padj_genomewide","stage_trend_rho","trend_padj_collagen","trend_padj_genomewide"]) for g in ["COL18A1","COL4A5","COL1A2","COL15A1","COL8A2","COL6A2","COL1A1"]},
 "tace":{g:rec(b,g,["NR_vs_Response_log2FC","log2FC_CI_low","log2FC_CI_high","pvalue","padj_collagen","padj_genomewide","AUC_response","AUC_CI_low","AUC_CI_high"]) for g in ["COL18A1","COL4A5","COL1A1","COL5A3"]},
 "scrna":{"all":{ct:scr("All",ct) for ct in ["CAF","TEC","Malignant cell","T cell","B cell","TAM"]},"hcc":{ct:scr("HCC",ct) for ct in ["CAF","TEC","Malignant cell","T cell","B cell","TAM"]}},
 "modules":{m:rec(mod,m,["COL18A1_spearman_rho","correlation_padj_BH","Response_minus_NR","difference_CI_low","difference_CI_high","group_padj_BH"]) for m in mod.index},
 "modules893":{m:rec(mod893,m,["COL18A1_spearman_rho","correlation_padj_BH","stage_trend_rho","stage_trend_padj_BH"]) for m in mod893.index},
 "adjusted":{"M1":adjrec("M1_COL18A1"),"M3":adjrec("M3_COL18A1_Endothelial"),"M4":adjrec("M4_COL18A1_Endothelial_CAF")},
 "cv":{m:rec(cv,m,["n_genes","apparent_AUC","nested_CV_AUC_mean","nested_CV_AUC_SD","nested_CV_AUC_2_5","nested_CV_AUC_97_5","sensitivity_mean","specificity_mean","paired_AUC_difference_vs_M1","Wilcoxon_p_vs_M1_exploratory"]) for m in cv.index}
}
(OUT/"report_data.json").write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding="utf-8")
print(OUT/"report_data.json")
