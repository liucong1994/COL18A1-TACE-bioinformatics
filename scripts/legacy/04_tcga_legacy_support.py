#!/usr/bin/env python3
"""TCGA-LIHC legacy HiSeqV2：四项支持性验证，表达量不得重复log转换。"""
from pathlib import Path
import json, re
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.duration.hazard_regression import PHReg

BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"; OUT=BASE/"results"/"tables"; PROC=BASE/"data"/"processed"
OUT.mkdir(parents=True,exist_ok=True); PROC.mkdir(parents=True,exist_ok=True)
MODULES=json.loads((BASE/"results"/"module_definitions.json").read_text(encoding="utf-8"))
CANDIDATES=["COL18A1","COL4A5","COL1A1"]
GENES=sorted(set(CANDIDATES+[g for v in MODULES.values() for g in v]))

expr=pd.read_csv(RAW/"TCGA.LIHC.sampleMap_HiSeqV2.gz",sep="\t",index_col=0).T
expr=expr[~expr.index.duplicated(keep="first")]
assert expr.columns.is_unique, "Duplicated gene symbols require an explicit collapse rule"
avail=[g for g in GENES if g in expr.columns]
E=pd.DataFrame({g:pd.to_numeric(expr[g],errors="coerce") for g in avail},index=expr.index)
E["patient"]=E.index.str[:12]
E["sample_type"]=np.where(E.index.str[13:15]=="01","Primary_tumor",np.where(E.index.str[13:15]=="11","Solid_tissue_normal","Other"))
E["analysis_include"]=E.sample_type.ne("Other")
E[["patient","sample_type","analysis_include"]].to_csv(OUT/"TableS19_TCGA_sample_flow.csv")
T=E[E.sample_type.eq("Primary_tumor")].copy(); N=E[E.sample_type.eq("Solid_tissue_normal")].copy()
E.to_pickle(PROC/"TCGA_LIHC_gene_panel.pkl")
qc={"dataset":"TCGA-LIHC legacy HiSeqV2","expression_genes":int(expr.shape[1]),"expression_samples_total":int(expr.shape[0]),
    "n_primary_tumor":len(T),"n_normal":len(N),"n_other_excluded":int(E.sample_type.eq("Other").sum()),
    "other_sample_ids":E.index[E.sample_type.eq("Other")].tolist(),"genes_mapped":avail,
    "expression_scale":"UCSC Xena legacy HiSeqV2 log2(RSEM normalized expression+1); no additional transformation",
    "expression_quantiles":np.nanquantile(expr.values,[0,.25,.5,.75,.99,1]).tolist(),
    "missing_fraction":float(expr.isna().mean().mean())}

# 1. Tumor-normal, paired only when the same patient is confirmed.
rows=[]
for g in CANDIDATES:
    common=sorted(set(T.patient)&set(N.patient))
    tt=T.set_index("patient").loc[common,g]; nn=N.set_index("patient").loc[common,g]
    delta=tt.values-nn.values
    welch=stats.ttest_ind(T[g],N[g],equal_var=False)
    paired=stats.wilcoxon(tt,nn)
    se=delta.std(ddof=1)/np.sqrt(len(delta)); crit=stats.t.ppf(.975,len(delta)-1)
    rows.append({"gene":g,"n_tumor":len(T),"n_normal":len(N),"n_pairs":len(common),
        "mean_tumor_log2RSEM1":T[g].mean(),"mean_normal_log2RSEM1":N[g].mean(),
        "tumor_minus_normal_unpaired":T[g].mean()-N[g].mean(),"unpaired_Welch_p":welch.pvalue,
        "paired_mean_difference":delta.mean(),"paired_difference_CI_low":delta.mean()-crit*se,
        "paired_difference_CI_high":delta.mean()+crit*se,"paired_Wilcoxon_p":paired.pvalue})
res=pd.DataFrame(rows); res["paired_padj_BH"]=multipletests(res.paired_Wilcoxon_p,method="fdr_bh")[1]
res.to_csv(OUT/"Table8_TCGA_tumor_normal.csv",index=False)

# 2. Microenvironment modules within primary tumors.
def z(s): return (s-s.mean())/s.std(ddof=0)
S=pd.DataFrame(index=T.index); used={}
for m,genes in MODULES.items():
    gg=[g for g in genes if g in T.columns and T[g].std(ddof=0)>0]; used[m]=gg
    S[m]=pd.concat([z(T[g]) for g in gg],axis=1).mean(axis=1)
S.insert(0,"patient",T.patient); S.insert(0,"sample",T.index)
S.to_csv(OUT/"TableS13_TCGA_module_scores.csv",index=False)
rows=[]
for m in MODULES:
    rho,p=stats.spearmanr(T.COL18A1,S[m])
    rows.append({"module":m,"n_markers_used":len(used[m]),"markers_used":";".join(used[m]),"COL18A1_spearman_rho":rho,"pvalue":p,"n_tumor":len(T)})
mod=pd.DataFrame(rows); mod["padj_BH"]=multipletests(mod.pvalue,method="fdr_bh")[1]
mod.to_csv(OUT/"Table9_TCGA_microenvironment_correlations.csv",index=False)

# Clinical matrix: inspect and map actual column names.
clin=pd.read_csv(RAW/"TCGA.LIHC.sampleMap_LIHC_clinicalMatrix",sep="\t",low_memory=False)
clin.columns=[c.strip() for c in clin.columns]
idcol=next((c for c in ["sampleID","sample","_PATIENT","submitter_id","bcr_patient_barcode"] if c in clin.columns),clin.columns[0])
clin["patient"]=clin[idcol].astype(str).str[:12]
clin=clin[~clin.patient.duplicated(keep="first")].copy()
cols_used={"patient_id_source":idcol}

# 3. Ishak fibrosis negative control.
ishak_cols=[c for c in clin.columns if "ishak" in c.lower()]
ishak_summary={"columns_detected":ishak_cols}
if ishak_cols:
    c=ishak_cols[0]; cols_used["Ishak"]=c
    def parse_ishak(v):
        if pd.isna(v): return np.nan
        if isinstance(v,(int,float,np.number)): return float(v)
        s=str(v).strip()
        if not s or s.lower() in ["nan","unknown","not available"]: return np.nan
        if s.startswith("1,2"): return 1.5
        if s.startswith("3,4"): return 3.5
        m=re.search(r"[0-6]",s); return float(m.group()) if m else np.nan
    ph=clin[["patient",c]].copy(); ph["Ishak_numeric"]=ph[c].map(parse_ishak)
    d=T[["patient","COL18A1"]].drop_duplicates("patient").merge(ph,on="patient").dropna(subset=["Ishak_numeric"])
    rho,p=stats.spearmanr(d.COL18A1,d.Ishak_numeric)
    pd.DataFrame([{"n":len(d),"source_column":c,"spearman_rho":rho,"pvalue":p,
        "Ishak_distribution":json.dumps(d.Ishak_numeric.value_counts().sort_index().to_dict())}]).to_csv(OUT/"Table10_TCGA_Ishak_negative_control.csv",index=False)
    d.to_csv(OUT/"TableS14_TCGA_Ishak_patient_data.csv",index=False)
    ishak_summary.update({"n":len(d),"rho":rho,"p":p})
else:
    pd.DataFrame([{"status":"Ishak column not found"}]).to_csv(OUT/"Table10_TCGA_Ishak_negative_control.csv",index=False)

# 4. Overall survival: continuous expression primary, median split for figure only.
timecol=next((c for c in ["OS.time","OS_time"] if c in clin.columns),None)
eventcol=next((c for c in ["OS","OS_event","death_from_cancer","vital_status"] if c in clin.columns),None)
deathcol="days_to_death" if "days_to_death" in clin.columns else None
followcol="days_to_last_followup" if "days_to_last_followup" in clin.columns else None
agecol=next((c for c in clin.columns if c.lower() in ["age_at_initial_pathologic_diagnosis","age_at_diagnosis","age_at_index"]),None)
sexcol=next((c for c in clin.columns if c.lower() in ["gender","sex"]),None)
stagecol=next((c for c in clin.columns if "tumor_stage" in c.lower() or c.lower() in ["ajcc_pathologic_stage","pathologic_stage"]),None)
cols_used.update({"OS_time":timecol or "derived: days_to_death if DECEASED else days_to_last_followup","OS_event":eventcol,"age":agecol,"sex":sexcol,"stage":stagecol})
if (timecol or (deathcol and followcol)) and eventcol:
    d=T[["patient","COL18A1"]].drop_duplicates("patient").merge(clin,on="patient",how="inner")
    if d[eventcol].dtype==object:
        d["OS_event"]=d[eventcol].astype(str).str.lower().map({"1":1,"0":0,"dead":1,"deceased":1,"alive":0,"living":0})
    else: d["OS_event"]=pd.to_numeric(d[eventcol],errors="coerce")
    if timecol:
        d["OS_time_days"]=pd.to_numeric(d[timecol],errors="coerce")
    else:
        death_time=pd.to_numeric(d[deathcol],errors="coerce")
        follow_time=pd.to_numeric(d[followcol],errors="coerce")
        d["OS_time_days"]=np.where(d.OS_event.eq(1),death_time,follow_time)
    d=d.dropna(subset=["OS_time_days","OS_event"]); d=d[d.OS_time_days>0].copy(); d["COL18A1_z"]=z(d.COL18A1)
    if agecol:
        d["age_years"]=pd.to_numeric(d[agecol],errors="coerce")
        if d.age_years.median()>120: d["age_years"]=d.age_years/365.25
    if sexcol: d["male"]=d[sexcol].astype(str).str.lower().map({"male":1,"female":0})
    if stagecol:
        def stage_num(v):
            s=str(v).lower()
            if "iv" in s: return 4.0
            if "iii" in s: return 3.0
            if "ii" in s: return 2.0
            if "i" in s: return 1.0
            return np.nan
        d["stage_numeric"]=d[stagecol].map(stage_num)
    def cox(data,terms,label):
        dd=data.dropna(subset=terms+["OS_time_days","OS_event"]).copy()
        fit=PHReg(dd.OS_time_days,dd[terms],status=dd.OS_event).fit(); ci=fit.conf_int(); out=[]
        for i,term in enumerate(terms):
            out.append({"model":label,"term":term,"n":len(dd),"events":int(dd.OS_event.sum()),"HR":np.exp(fit.params[i]),
                        "HR_CI_low":np.exp(ci[i,0]),"HR_CI_high":np.exp(ci[i,1]),"pvalue":fit.pvalues[i]})
        # Schoenfeld residual-time correlation as an exploratory PH check.
        beta=fit.params; risk_score=np.exp(dd[terms].values@beta); phrows=[]
        for ti,term in enumerate(terms):
            residuals=[]; times=[]
            for idx in dd.index[dd.OS_event.eq(1)]:
                t0=dd.loc[idx,"OS_time_days"]; risk=dd.OS_time_days.ge(t0).values; w=risk_score*risk
                expected=(dd[terms].values*w[:,None]).sum(axis=0)/w.sum()
                residuals.append(dd.loc[idx,terms].values[ti]-expected[ti]); times.append(t0)
            rho,p=stats.spearmanr(times,residuals)
            phrows.append({"model":label,"term":term,"PH_residual_time_rho":rho,"PH_check_p":p})
        return out,phrows
    out,phrows=cox(d,["COL18A1_z"],"Univariable")
    terms=["COL18A1_z"]+(["age_years"] if agecol else [])+(["male"] if sexcol else [])+(["stage_numeric"] if stagecol else [])
    if len(terms)>1:
        o,p=cox(d,terms,"Adjusted_available_clinical"); out+=o; phrows+=p
    pd.DataFrame(out).to_csv(OUT/"Table11_TCGA_overall_survival_Cox.csv",index=False)
    pd.DataFrame(phrows).to_csv(OUT/"TableS15_TCGA_PH_assumption_check.csv",index=False)
    d["COL18A1_group"]=np.where(d.COL18A1>=d.COL18A1.median(),"High","Low")
    d[["patient","COL18A1","COL18A1_group","OS_time_days","OS_event"]].to_csv(OUT/"TableS16_TCGA_OS_data.csv",index=False)
    qc["OS_n"]=len(d); qc["OS_events"]=int(d.OS_event.sum())
else:
    pd.DataFrame([{"status":"OS columns not found"}]).to_csv(OUT/"Table11_TCGA_overall_survival_Cox.csv",index=False)
qc["Ishak"]=ishak_summary; qc["clinical_columns_used"]=cols_used
(BASE/"results"/"tcga_qc.json").write_text(json.dumps(qc,ensure_ascii=False,indent=2),encoding="utf-8")
pd.DataFrame([{"role":k,"column":v} for k,v in cols_used.items()]).to_csv(OUT/"TableS20_TCGA_clinical_column_map.csv",index=False)
print(json.dumps(qc,ensure_ascii=False,indent=2),flush=True)
