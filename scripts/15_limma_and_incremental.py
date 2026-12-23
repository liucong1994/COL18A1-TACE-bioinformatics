#!/usr/bin/env python3
"""Reviewer-driven limma sensitivity, data-availability accounting and molecular-context increment."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma
from scipy.optimize import brentq
from statsmodels.stats.multitest import multipletests
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, GridSearchCV
from sklearn.metrics import roc_auc_score

BASE=Path(__file__).resolve().parents[1]
OLD=BASE.parent/"生信分析_论文级成果包"
OUT=BASE/"results"/"reviewer_extensions"; OUT.mkdir(parents=True,exist_ok=True)
PROC=OLD/"data"/"processed"; TAB=OLD/"results"/"tables"

# Python implementation of limma fitFDist for equal residual degrees of freedom.
def logmdigamma(x): return digamma(x)-np.log(x)
def trigamma_inverse(x):
    if x<1e-6: return 1/x
    if x>1e7: return 1/np.sqrt(x)
    # Same parameterization as limma: solve trigamma(y)=x.
    f=lambda y: polygamma(1,y)-x
    return brentq(f,1e-8,1e8)

def fit_fdist(variances,df):
    x=np.asarray(variances,float); ok=np.isfinite(x)&(x>-1e-15)
    x=x[ok]; n=len(x)
    med=np.median(x)
    if med==0: med=1.0
    x=np.maximum(x,1e-5*med)
    z=np.log(x); e=z+logmdigamma(df/2)
    emean=e.mean(); evar=((e-emean)**2).sum()/(n-1)-polygamma(1,df/2)
    if evar>0:
        df2=2*trigamma_inverse(evar); scale=float(np.exp(emean-logmdigamma(df2/2)))
    else:
        df2=np.inf; scale=float(x.mean())
    return scale,df2,emean,evar

def limma_two_group(X,g1,g0,label):
    a=X.loc[g1].to_numpy(float); b=X.loc[g0].to_numpy(float)
    effect=a.mean(axis=0)-b.mean(axis=0)
    va=a.var(axis=0,ddof=1); vb=b.var(axis=0,ddof=1)
    df=len(g1)+len(g0)-2
    s2=((len(g1)-1)*va+(len(g0)-1)*vb)/df
    scale,df0,emean,evar=fit_fdist(s2,df)
    post=(df0*scale+df*s2)/(df0+df)
    se=np.sqrt(post*(1/len(g1)+1/len(g0)))
    tstat=effect/se
    dft=df+df0
    if np.isfinite(dft):
        p=2*stats.t.sf(np.abs(tstat),dft); crit=stats.t.ppf(.975,dft)
    else:
        p=2*stats.norm.sf(np.abs(tstat)); crit=stats.norm.ppf(.975)
    return pd.DataFrame({"gene":X.columns,"contrast":label,"log2FC":effect,
        "CI_low":effect-crit*se,"CI_high":effect+crit*se,"residual_variance":s2,
        "moderated_t":tstat,"moderated_p":p,"df_residual":df,"df_prior":df0,
        "df_total":dft,"prior_variance":scale,"prior_df":df0})

def bh(v): return multipletests(np.asarray(v,float),method="fdr_bh")[1]
def save_limma(dataset,contrast_results,original_collagen_path,original_full_path):
    full=pd.concat(contrast_results,ignore_index=True)
    prior=full[["contrast","prior_variance","prior_df","df_residual"]].drop_duplicates()
    prior.insert(0,"dataset",dataset); prior.to_csv(OUT/f"{dataset}_limma_prior_parameters.csv",index=False)
    oldfull=pd.read_csv(original_full_path)
    oldfull=oldfull.drop(columns=[c for c in oldfull.columns if c.startswith("limma_")],errors="ignore")
    full.to_csv(OUT/f"{dataset}_limma_genomewide.csv",index=False)
    for contrast,g in full.groupby("contrast"):
        pcol="moderated_p"; g=g.copy(); g["QC_pass"]=oldfull.QC_pass.to_numpy()
        g["limma_padj_genomewide"]=np.nan; ok=g.QC_pass&g[pcol].notna(); g.loc[ok,"limma_padj_genomewide"]=bh(g.loc[ok,pcol])
        g.to_csv(OUT/f"{dataset}_{contrast}_limma_genomewide.csv",index=False)
    col=pd.read_csv(original_collagen_path)
    col=col.merge(full,on="gene",how="left",validate="one_to_many" if len(contrast_results)>1 else "one_to_one")
    for contrast in col.contrast.dropna().unique():
        mask=col.contrast.eq(contrast)&col.moderated_p.notna()
        col.loc[mask,"limma_padj_collagen"]=bh(col.loc[mask,"moderated_p"])
    for contrast,g in full.groupby("contrast"):
        q=g.set_index("gene")
        mapping={"CS":"CS_padj_genomewide","CH":"CH_padj_genomewide","NR_vs_R":"padj"}
        source=mapping.get(contrast)
        if source:
            qq=pd.read_csv(OUT/f"{dataset}_{contrast}_limma_genomewide.csv").set_index("gene").limma_padj_genomewide
            col.loc[col.contrast.eq(contrast),"limma_padj_genomewide"]=col.loc[col.contrast.eq(contrast),"gene"].map(qq)
    col.to_csv(OUT/f"{dataset}_limma_collagen.csv",index=False)

X893=pd.read_pickle(PROC/"GSE89377_gene_expression.pkl").T
m893=pd.read_pickle(PROC/"GSE89377_metadata.pkl").set_index("sample").loc[X893.index]
N=m893.index[m893.group.eq("Normal")]; CH=m893.index[m893.group.eq("Chronic_hepatitis")]; CS=m893.index[m893.group.eq("Cirrhosis")]
save_limma("GSE89377",[limma_two_group(X893,CS,N,"CS"),limma_two_group(X893,CH,N,"CH")],TAB/"Table2_GSE89377_collagen.csv",OLD/"results"/"full_tables"/"GSE89377_genewise_statistics.csv")
X=pd.read_pickle(PROC/"GSE104580_gene_expression.pkl").T
meta=pd.read_pickle(PROC/"GSE104580_metadata.pkl").set_index("sample").loc[X.index]
R=meta.index[meta.group.eq("Response")]; NR=meta.index[meta.group.eq("Nonresponse")]
save_limma("GSE104580",[limma_two_group(X,NR,R,"NR_vs_R")],TAB/"Table3_GSE104580_collagen.csv",OLD/"results"/"full_tables"/"GSE104580_genewise_statistics.csv")

# Individual-level clinical-field availability; unavailable variables are not imputed or imported from other cohorts.
variables=["Age","Sex","Etiology","BCLC stage","Child-Pugh class","AFP","Tumor size","Tumor number","TACE technical protocol","TACE response label"]
rows=[]
for v in variables:
    n=147 if v=="TACE response label" else 0
    rows.append({"characteristic":v,"available_n":n,"missing_n":147-n,"missing_percent":100*(147-n)/147,
        "source":"GSE104580 GEO series matrix","status":"Available" if n else "Not available at individual level",
        "note":"Submitter-supplied label; no independent radiologic re-adjudication" if n else "No imputation; no cross-cohort substitution"})
pd.DataFrame(rows).to_csv(OUT/"GSE104580_clinical_data_availability.csv",index=False)
ishak=pd.read_csv(TAB/"TableS14_TCGA_Ishak_patient_data.csv")
n_total=371; n_avail=ishak.COL18A1.notna().sum()
pd.DataFrame([{"dataset":"TCGA-LIHC primary tumors","n_total":n_total,"Ishak_available_n":n_avail,
    "Ishak_missing_n":n_total-n_avail,"Ishak_missing_percent":100*(n_total-n_avail)/n_total,
    "source_field":"fibrosis_ishak_score"}]).to_csv(OUT/"TCGA_Ishak_missingness.csv",index=False)

# Nested-CV increment over molecular context, explicitly not a clinical baseline model.
S=pd.read_csv(TAB/"TableS8_GSE104580_module_scores.csv").set_index("sample").loc[X.index]
y=meta.group.eq("Response").astype(int)
Z=pd.concat([X[["COL18A1"]],S[["Endothelial","CAF_myofibroblast"]]],axis=1)
base_features=["Endothelial","CAF_myofibroblast"]; full_features=["COL18A1"]+base_features

def nri_idi(ytrue,old,new):
    ytrue=np.asarray(ytrue); old=np.asarray(old); new=np.asarray(new)
    event=ytrue==1; up=new>old
    nri=(up[event].mean()-(~up[event]).mean())+((~up[~event]).mean()-up[~event].mean())
    idi=(new[event].mean()-old[event].mean())-(new[~event].mean()-old[~event].mean())
    return float(nri),float(idi)

cvrows=[]; predrows=[]
for rep in range(20):
    outer=StratifiedKFold(n_splits=10,shuffle=True,random_state=20261217+rep)
    oldp=np.full(len(y),np.nan); newp=np.full(len(y),np.nan)
    for tr,te in outer.split(Z,y):
        inner=StratifiedKFold(n_splits=5,shuffle=True,random_state=91000+rep)
        for features,target in [(base_features,oldp),(full_features,newp)]:
            xx=Z[features].to_numpy()
            pipe=Pipeline([("scale",StandardScaler()),("lr",LogisticRegression(max_iter=3000))])
            grid=GridSearchCV(pipe,{"lr__C":[.01,.1,1,10]},scoring="roc_auc",cv=inner,n_jobs=1)
            grid.fit(xx[tr],y.to_numpy()[tr]); target[te]=grid.predict_proba(xx[te])[:,1]
    nri,idi=nri_idi(y,oldp,newp)
    a0=roc_auc_score(y,oldp); a1=roc_auc_score(y,newp)
    cvrows.append({"repeat":rep+1,"baseline":"Endothelial_CAF","full":"COL18A1_Endothelial_CAF",
        "AUC_baseline":a0,"AUC_full":a1,"delta_AUC":a1-a0,"continuous_NRI":nri,"IDI":idi})
    for sample,truth,p0,p1 in zip(Z.index,y,oldp,newp):
        predrows.append({"repeat":rep+1,"sample":sample,"response":truth,"baseline_probability":p0,"full_probability":p1})
cv=pd.DataFrame(cvrows); cv.to_csv(OUT/"Molecular_context_increment_nestedCV_repeats.csv",index=False)
pred=pd.DataFrame(predrows); pred.to_csv(OUT/"Molecular_context_increment_nestedCV_predictions.csv",index=False)

# Patient-bootstrap sensitivity using the fixed first repeat; no model refitting.
boot=[]; first=pred[pred.repeat.eq(1)].set_index("sample"); yy=y.to_numpy(); rng=np.random.default_rng(42)
for b in range(2000):
    idx=rng.integers(0,len(y),len(y)); truth=yy[idx]
    if len(np.unique(truth))<2: continue
    p0=first.baseline_probability.to_numpy()[idx]; p1=first.full_probability.to_numpy()[idx]
    nri,idi=nri_idi(truth,p0,p1)
    boot.append({"bootstrap":b+1,"delta_AUC":roc_auc_score(truth,p1)-roc_auc_score(truth,p0),"continuous_NRI":nri,"IDI":idi})
boot=pd.DataFrame(boot); boot.to_csv(OUT/"Molecular_context_increment_bootstrap_repeat1.csv",index=False)
summary={}
for metric in ["delta_AUC","continuous_NRI","IDI"]:
    summary[metric]={"mean":float(cv[metric].mean()),"repeat_percentile_2_5":float(cv[metric].quantile(.025)),
        "repeat_percentile_97_5":float(cv[metric].quantile(.975)),
        "repeat1_bootstrap_2_5":float(boot[metric].quantile(.025)),"repeat1_bootstrap_97_5":float(boot[metric].quantile(.975))}
summary["paired_wilcoxon_delta_AUC_p"]=float(stats.wilcoxon(cv.delta_AUC).pvalue)
summary["baseline_model"]="Endothelial + CAF/myofibroblast (molecular context, not clinical covariates)"
summary["full_model"]="COL18A1 + endothelial + CAF/myofibroblast"
summary["n_repeats"]=20; summary["outer_folds"]=10; summary["inner_folds"]=5
summary["clinical_model_status"]="Not estimable: no individual-level clinical covariates in GSE104580"
(OUT/"Molecular_context_increment_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
for dataset in ["GSE89377","GSE104580"]:
    col=pd.read_csv(OUT/f"{dataset}_limma_collagen.csv")
    print(dataset,col[col.gene.eq("COL18A1")].to_string(index=False))
