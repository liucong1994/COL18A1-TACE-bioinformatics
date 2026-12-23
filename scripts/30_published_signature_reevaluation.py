#!/usr/bin/env python3
"""Common-framework re-evaluation of published GSE104580-derived gene sets.
This does not reproduce the original ANN/SVM/TFS models and cannot remove their original feature-selection leakage.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold,GridSearchCV
from sklearn.metrics import roc_auc_score

BASE=Path(__file__).resolve().parents[1]; OLD=BASE.parent/"生信分析_论文级成果包"
OUT=BASE/"results"/"JHC_final"/"published_signature_reevaluation"; OUT.mkdir(parents=True,exist_ok=True)
X=pd.read_pickle(OLD/"data"/"processed"/"GSE104580_gene_expression.pkl").T
meta=pd.read_pickle(OLD/"data"/"processed"/"GSE104580_metadata.pkl").set_index("sample").loc[X.index]
y=meta.group.eq("Response").astype(int).to_numpy()
S=pd.read_csv(OLD/"results"/"tables"/"TableS8_GSE104580_module_scores.csv").set_index("sample").loc[X.index]
base_features=["Endothelial","CAF_myofibroblast"]
Z=pd.concat([X,S[base_features]],axis=1)
sets={
 "ANN4":{"genes":["S100A9","COLEC12","IFIT1","TREM1"],"published_model":"Artificial neural network","published_AUC":"0.887 training; 0.765 internal split validation","doi":"10.3389/fgene.2022.993509","pmid":"36685822"},
 "SVM10":{"genes":["AQP1","FABP4","HERC6","LOX","PEG10","S100A8","SPARCL1","TIAM1","TSPAN8","TYRO3"],"published_model":"Linear support vector machine","published_AUC":"0.944 development cohort","doi":"10.1155/2022/3822773","pmid":"35111225"},
 "TFS5":{"genes":["ADH1C","CXCL11","EMCN","SPARCL1","LIN28B"],"published_model":"Five-gene logistic TACE failure signature","published_AUC":"0.916 apparent GSE104580","doi":"10.2147/JHC.S480540","pmid":"39619603"}
}
for v in sets.values(): assert all(g in Z.columns for g in v["genes"])
prior=pd.read_csv(BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_nestedCV_predictions.csv")
baseline={(int(r.repeat),r.sample):r.baseline_probability for r in prior.itertuples()}

def midrank(x):
    x=np.asarray(x,float); order=np.argsort(x); sx=x[order]; n=len(x); out=np.empty(n); i=0
    while i<n:
        j=i
        while j<n and sx[j]==sx[i]: j+=1
        out[order[i:j]]=0.5*(i+j-1)+1; i=j
    return out

def delong(y,p0,p1):
    pos=np.where(y==1)[0]; neg=np.where(y==0)[0]; m=len(pos); n=len(neg); preds=np.vstack([p0,p1])
    tx=[];ty=[];tz=[]
    for p in preds:
        tx.append(midrank(p[pos]));ty.append(midrank(p[neg]));tz.append(midrank(p))
    tx=np.array(tx);ty=np.array(ty);tz=np.array(tz)
    auc=tz[:,:m].sum(axis=1)/m/n-(m+1)/(2*n)
    v01=(tz[:,:m]-tx)/n;v10=1-(tz[:,m:]-ty)/m
    cov=np.atleast_2d(np.cov(v01))/m+np.atleast_2d(np.cov(v10))/n
    delta=auc[1]-auc[0];se=float(np.sqrt(max(cov[0,0]+cov[1,1]-2*cov[0,1],0)))
    return delta,se,float(2*stats.norm.sf(abs(delta/se))) if se else np.nan

rows=[];predrows=[]
for rep in range(20):
    outer=StratifiedKFold(n_splits=10,shuffle=True,random_state=20261217+rep)
    samples=X.index.to_numpy(); probs={}
    for name,info in sets.items():
        probs[name]=np.full(len(y),np.nan);probs[name+"_plus_context"]=np.full(len(y),np.nan)
    for fold,(tr,te) in enumerate(outer.split(Z,y),start=1):
        inner=StratifiedKFold(n_splits=5,shuffle=True,random_state=91000+rep)
        for name,info in sets.items():
            for suffix,features in [("",info["genes"]),("_plus_context",base_features+info["genes"])]:
                xx=Z[features].to_numpy();pipe=Pipeline([("scale",StandardScaler()),("lr",LogisticRegression(max_iter=3000))])
                grid=GridSearchCV(pipe,{"lr__C":[.01,.1,1,10]},scoring="roc_auc",cv=inner,n_jobs=1)
                grid.fit(xx[tr],y[tr]);probs[name+suffix][te]=grid.predict_proba(xx[te])[:,1]
    for name in sets:
        for suffix in ["","_plus_context"]:
            assert np.isfinite(probs[name+suffix]).all()
            p=probs[name+suffix]; b=np.array([baseline[(rep+1,s)] for s in samples])
            delta,se,pv=delong(y,b,p) if suffix else (np.nan,np.nan,np.nan)
            rows.append({"repeat":rep+1,"signature":name,"model":"Published gene set" if not suffix else "Molecular context + published gene set",
                "AUC":roc_auc_score(y,p),"baseline_AUC":roc_auc_score(y,b),"delta_AUC_over_context":roc_auc_score(y,p)-roc_auc_score(y,b) if suffix else np.nan,
                "DeLong_SE":se,"DeLong_p":pv,"n_genes":len(sets[name]["genes"])})
        for i,sample in enumerate(samples):
            predrows.append({"repeat":rep+1,"sample":sample,"response":y[i],"signature":name,"gene_set_probability":probs[name][i],
                "context_plus_gene_set_probability":probs[name+"_plus_context"][i],"context_baseline_probability":baseline[(rep+1,sample)]})
res=pd.DataFrame(rows);res.to_csv(OUT/"Published_signature_nestedCV_repeats.csv",index=False)
pd.DataFrame(predrows).to_csv(OUT/"Published_signature_nestedCV_predictions.csv",index=False)

# Repeat-1 patient bootstrap for the increment over the same molecular context.
pred=pd.DataFrame(predrows);rng=np.random.default_rng(20261222);bootrows=[]
for name in sets:
    q=pred[(pred.repeat==1)&(pred.signature==name)]
    for b in range(2000):
        idx=rng.integers(0,len(q),len(q)); yy=q.response.to_numpy()[idx]
        if len(np.unique(yy))<2:continue
        p0=q.context_baseline_probability.to_numpy()[idx];p1=q.context_plus_gene_set_probability.to_numpy()[idx]
        bootrows.append({"signature":name,"bootstrap":b+1,"delta_AUC":roc_auc_score(yy,p1)-roc_auc_score(yy,p0)})
boot=pd.DataFrame(bootrows);boot.to_csv(OUT/"Published_signature_deltaAUC_bootstrap_repeat1.csv",index=False)
summary={"design":"Fixed published gene lists re-evaluated using the same 20 repeats of nested 10-fold/five-fold logistic CV and identical folds",
    "important_limit":"This is not reproduction of original ANN/SVM/TFS algorithms. Because gene lists were selected using GSE104580, nested CV of the fixed lists cannot eliminate original feature-selection optimism. No independent TACE-response validation is claimed.",
    "clinical_baseline_status":"Not estimable in GSE104580; context means endothelial + CAF/myofibroblast molecular modules only","signatures":{}}
for name,info in sets.items():
    g=res[(res.signature==name)&(res.model=="Published gene set")];h=res[(res.signature==name)&(res.model!="Published gene set")]
    first=h[h.repeat==1].iloc[0];bb=boot[boot.signature==name].delta_AUC
    summary["signatures"][name]={**info,"genes_available_n":len(info["genes"]),
        "gene_set_mean_OOF_AUC":float(g.AUC.mean()),"gene_set_repeat_2_5":float(g.AUC.quantile(.025)),"gene_set_repeat_97_5":float(g.AUC.quantile(.975)),
        "context_plus_gene_set_mean_OOF_AUC":float(h.AUC.mean()),"context_plus_gene_set_repeat_2_5":float(h.AUC.quantile(.025)),"context_plus_gene_set_repeat_97_5":float(h.AUC.quantile(.975)),
        "mean_delta_AUC_over_context":float(h.delta_AUC_over_context.mean()),"delta_repeat_2_5":float(h.delta_AUC_over_context.quantile(.025)),"delta_repeat_97_5":float(h.delta_AUC_over_context.quantile(.975)),
        "delta_repeat_wilcoxon_p":float(stats.wilcoxon(h.delta_AUC_over_context).pvalue),"repeat1_delta_AUC":float(first.delta_AUC_over_context),
        "repeat1_DeLong_p":float(first.DeLong_p),"repeat1_bootstrap_2_5":float(bb.quantile(.025)),"repeat1_bootstrap_97_5":float(bb.quantile(.975))}
(OUT/"Published_signature_reevaluation_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
pd.DataFrame([{"signature":k,**{kk:vv for kk,vv in v.items() if kk!="genes"},"genes":";".join(v["genes"])} for k,v in summary["signatures"].items()]).to_csv(OUT/"Published_signature_reevaluation_summary.csv",index=False)
print(json.dumps(summary,indent=2))
