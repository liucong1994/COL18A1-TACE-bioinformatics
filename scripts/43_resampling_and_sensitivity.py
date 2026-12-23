#!/usr/bin/env python3
"""Patient-bootstrap OOB inference, module provenance and protein sensitivity analyses."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold,GridSearchCV
from sklearn.metrics import roc_auc_score
BASE=Path(__file__).resolve().parents[1];OLD=BASE.parent/"生信分析_论文级成果包";OUT=BASE/"results"/"JHC_final"/"resampling_sensitivity";OUT.mkdir(parents=True,exist_ok=True)
X=pd.read_pickle(OLD/"data"/"processed"/"GSE104580_gene_expression.pkl").T
meta=pd.read_pickle(OLD/"data"/"processed"/"GSE104580_metadata.pkl").set_index("sample").loc[X.index]
y=meta.group.eq("Response").astype(int).to_numpy();samples=X.index.to_numpy();n=len(y)
S=pd.read_csv(OLD/"results"/"tables"/"TableS8_GSE104580_module_scores.csv").set_index("sample").loc[X.index]
Z=pd.concat([X,S],axis=1);base=["Endothelial","CAF_myofibroblast"];full=["COL18A1"]+base
# Full-pipeline patient bootstrap: duplicated patients are grouped in inner CV; OOB patients never occur in training.
rows=[];rng=np.random.default_rng(20261222)
for b in range(500):
    tr=rng.integers(0,n,n);te=np.setdiff1d(np.arange(n),np.unique(tr))
    if len(te)<10 or len(np.unique(y[te]))<2 or len(np.unique(y[tr]))<2:continue
    rec={"bootstrap":b+1,"n_oob":len(te),"oob_responders":int(y[te].sum())}
    for model,features in [("baseline",base),("full",full)]:
        xx=Z[features].to_numpy();inner=StratifiedGroupKFold(n_splits=5,shuffle=True,random_state=91000+b)
        splits=list(inner.split(xx[tr],y[tr],groups=samples[tr]))
        pipe=Pipeline([("scale",StandardScaler()),("lr",LogisticRegression(max_iter=3000))])
        grid=GridSearchCV(pipe,{"lr__C":[.01,.1,1,10]},scoring="roc_auc",cv=splits,n_jobs=1)
        grid.fit(xx[tr],y[tr]);p=grid.predict_proba(xx[te])[:,1]
        rec[model+"_AUC"]=roc_auc_score(y[te],p);rec[model+"_best_C"]=grid.best_params_["lr__C"]
    rec["delta_AUC"]=rec["full_AUC"]-rec["baseline_AUC"];rows.append(rec)
res=pd.DataFrame(rows);res.to_csv(OUT/"COL18A1_patient_bootstrap_OOB_full_pipeline.csv",index=False)
delta=res.delta_AUC
summary={"n_requested":500,"n_completed":len(res),"design":"Patient-level bootstrap with complete model refitting; inner model selection used five-fold patient-grouped CV; evaluation used only out-of-bootstrap patients",
    "delta_mean":float(delta.mean()),"delta_median":float(delta.median()),"delta_IQR_low":float(delta.quantile(.25)),"delta_IQR_high":float(delta.quantile(.75)),
    "delta_percentile_2_5":float(delta.quantile(.025)),"delta_percentile_97_5":float(delta.quantile(.975)),"fraction_delta_above_zero":float((delta>0).mean()),
    "median_OOB_n":float(res.n_oob.median()),"interpretation":"The interval covers patient resampling, model fitting and hyperparameter selection. It is an internal bootstrap assessment, not external validation or proof of equivalence."}
(OUT/"COL18A1_patient_bootstrap_OOB_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
# Complete module provenance, overlap and correlation.
modules=json.loads((OLD/"results"/"module_definitions.json").read_text())
sets={"ANN4":["S100A9","COLEC12","IFIT1","TREM1"],"SVM10":["AQP1","FABP4","HERC6","LOX","PEG10","S100A8","SPARCL1","TIAM1","TSPAN8","TYRO3"],"TFS5":["ADH1C","CXCL11","EMCN","SPARCL1","LIN28B"]}
modrows=[{"module":m,"genes":";".join(genes),"n_genes":len(genes)} for m,genes in modules.items()];pd.DataFrame(modrows).to_csv(OUT/"Frozen_module_gene_lists.csv",index=False)
over=[]
for sn,genes in sets.items():
    for m,mg in modules.items():
        overlap=sorted(set(genes)&set(mg));over.append({"published_gene_set":sn,"module":m,"overlap_n":len(overlap),"overlap_genes":";".join(overlap)})
pd.DataFrame(over).to_csv(OUT/"Published_gene_set_module_overlap_matrix.csv",index=False)
corrdata=pd.concat([X[["COL18A1"]],S[base]],axis=1);cors=[]
for i,a in enumerate(corrdata.columns):
    for b in corrdata.columns[i+1:]:
        rho,p=stats.spearmanr(corrdata[a],corrdata[b]);cors.append({"variable_1":a,"variable_2":b,"spearman_rho":rho,"pvalue":p})
pd.DataFrame(cors).to_csv(OUT/"GSE104580_COL18A1_module_correlations.csv",index=False)
# GSE14520 exclusion audit.
clin=pd.read_csv(BASE/"data"/"raw"/"GSE14520_Extra_Supplement.txt.gz",sep="\t");meta145=pd.read_csv(BASE/"results"/"gse14520"/"GSE14520_sample_metadata_all.csv");cox=pd.read_csv(BASE/"results"/"gse14520"/"GSE14520_Cox_analysis_data.csv")
t=meta145[meta145.tumor_include].drop_duplicates("patient");xx=t.merge(clin,left_on="patient",right_on="LCS ID",how="left");ex=xx[~xx.patient.isin(cox.patient)].copy();assert len(t)==225 and len(ex)==7
fields=["Age","Gender","TNM staging","HBV viral status","Survival months","Survival status"]
for f in fields:ex[f+"_missing"]=ex[f].isna()|ex[f].astype(str).isin([".",""])
ex[["patient"]+fields+[f+"_missing" for f in fields]].to_csv(OUT/"GSE14520_Cox_exclusion_audit.csv",index=False)
# CPTAC paired ties and sign-flip permutation sensitivity.
w=pd.read_csv(BASE/"results"/"v3"/"cptac_protein"/"CPTAC_COL18A1_nRPX_paired.csv");d=w.Tumor_minus_adjacent.to_numpy();nz=d[d!=0];obs=nz.mean();B=100000;count=0
for start in range(0,B,5000):
    signs=rng.choice([-1,1],size=(min(5000,B-start),len(nz)));vals=np.abs(nz)[None,:]*signs;count+=int((np.abs(vals.mean(axis=1))>=abs(obs)-1e-15).sum())
perm_p=(count+1)/(B+1)
cpt={"n_pairs":len(d),"zero_tie_pairs":int((d==0).sum()),"nonzero_pairs":len(nz),"scipy_default_wilcoxon_p":float(stats.wilcoxon(d).pvalue),"sign_flip_permutation_mean_p":perm_p,"permutations":B,"interpretation":"Sign-flip permutation uses paired nonzero differences; displayed nRPX ties are retained and not broken or imputed."}
(OUT/"CPTAC_ties_permutation_sensitivity.json").write_text(json.dumps(cpt,indent=2),encoding="utf-8")
# DIA-MS sign, rank and small-effect sensitivity.
dia=pd.read_csv(BASE/"results"/"protein_validation"/"HPA_ProteinTalks_HCC_paired_wide.csv");dd=(dia.Tumor-dia["Non-tumor"]).to_numpy();pos=dd[dd>0];neg=dd[dd<0]
sens=dd[np.abs(dd)>=.1]
diaout={"n_pairs":len(dd),"positive_n":len(pos),"negative_n":len(neg),"zero_n":int((dd==0).sum()),"sign_test_two_sided_p":float(stats.binomtest(len(pos),len(dd[dd!=0]),.5).pvalue),
    "positive_absolute_rank_sum":float(pd.Series(np.abs(dd)).rank().to_numpy()[dd>0].sum()),"negative_absolute_rank_sum":float(pd.Series(np.abs(dd)).rank().to_numpy()[dd<0].sum()),
    "wilcoxon_all_p":float(stats.wilcoxon(dd).pvalue),"sensitivity_abs_difference_threshold":.1,"sensitivity_n":len(sens),"sensitivity_wilcoxon_p":float(stats.wilcoxon(sens).pvalue),
    "interpretation":"The sign test addresses direction only, whereas Wilcoxon also uses difference magnitude; small-pair sensitivity is reported without claiming uniform robustness."}
(OUT/"DIA_MS_sign_rank_sensitivity.json").write_text(json.dumps(diaout,indent=2),encoding="utf-8")
print(json.dumps({"bootstrap":summary,"CPTAC":cpt,"DIA_MS":diaout,"overlap":over},indent=2))
