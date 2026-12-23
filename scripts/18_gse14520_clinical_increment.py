#!/usr/bin/env python3
"""GSE14520 clinical-context increment for overall survival (not TACE validation)."""
from pathlib import Path
import json
import warnings
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.tools.sm_exceptions import ConvergenceWarning
from scipy import stats

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"results"/"v3"/"gse14520_clinical_increment"; OUT.mkdir(parents=True,exist_ok=True)
D=pd.read_csv(BASE/"results"/"gse14520"/"GSE14520_Cox_analysis_data.csv")
BASE_TERMS=["age","male","stage","etiology_CC","etiology_N"]
FULL_TERMS=BASE_TERMS+["COL18A1_z"]
assert not D[FULL_TERMS+["time","event"]].isna().any().any()
assert len(D)>=30 and D.event.sum()>=10

# Harrell C, with high linear predictor indicating higher mortality risk.
def harrell_c(time,event,risk):
    time=np.asarray(time,float); event=np.asarray(event,int); risk=np.asarray(risk,float)
    conc=ties=total=0
    for i in np.where(event==1)[0]:
        ok=time>time[i]
        n=int(ok.sum())
        if not n: continue
        r=risk[ok]; total+=n
        conc+=int((r<risk[i]).sum())
        ties+=int((r==risk[i]).sum())
    return (conc+.5*ties)/total if total else np.nan

def fit_predict(train,test,terms):
    mean=train[terms].mean(); sd=train[terms].std(ddof=0).replace(0,1)
    a=(train[terms]-mean)/sd; b=(test[terms]-mean)/sd
    # A common weak L2 penalty in both models prevents rare fold-specific separation.
    fit=PHReg(train.time.to_numpy(float),a.to_numpy(float),status=train.event.to_numpy(int),ties="breslow").fit_regularized(alpha=1e-4,L1_wt=0.0,maxiter=500)
    return b.to_numpy(float)@fit.params,fit,mean,sd

def cox_row(fit,term,terms,n,events):
    i=terms.index(term); ci=fit.conf_int()[i]
    return {"term":term,"n":n,"events":int(events),"HR":float(np.exp(fit.params[i])),"CI_low":float(np.exp(ci[0])),"CI_high":float(np.exp(ci[1])),"pvalue":float(fit.pvalues[i])}

# Apparent fits; no claim of independent external validation.
apparent={}; apparent_rows=[]
for name,terms in [("clinical_baseline",BASE_TERMS),("clinical_plus_COL18A1",FULL_TERMS)]:
    mean=D[terms].mean(); sd=D[terms].std(ddof=0).replace(0,1)
    z=(D[terms]-mean)/sd
    fit=PHReg(D.time.to_numpy(float),z.to_numpy(float),status=D.event.to_numpy(int),ties="breslow").fit(disp=0)
    lp=z.to_numpy(float)@fit.params
    apparent[name]={"c_index":harrell_c(D.time,D.event,lp),"linear_predictor":lp}
    for term in terms:
        row=cox_row(fit,term,terms,len(D),D.event.sum()); row["model"]=name; row["scaling"]="1 SD within analytic cohort"
        apparent_rows.append(row)
pd.DataFrame(apparent_rows).to_csv(OUT/"GSE14520_apparent_Cox_coefficients.csv",index=False)

# Same folds for baseline and full model, 20 repeats of stratified 10-fold CV.
rows=[]; predrows=[]
for rep in range(20):
    cv=StratifiedKFold(n_splits=10,shuffle=True,random_state=20261220+rep)
    lps={k:np.full(len(D),np.nan) for k in apparent}
    fold_id=np.full(len(D),-1,int)
    for fold,(tr,te) in enumerate(cv.split(D,D.event),start=1):
        train=D.iloc[tr]; test=D.iloc[te]; fold_id[te]=fold
        for name,terms in [("clinical_baseline",BASE_TERMS),("clinical_plus_COL18A1",FULL_TERMS)]:
            try:
                lp,_,_,_=fit_predict(train,test,terms)
                if not np.isfinite(lp).all(): raise ValueError("Non-finite risk score")
                lps[name][te]=lp
            except Exception as exc:
                raise RuntimeError(f"Repeat {rep+1}, fold {fold}, {name}: {exc}") from exc
    vals={}
    for name,lp in lps.items():
        assert np.isfinite(lp).all()
        vals[name]=harrell_c(D.time,D.event,lp)
        # Linear rescaling improves numerical conditioning and is converted back to the original LP scale.
        lp_scale=float(np.std(lp,ddof=0)); scaled_lp=(lp-lp.mean())/lp_scale
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            cf=PHReg(D.time.to_numpy(float),scaled_lp[:,None],status=D.event.to_numpy(int),ties="breslow").fit(disp=0)
            ci_scaled=cf.conf_int()[0]
        converged=not any(issubclass(w.category,ConvergenceWarning) for w in caught)
        # Non-converged calibration fits are retained as missing, never replaced by arbitrary values.
        slope=float(cf.params[0]/lp_scale) if converged else np.nan
        ci=ci_scaled/lp_scale if converged else [np.nan,np.nan]
        for idx in range(len(D)):
            predrows.append({"repeat":rep+1,"patient":D.patient.iloc[idx],"fold":fold_id[idx],"time":D.time.iloc[idx],"event":D.event.iloc[idx],"model":name,"linear_predictor":lp[idx],"calibration_slope_repeat":slope})
        rows.append({"repeat":rep+1,"model":name,"C_index_OOF":vals[name],"calibration_slope_OOF":slope,"calibration_slope_low":float(ci[0]),"calibration_slope_high":float(ci[1]),"calibration_converged":converged,"folds":10})
    rows.append({"repeat":rep+1,"model":"delta_full_minus_baseline","C_index_OOF":vals["clinical_plus_COL18A1"]-vals["clinical_baseline"],"calibration_slope_OOF":np.nan,"calibration_slope_low":np.nan,"calibration_slope_high":np.nan,"folds":10})
res=pd.DataFrame(rows); res.to_csv(OUT/"GSE14520_clinical_increment_repeatedCV.csv",index=False)
pd.DataFrame(predrows).to_csv(OUT/"GSE14520_clinical_increment_OOF_predictions.csv",index=False)

# Patient bootstrap on fixed repeat-1 held-out scores; no refitting inside bootstrap.
first=pd.DataFrame(predrows); first=first[first.repeat.eq(1)]
piv=first.pivot(index="patient",columns="model",values="linear_predictor").loc[D.patient]
boot=[]; rng=np.random.default_rng(20261220)
for b in range(2000):
    idx=rng.integers(0,len(D),len(D)); t=D.time.to_numpy()[idx]; e=D.event.to_numpy()[idx]
    if e.sum()==0 or e.sum()==len(e): continue
    c0=harrell_c(t,e,piv.clinical_baseline.to_numpy()[idx]); c1=harrell_c(t,e,piv.clinical_plus_COL18A1.to_numpy()[idx])
    boot.append({"bootstrap":b+1,"delta_C_index":c1-c0})
boot=pd.DataFrame(boot); boot.to_csv(OUT/"GSE14520_delta_C_bootstrap_repeat1.csv",index=False)

def model_summary(name):
    g=res[res.model.eq(name)]
    return {"apparent_C_index":float(apparent[name]["c_index"]),"mean_OOF_C_index":float(g.C_index_OOF.mean()),
        "OOF_C_repeat_2_5":float(g.C_index_OOF.quantile(.025)),"OOF_C_repeat_97_5":float(g.C_index_OOF.quantile(.975)),
        "mean_OOF_calibration_slope":float(g.calibration_slope_OOF.mean()),"calibration_slope_repeat_2_5":float(g.calibration_slope_OOF.quantile(.025)),
        "calibration_slope_repeat_97_5":float(g.calibration_slope_OOF.quantile(.975)),"calibration_converged_repeats":int(g.calibration_slope_OOF.notna().sum())}
delta=res[res.model.eq("delta_full_minus_baseline")].C_index_OOF
summary={"endpoint":"Overall survival in a resection cohort; not TACE response","n":len(D),"events":int(D.event.sum()),
    "clinical_baseline_terms":BASE_TERMS,"full_terms":FULL_TERMS,"n_repeats":20,"outer_folds":10,"cv_estimator":"Cox proportional hazards with a common weak L2 penalty (alpha=0.0001) for numerical stability; apparent coefficients remain unpenalized",
    "clinical_baseline":model_summary("clinical_baseline"),"clinical_plus_COL18A1":model_summary("clinical_plus_COL18A1"),
    "delta_C_mean":float(delta.mean()),"delta_C_repeat_2_5":float(delta.quantile(.025)),"delta_C_repeat_97_5":float(delta.quantile(.975)),
    "delta_C_repeat1_bootstrap_2_5":float(boot.delta_C_index.quantile(.025)),"delta_C_repeat1_bootstrap_97_5":float(boot.delta_C_index.quantile(.975)),
    "delta_C_repeat_wilcoxon_p":float(stats.wilcoxon(delta).pvalue),"nonconverged_calibration_repeats":sorted(set(res.loc[res.model.ne("delta_full_minus_baseline")&res.calibration_slope_OOF.isna(),"repeat"].tolist())),
    "interpretation":"Internal cross-validated incremental discrimination and calibration only; non-converged calibration fits are excluded. Neither external validation nor evidence of clinical utility."}
(OUT/"GSE14520_clinical_increment_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
