#!/usr/bin/env python3
"""Internal DeLong comparison, calibration and exploratory decision curves for GSE104580."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score,brier_score_loss

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"results"/"v3"/"tace_model_evaluation"; OUT.mkdir(parents=True,exist_ok=True)
P=pd.read_csv(BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_nestedCV_predictions.csv")
assert P.groupby("repeat")["sample"].nunique().eq(147).all()

# DeLong structural components using midranks; predictions have identical outcomes and samples.
def midrank(x):
    x=np.asarray(x,float); order=np.argsort(x); sx=x[order]; n=len(x)
    out=np.empty(n,float); i=0
    while i<n:
        j=i
        while j<n and sx[j]==sx[i]: j+=1
        out[order[i:j]]=0.5*(i+j-1)+1
        i=j
    return out

def fast_delong(predictions,label):
    # Rows are models, columns examples ordered positives then negatives.
    m,k=predictions.shape; pos=predictions[:,label==1]; neg=predictions[:,label==0]
    n=neg.shape[1]; mm=pos.shape[1]
    tx=np.empty((m,mm)); ty=np.empty((m,n)); tz=np.empty((m,mm+n))
    for r in range(m):
        tx[r]=midrank(pos[r]); ty[r]=midrank(neg[r]); tz[r]=midrank(np.r_[pos[r],neg[r]])
    aucs=tz[:,:mm].sum(axis=1)/mm/n-(mm+1)/(2*n)
    v01=(tz[:,:mm]-tx)/n; v10=1-(tz[:,mm:]-ty)/mm
    sx=np.atleast_2d(np.cov(v01)); sy=np.atleast_2d(np.cov(v10))
    return aucs,sx/mm+sy/n

def efron_logistic(y,p,kind):
    x=np.log(np.clip(p,1e-8,1-1e-8)/(1-np.clip(p,1e-8,1-1e-8)))
    try:
        if kind=="intercept":
            fit=sm.GLM(y,np.ones((len(y),1)),family=sm.families.Binomial(),offset=x).fit(disp=0)
            return {"calibration_intercept":float(fit.params[0]),"calibration_slope":1.0,"intercept_p_vs_zero":float(fit.pvalues[0])}
        design=sm.add_constant(x)
        fit=sm.GLM(y,design,family=sm.families.Binomial()).fit(disp=0)
        return {"calibration_intercept":float(fit.params[0]),"calibration_slope":float(fit.params[1]),
            "intercept_p_vs_zero":float(fit.pvalues[0]),"slope_p_vs_one":float(2*stats.norm.sf(abs((fit.params[1]-1)/fit.bse[1])))}
    except Exception:
        return {"calibration_intercept":np.nan,"calibration_slope":np.nan}

def dca_frame(y,p0,p1,repeat):
    y=np.asarray(y,int); n=len(y); rows=[]
    for threshold in np.arange(.01,.8001,.01):
        odds=threshold/(1-threshold)
        for model,p in [("Clinical-context-free molecular baseline",p0),("Baseline + COL18A1",p1)]:
            treat=p>=threshold; tp=int((treat&(y==1)).sum()); fp=int((treat&(y==0)).sum())
            rows.append({"repeat":repeat,"threshold":threshold,"model":model,"net_benefit":tp/n-fp/n*odds,"treated_n":int(treat.sum())})
        prevalence=y.mean()
        rows.extend([{"repeat":repeat,"threshold":threshold,"model":"Treat all","net_benefit":prevalence-(1-prevalence)*odds,"treated_n":n},
                     {"repeat":repeat,"threshold":threshold,"model":"Treat none","net_benefit":0.0,"treated_n":0}])
    return rows

repeat_rows=[]; dca_rows=[]; calibration_rows=[]; primary=None
for rep in range(1,21):
    d=P[P.repeat.eq(rep)].copy(); y=d.response.to_numpy(int)
    p0=d.baseline_probability.to_numpy(float); p1=d.full_probability.to_numpy(float)
    a0=roc_auc_score(y,p0); a1=roc_auc_score(y,p1)
    aucs,cov=fast_delong(np.vstack([p0,p1]),y)
    delta=aucs[1]-aucs[0]; var=float(cov[0,0]+cov[1,1]-2*cov[0,1]); se=max(var,0)**.5
    z=delta/se if se>0 else np.nan; pval=float(2*stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
    row={"repeat":rep,"n":len(y),"responders":int(y.sum()),"nonresponders":int((1-y).sum()),"baseline_AUC":a0,"full_AUC":a1,
        "delta_AUC":delta,"DeLong_SE":se,"DeLong_CI_low":delta-1.95996398454*se,"DeLong_CI_high":delta+1.95996398454*se,"DeLong_z":z,"DeLong_p":pval,
        "baseline_Brier":brier_score_loss(y,p0),"full_Brier":brier_score_loss(y,p1),"Brier_difference_full_minus_baseline":brier_score_loss(y,p1)-brier_score_loss(y,p0)}
    for model,p in [("baseline",p0),("full",p1)]:
        cal=efron_logistic(y,p,"slope")
        for k,v in cal.items(): row[f"{model}_{k}"]=v
        # Five equal-count bins, with Wilson intervals for observed response proportions.
        bins=pd.qcut(pd.Series(p).rank(method="first"),5,labels=False)
        for b in range(5):
            mask=np.asarray(bins==b); nn=int(mask.sum()); events=int(y[mask].sum()); phat=events/nn
            ci=sm.stats.proportion_confint(events,nn,alpha=.05,method="wilson")
            calibration_rows.append({"repeat":rep,"model":model,"bin":b+1,"n":nn,"mean_predicted_response_probability":float(p[mask].mean()),
                "observed_response_rate":phat,"observed_CI_low":float(ci[0]),"observed_CI_high":float(ci[1])})
    repeat_rows.append(row); dca_rows.extend(dca_frame(y,p0,p1,rep))
    if rep==1: primary=row
res=pd.DataFrame(repeat_rows); res.to_csv(OUT/"GSE104580_model_evaluation_repeats.csv",index=False)
pd.DataFrame(dca_rows).to_csv(OUT/"GSE104580_decision_curve_repeats.csv",index=False)
pd.DataFrame(calibration_rows).to_csv(OUT/"GSE104580_calibration_bins_repeats.csv",index=False)

summary={"endpoint":"Submitter-supplied TACE response; internal out-of-fold predictions only",
    "baseline":"Endothelial + CAF/myofibroblast molecular modules (not clinical covariates)","full":"COL18A1 + endothelial + CAF/myofibroblast",
    "primary_repeat":1,"n_repeats":20,"n":147,"primary_repeat_results":primary,
    "repeat_summary":{},"decision_curve":{"threshold_min":0.01,"threshold_max":0.80,"step":0.01,
        "interpretation":"Exploratory threshold-based net benefit for response classification, not evidence that treatment assignment improves outcomes."},
    "calibration":"Logistic recalibration of out-of-fold logits; ideal intercept 0 and slope 1. These are internal diagnostics, not an externally validated calibration model."}
for metric in ["baseline_AUC","full_AUC","delta_AUC","baseline_Brier","full_Brier","baseline_calibration_intercept","baseline_calibration_slope","full_calibration_intercept","full_calibration_slope"]:
    vals=res[metric].dropna()
    summary["repeat_summary"][metric]={"mean":float(vals.mean()),"sd":float(vals.std(ddof=1)),"repeat_2_5":float(vals.quantile(.025)),"repeat_97_5":float(vals.quantile(.975))}
summary["interpretation"]="DeLong, calibration and decision-curve analyses do not overcome the absence of individual clinical covariates and independent TACE-response validation."
(OUT/"GSE104580_model_evaluation_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
