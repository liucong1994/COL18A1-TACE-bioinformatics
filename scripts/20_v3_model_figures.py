#!/usr/bin/env python3
"""Journal-format supplementary figures for v3 model evaluation."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve
BASE=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,panel,save
V=BASE/"results"/"v3"; FIG=BASE/"figures"

# S10: independent-cohort OS increment, explicitly not TACE validation.
r=pd.read_csv(V/"gse14520_clinical_increment"/"GSE14520_clinical_increment_repeatedCV.csv")
s=json.loads((V/"gse14520_clinical_increment"/"GSE14520_clinical_increment_summary.json").read_text())
fig,axs=plt.subplots(1,3,figsize=(8.2,3.15)); fig.subplots_adjust(wspace=.46)
ax=axs[0]
wide=r[r.model.isin(["clinical_baseline","clinical_plus_COL18A1"])].pivot(index="repeat",columns="model",values="C_index_OOF")
for _,row in wide.iterrows():
    ax.plot([0,1],[row.clinical_baseline,row.clinical_plus_COL18A1],color=C["grey"],lw=.55,alpha=.55,zorder=1)
ax.scatter(np.zeros(len(wide)),wide.clinical_baseline,s=17,color=C["blue"],alpha=.75,linewidth=0,zorder=2)
ax.scatter(np.ones(len(wide)),wide.clinical_plus_COL18A1,s=17,color=C["orange"],alpha=.75,linewidth=0,zorder=2)
for x,key,col in [(0,"clinical_baseline",C["blue"]),(1,"clinical_plus_COL18A1",C["orange"])]:
    mean=s[key]["mean_OOF_C_index"]; lo=s[key]["OOF_C_repeat_2_5"]; hi=s[key]["OOF_C_repeat_97_5"]
    ax.errorbar(x,mean,yerr=[[mean-lo],[hi-mean]],fmt="D",ms=5,color=col,capsize=4,lw=1.4,zorder=3)
ax.set_xticks([0,1],["Clinical\nbaseline","+ COL18A1"]); ax.set_ylabel("Out-of-fold Harrell C-index"); ax.set_ylim(.635,.680); panel(ax,"A","Repeated 10-fold CV for OS")
ax.text(.5,.02,f"Apparent C: {s['clinical_baseline']['apparent_C_index']:.3f} → {s['clinical_plus_COL18A1']['apparent_C_index']:.3f}",transform=ax.transAxes,ha="center",fontsize=6.6,color=C["dark"])
ax=axs[1]; delta=r[r.model.eq("delta_full_minus_baseline")].C_index_OOF.to_numpy(); jitter=np.random.default_rng(8).normal(0,.035,len(delta))
ax.scatter(jitter,delta,s=19,color=C["purple"],alpha=.65,linewidth=0)
mean=s["delta_C_mean"]; lo=s["delta_C_repeat1_bootstrap_2_5"]; hi=s["delta_C_repeat1_bootstrap_97_5"]
ax.errorbar(.30,mean,yerr=[[mean-lo],[hi-mean]],fmt="D",ms=6,color=C["orange"],capsize=4,lw=1.3)
ax.axhline(0,color=C["dark"],ls="--",lw=.8); ax.set_xlim(-.15,.48); ax.set_xticks([0,.30],["20 repeats","Mean + bootstrap\n95% interval"]); ax.set_ylabel("ΔC-index (full − baseline)"); panel(ax,"B","Incremental OS discrimination")
ax.text(.03,.96,f"Mean ΔC = {mean:.4f}\nBootstrap: {lo:.3f} to {hi:.3f}",transform=ax.transAxes,va="top",fontsize=6.8)
ax=axs[2]; b=r[r.model.eq("clinical_baseline")].calibration_slope_OOF; f=r[r.model.eq("clinical_plus_COL18A1")].calibration_slope_OOF
parts=ax.violinplot([b,f],positions=[0,1],showextrema=False,widths=.7)
for body,col in zip(parts["bodies"],[C["sky"],C["gold"]]): body.set_facecolor(col); body.set_edgecolor("none"); body.set_alpha(.65)
ax.scatter(np.random.default_rng(2).normal(0,.035,len(b)),b,s=13,color=C["blue"],alpha=.65,linewidth=0)
ax.scatter(np.random.default_rng(3).normal(1,.035,len(f)),f,s=13,color=C["orange"],alpha=.65,linewidth=0)
ax.axhline(1,color=C["dark"],ls="--",lw=.8,label="Ideal calibration slope")
ax.set_xticks([0,1],["Clinical\nbaseline","+ COL18A1"]); ax.set_ylabel("Out-of-fold calibration slope"); ax.set_ylim(0,1.35); ax.legend(frameon=False,loc="lower left",fontsize=6.3); panel(ax,"C","Calibration slopes (20 repeats)")
fig.text(.01,.005,"GSE14520 resection cohort: 218 patients, 84 deaths. Internal validation only; this is not a TACE-response cohort.",fontsize=6.8,color=C["red"])
save(fig,FIG/"FigS10_GSE14520_clinical_increment")

# S11: TACE model comparison, calibration and threshold-based net benefit.
r=pd.read_csv(V/"tace_model_evaluation"/"GSE104580_model_evaluation_repeats.csv")
s=json.loads((V/"tace_model_evaluation"/"GSE104580_model_evaluation_summary.json").read_text())
p=pd.read_csv(BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_nestedCV_predictions.csv"); p=p[p.repeat.eq(1)]
cal=pd.read_csv(V/"tace_model_evaluation"/"GSE104580_calibration_bins_repeats.csv"); cal=cal[cal.repeat.eq(1)]
dca=pd.read_csv(V/"tace_model_evaluation"/"GSE104580_decision_curve_repeats.csv")
fig,axs=plt.subplots(2,2,figsize=(7.8,6.25)); fig.subplots_adjust(hspace=.46,wspace=.38)
ax=axs[0,0]; y=p.response.to_numpy()
for key,label,col in [("baseline_probability","Molecular baseline",C["blue"]),("full_probability","Baseline + COL18A1",C["orange"])]:
    fpr,tpr,_=roc_curve(y,p[key]); auc=s["primary_repeat_results"]["baseline_AUC" if key.startswith("baseline") else "full_AUC"]
    ax.plot(fpr,tpr,color=col,lw=1.5,label=f"{label}: AUC {auc:.3f}")
ax.plot([0,1],[0,1],ls="--",color=C["grey"],lw=.8); ax.set(xlabel="1 − specificity",ylabel="Sensitivity",xlim=(0,1),ylim=(0,1.01)); ax.legend(frameon=False,loc="lower right",fontsize=6.5); panel(ax,"A","Illustrative repeat-1 ROC")
ax.text(.03,.95,f"Illustrative ΔAUC = {s['primary_repeat_results']['delta_AUC']:.4f}\nNo pooled-CV DeLong inference",transform=ax.transAxes,va="top",fontsize=7)
ax=axs[0,1]; ax.plot([0,1],[0,1],ls="--",lw=.8,color=C["grey"])
for model,label,col in [("baseline","Molecular baseline",C["blue"]),("full","+ COL18A1",C["orange"])]:
    q=cal[cal.model.eq(model)]; ax.errorbar(q.mean_predicted_response_probability,q.observed_response_rate,yerr=[q.observed_response_rate-q.observed_CI_low,q.observed_CI_high-q.observed_response_rate],fmt="o-",ms=4,lw=1.2,capsize=2.5,color=col,label=label)
ax.set(xlabel="Mean predicted response probability",ylabel="Observed response proportion",xlim=(0,1),ylim=(0,1.03)); ax.legend(frameon=False,loc="upper left",fontsize=6.5); panel(ax,"B","Five-bin internal calibration")
ax.text(.97,.06,f"Slope: {s['primary_repeat_results']['baseline_calibration_slope']:.3f} → {s['primary_repeat_results']['full_calibration_slope']:.3f}\nBrier: {s['primary_repeat_results']['baseline_Brier']:.3f} → {s['primary_repeat_results']['full_Brier']:.3f}",transform=ax.transAxes,ha="right",fontsize=6.6)
ax=axs[1,0]
model_styles=[("Clinical-context-free molecular baseline","Molecular baseline",C["blue"]),("Baseline + COL18A1","+ COL18A1",C["orange"]),("Treat all","Treat all",C["grey"]),("Treat none","Treat none",C["dark"])]
for model,label,col in model_styles:
    q=dca[dca.model.eq(model)].groupby("threshold").net_benefit
    mean=q.mean(); lo=q.quantile(.025); hi=q.quantile(.975)
    if model.startswith(("Clinical","Baseline")): ax.fill_between(mean.index,lo,hi,color=col,alpha=.10,linewidth=0)
    ax.plot(mean.index,mean,color=col,lw=1.35,label=label,ls="--" if model=="Treat all" else ":" if model=="Treat none" else "-")
ax.set(xlabel="Response-probability threshold",ylabel="Net benefit",xlim=(.01,.80),ylim=(-.25,.62)); ax.legend(frameon=False,fontsize=6.1,ncol=2,loc="upper right"); panel(ax,"C","Exploratory decision-curve analysis")
ax=axs[1,1]; ax.axis("off")
summary_text=(f"Evidence summary\n\n"
    f"• 20-repeat mean baseline AUC: {s['repeat_summary']['baseline_AUC']['mean']:.3f}\n"
    f"• 20-repeat mean full-model AUC: {s['repeat_summary']['full_AUC']['mean']:.3f}\n"
    f"• Mean ΔAUC: {s['repeat_summary']['delta_AUC']['mean']:.4f}\n"
    f"• DeLong retained only as exploratory legacy output\n"
    f"• Mean Brier difference: {s['repeat_summary']['full_Brier']['mean']-s['repeat_summary']['baseline_Brier']['mean']:.4f}\n\n"
    "No clear incremental discrimination or\naccuracy gain is demonstrated. Calibration\nand net benefit remain internal diagnostics.")
ax.text(0,1,summary_text,va="top",fontsize=7.4,linespacing=1.45,color=C["dark"]); panel(ax,"D","Model evaluation does not establish utility")
fig.text(.01,.005,"Response is the positive class. DCA bands show 2.5th–97.5th percentiles across internal repeats; thresholds have no validated treatment-assignment interpretation.",fontsize=6.5,color=C["red"])
save(fig,FIG/"FigS11_TACE_calibration_DeLong_DCA")
print("Figures S10 and S11 exported")
