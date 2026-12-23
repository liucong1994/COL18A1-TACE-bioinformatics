#!/usr/bin/env python3
"""Second-round JHC figure split: main Figure 1 A-D and supplementary Figure S13."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import roc_curve
from PIL import Image
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,panel,save
M=json.loads((BASE/"results"/"manuscript_metrics.json").read_text());SIG=json.loads((BASE/"results"/"JHC_final"/"published_signature_reevaluation"/"Published_signature_reevaluation_summary.json").read_text())["signatures"]
R20=json.loads((BASE/"results"/"JHC_final"/"resampling_sensitivity"/"Twenty_repeat_distribution_summary.json").read_text());RS=json.loads((BASE/"results"/"JHC_final"/"resampling_sensitivity"/"COL18A1_patient_bootstrap_OOB_summary.json").read_text())
OUT=BASE/"JHC_final"/"figures";OUT.mkdir(parents=True,exist_ok=True)
X=pd.read_pickle(BASE.parent/"生信分析_论文级成果包"/"data"/"processed"/"GSE104580_gene_expression.pkl").T
meta=pd.read_pickle(BASE.parent/"生信分析_论文级成果包"/"data"/"processed"/"GSE104580_metadata.pkl").set_index("sample").loc[X.index]
fig,axs=plt.subplots(2,2,figsize=(7.4,6.1));fig.subplots_adjust(hspace=.50,wspace=.43)
d=pd.DataFrame({"Response":meta.group.map({"Response":"Responder","Nonresponse":"Nonresponder"}),"COL18A1":X.COL18A1})
ax=axs[0,0];sns.violinplot(data=d,x="Response",y="COL18A1",hue="Response",palette=[C["blue"],C["orange"]],inner=None,cut=0,linewidth=0,alpha=.45,legend=False,ax=ax)
rng=np.random.default_rng(11)
for i,g in enumerate(["Responder","Nonresponder"]):
    v=d.loc[d.Response.eq(g),"COL18A1"].to_numpy();ax.scatter(rng.normal(i,.045,len(v)),v,s=9,color=C["blue"] if i==0 else C["orange"],alpha=.45,linewidth=0)
ax.set_xlabel("");ax.set_ylabel("COL18A1 expression (log2-like)");panel(ax,"A","COL18A1 and TACE response")
ax.text(.03,.97,f"log2FC = {M['tace']['col18_fc']:.3f}\nModerated BH P = {M['tace']['col18_q_sci']}",transform=ax.transAxes,va="top",fontsize=7)
ax=axs[0,1];models=[("M1",M['tace']['or_m1'],M['tace']['or_m1_low'],M['tace']['or_m1_high']),("M3: + endothelial",M['tace']['or_m3'],M['tace']['or_m3_low'],M['tace']['or_m3_high']),("M4: + endothelial + CAF",M['tace']['or_m4'],M['tace']['or_m4_low'],M['tace']['or_m4_high'])]
for i,(lab,est,lo,hi) in enumerate(models):ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=5,color=C["blue"] if i<2 else C["orange"],capsize=3,lw=1.3)
ax.axvline(1,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(3),[m[0] for m in models]);ax.invert_yaxis();ax.set_xlabel("Response odds ratio per SD of COL18A1");ax.set_xlim(.7,3.55);panel(ax,"B","Context-adjusted response association")
ax=axs[1,0];p=pd.read_csv(BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_nestedCV_predictions.csv");p=p[p.repeat.eq(1)];y=p.response.to_numpy();EP=M['v3']['tace_evaluation']['primary_repeat_results']
for key,label,col in [("baseline_probability","Molecular context",C["blue"]),("full_probability","+ COL18A1",C["orange"])]:
    fpr,tpr,_=roc_curve(y,p[key]);auc=EP['baseline_AUC'] if key.startswith("baseline") else EP['full_AUC'];ax.plot(fpr,tpr,lw=1.4,color=col,label=f"{label}: {auc:.3f}")
ax.plot([0,1],[0,1],ls="--",lw=.8,color=C["grey"]);ax.set(xlabel="1 − specificity",ylabel="Sensitivity",xlim=(0,1),ylim=(0,1.01));ax.legend(frameon=False,fontsize=6.4,loc="lower right");panel(ax,"C","Illustrative repeat-1 ROC")
ax.text(.03,.95,f"Illustrative ΔAUC = {EP['delta_AUC']:.4f}\nNo pooled-CV DeLong inference",transform=ax.transAxes,va="top",fontsize=7)
ax=axs[1,1];inc=M['increment'];metrics=[("ΔAUC",R20["delta_AUC"]["median"],R20["delta_AUC"]["IQR_low"],R20["delta_AUC"]["IQR_high"]),("Continuous NRI",R20["continuous_NRI"]["median"],R20["continuous_NRI"]["IQR_low"],R20["continuous_NRI"]["IQR_high"]),("IDI",R20["IDI"]["median"],R20["IDI"]["IQR_low"],R20["IDI"]["IQR_high"])]
for i,(lab,est,lo,hi) in enumerate(metrics):ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=5,color=C["purple"],capsize=3,lw=1.2)
ax.axvline(0,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(3),[m[0] for m in metrics]);ax.invert_yaxis();ax.set_xlabel("Median and IQR across 20 repeats");panel(ax,"D","Incremental metrics")
fig.text(.01,.005,"Repeat-1 ROC is illustrative only; no pooled-CV DeLong inference. Panels show the same endothelial–CAF baseline throughout.",fontsize=6.8,color=C["red"])
save(fig,OUT/"Figure 1")

# Supplementary Figure S13 retains the technical benchmark without making a class-level claim.
fig,axs=plt.subplots(1,2,figsize=(7.2,3.45));fig.subplots_adjust(wspace=.48,bottom=.27)
names=["ANN4","SVM10","TFS5"];labels=["ANN 4 genes","SVM 10 genes","TFS 5 genes"]
ax=axs[0]
for i,name in enumerate(names):
    q=SIG[name];est=q['gene_set_mean_OOF_AUC'];lo=q['gene_set_repeat_2_5'];hi=q['gene_set_repeat_97_5'];ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="o",ms=5,color=[C["blue"],C["teal"],C["orange"]][i],capsize=3,lw=1.2)
ax.set_yticks(range(3),labels);ax.invert_yaxis();ax.set_xlabel("Mean out-of-fold AUC (repeat range)");ax.set_xlim(.55,1);panel(ax,"A","Fixed-list internal discrimination")
ax=axs[1]
for i,name in enumerate(names):
    q=SIG[name];est=q['mean_delta_AUC_over_context'];lo=q['repeat1_bootstrap_2_5'];hi=q['repeat1_bootstrap_97_5'];ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=5,color=[C["blue"],C["teal"],C["orange"]][i],capsize=3,lw=1.2)
ax.axvline(0,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(3),labels);ax.invert_yaxis();ax.set_xlabel("Apparent ΔAUC over endothelial–CAF context");panel(ax,"B","Optimistic internal upper bounds")
fig.text(.01,.005,"Same-cohort fixed-list analysis does not reproduce original algorithms, remove feature-selection optimism or provide independent validation.",fontsize=6.6,color=C["red"])
save(fig,BASE/"figures"/"FigS13_Published_gene_set_methodological_note")
# Supplementary Figure S14: repeat distribution and complete patient-bootstrap OOB analysis.
fig,axs=plt.subplots(1,2,figsize=(7.2,3.35));fig.subplots_adjust(wspace=.43,bottom=.27)
ax=axs[0];v=pd.read_csv(BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_nestedCV_repeats.csv").delta_AUC.to_numpy();jj=np.random.default_rng(14).normal(0,.035,len(v))
ax.scatter(jj,v,s=16,color=C["blue"],alpha=.6,linewidth=0);med=R20["delta_AUC"]["median"];lo=R20["delta_AUC"]["IQR_low"];hi=R20["delta_AUC"]["IQR_high"]
ax.errorbar(.28,med,yerr=[[med-lo],[hi-med]],fmt="D",ms=6,color=C["orange"],capsize=4,lw=1.3);ax.axhline(0,ls="--",lw=.8,color=C["dark"]);ax.set_xlim(-.14,.43);ax.set_xticks([0,.28],["20 repeats","Median + IQR"]);ax.set_ylabel("ΔAUC (COL18A1-added − context)");panel(ax,"A","Repeated nested-CV distribution")
ax=axs[1];oob=pd.read_csv(BASE/"results"/"JHC_final"/"resampling_sensitivity"/"COL18A1_patient_bootstrap_OOB_full_pipeline.csv").delta_AUC
ax.hist(oob,bins=25,color=C["sky"],edgecolor="white",lw=.5);ax.axvline(0,ls="--",lw=.8,color=C["dark"]);ax.axvline(RS["delta_median"],color=C["orange"],lw=1.3,label=f"Median {RS['delta_median']:.3f}")
ax.axvline(RS["delta_percentile_2_5"],color=C["purple"],lw=1,ls=":");ax.axvline(RS["delta_percentile_97_5"],color=C["purple"],lw=1,ls=":",label="95% percentile interval");ax.set_xlabel("Out-of-bootstrap ΔAUC");ax.set_ylabel("Bootstrap resamples");ax.legend(frameon=False,fontsize=6.2,loc="upper left");panel(ax,"B","500 complete patient-bootstrap refits")
fig.text(.01,.005,"Inner tuning uses patient-grouped folds; evaluation includes only out-of-bootstrap patients. Internal variability, not external validation or equivalence testing.",fontsize=6.5,color=C["red"])
save(fig,BASE/"figures"/"FigS14_Patient_bootstrap_increment")
# Flatten the main upload files to RGB with preserved resolution.
for ext,dpi in [("png",400),("tiff",600)]:
    p=OUT/f"Figure 1.{ext}";im=Image.open(p)
    if im.mode!="RGB":
        bg=Image.new("RGB",im.size,"white")
        if "A" in im.getbands():bg.paste(im,mask=im.getchannel("A"))
        else:bg.paste(im)
        im=bg
    im.save(p,dpi=(dpi,dpi),compression="tiff_lzw" if ext=="tiff" else None)
print("Second-round Figure 1 and Figure S13 exported")
