#!/usr/bin/env python3
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import seaborn as sns
BASE=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,panel,save
R=BASE/"results"/"reviewer_extensions"; P=BASE/"results"/"protein_validation"; FIG=BASE/"figures"
inc=pd.read_csv(R/"Molecular_context_increment_nestedCV_repeats.csv")
summary=json.loads((R/"Molecular_context_increment_summary.json").read_text())
avail=pd.read_csv(R/"GSE104580_clinical_data_availability.csv")

# S7: clinical availability and incremental molecular-context metrics.
fig,axs=plt.subplots(2,2,figsize=(7.6,6.8)); fig.subplots_adjust(hspace=.54,wspace=.46)
ax=axs[0,0]; labels=avail.characteristic.str.replace("TACE technical protocol","TACE protocol").tolist()[::-1]; vals=avail.missing_percent.to_numpy()[::-1]
colors=[C["teal"] if x=="TACE response label" else C["orange"] for x in labels]
ax.barh(range(len(labels)),vals,color=colors,height=.66); ax.set_yticks(range(len(labels)),labels); ax.set_xlim(0,105); ax.set_xlabel("Missing individual-level data (%)"); panel(ax,"A","Clinical data availability in GSE104580")
metrics=[("delta_AUC","B","ΔAUC after adding COL18A1"),("continuous_NRI","C","Continuous NRI"),("IDI","D","Integrated discrimination improvement")]
positions={"delta_AUC":axs[0,1],"continuous_NRI":axs[1,0],"IDI":axs[1,1]}
for metric,letter,title in metrics:
    ax=positions[metric]; vals=inc[metric].to_numpy(); rng=np.random.default_rng(42); xj=rng.normal(0,.025,len(vals))
    ax.scatter(xj,vals,s=15,color=C["blue"],alpha=.55,linewidth=0)
    mean=summary[metric]["mean"]; lo=summary[metric]["repeat1_bootstrap_2_5"]; hi=summary[metric]["repeat1_bootstrap_97_5"]
    ax.errorbar(.22,mean,yerr=[[mean-lo],[hi-mean]],fmt="D",ms=6,color=C["orange"],capsize=4,lw=1.3,label="Mean and patient-bootstrap 95% interval")
    ax.axhline(0,color=C["dark"],lw=.7,ls="--"); ax.set_xlim(-.09,.34); ax.set_xticks([0,.22],["20 nested-CV repeats","Summary"]); ax.set_ylabel(metric.replace("delta_AUC","ΔAUC").replace("continuous_NRI","Continuous NRI").replace("IDI","IDI")); panel(ax,letter,title)
    ax.legend(frameon=False,fontsize=5.8,loc="upper left" if metric!="continuous_NRI" else "upper right")
fig.text(.02,.005,"Only the TACE-response label is available; all other listed clinical fields are 100% missing. A clinical baseline model is not estimable.",fontsize=7,color=C["red"])
save(fig,FIG/"FigS7_Clinical_availability_and_increment")

# S8: public protein validation.
w=pd.read_csv(P/"HPA_ProteinTalks_HCC_paired_wide.csv"); delta=w["Tumor"]-w["Non-tumor"]
ms=json.loads((P/"HPA_ProteinTalks_HCC_summary.json").read_text())
groups=pd.read_csv(P/"HPA_IHC_COL18A1_group_summary.csv"); groups=groups[groups.group.isin(["HCC","iCCA"])]
fig=plt.figure(figsize=(8.4,6.6)); gs=fig.add_gridspec(2,3,hspace=.48,wspace=.50)
ax=fig.add_subplot(gs[0,0]); x=[0,1]
for idx,row in w.iterrows(): ax.plot(x,[row["Non-tumor"],row["Tumor"]],color=C["grey"],alpha=.36,lw=.55)
ax.scatter(np.zeros(len(w)),w["Non-tumor"],s=8,color=C["blue"],alpha=.55); ax.scatter(np.ones(len(w)),w["Tumor"],s=8,color=C["orange"],alpha=.55)
ax.set_xticks(x,["Adjacent non-tumor","Tumor"]); ax.set_ylabel("COL18A1 log2 protein intensity"); panel(ax,"A","Paired DIA-MS in 38 HCC patients")
ax.text(.03,.03,f"Median paired difference = {delta.median():.3f}\nWilcoxon P = {ms['wilcoxon_p']:.3f}",transform=ax.transAxes,fontsize=6.7,va="bottom",bbox={"facecolor":"white","edgecolor":"none","alpha":.85,"pad":1})
ax=fig.add_subplot(gs[0,1]); ax.hist(delta,bins=12,color=C["sky"],edgecolor="white",lw=.5); ax.axvline(0,color=C["dark"],lw=.7,ls="--"); ax.axvline(delta.median(),color=C["orange"],lw=1.3,label=f"Median {delta.median():.3f}")
ax.set_xlabel("Tumor − adjacent non-tumor log2 intensity"); ax.set_ylabel("Patients"); ax.legend(frameon=False,fontsize=6.5); panel(ax,"B","Protein direction differs from mRNA")
ax=fig.add_subplot(gs[0,2]); bottom=np.zeros(len(groups))
for status,color in [("high",C["blue"]),("medium",C["teal"]),("low",C["gold"]),("not_detected",C["grey"])]:
    vals=groups[status].to_numpy(); ax.bar(groups.group,vals,bottom=bottom,color=color,label=status.replace("_"," ").title(),width=.55); bottom+=vals
for i,row in enumerate(groups.itertuples()): ax.text(i,row.n_patients+.15,f"{row.high_or_medium_n}/{row.n_patients} high/medium",ha="center",fontsize=6.4)
ax.set_ylim(0,10); ax.set_ylabel("Patients"); ax.legend(frameon=False,fontsize=5.8,ncol=2); panel(ax,"C","HPA IHC by histology")
for pos,file,letter,title in [(gs[1,0],"HCC_3477_high.jpg","D","HCC: high staining (patient 3477)"),(gs[1,1],"HCC_3196_medium.jpg","E","HCC: medium staining (patient 3196)")]:
    ax=fig.add_subplot(pos); ax.imshow(mpimg.imread(BASE/"data"/"protein_images"/file)); ax.set_xticks([]); ax.set_yticks([]); panel(ax,letter,title)
ax=fig.add_subplot(gs[1,2]); ax.axis("off"); ax.text(0,1,"Interpretation boundaries\n\n• Protein is detectable in public HCC IHC.\n\n• Paired DIA-MS is higher in tumor,\n  not concordant with lower mRNA.\n\n• No TACE-response labels are available.\n\n• Single-marker IHC does not establish\n  CAF–TEC co-localization.\n\n• Endostatin cleavage is not measured.",va="top",fontsize=7.2,linespacing=1.45,color=C["dark"]); panel(ax,"F","Evidence, not overstatement")
save(fig,FIG/"FigS8_Public_protein_validation")

# S9: ordinary Welch versus empirical-Bayes moderated inference.
comparisons=[]
for dataset,oldpath,newpath,pcol,label in [
    ("GSE89377 cirrhosis − normal",BASE.parent/"生信分析_论文级成果包"/"results"/"full_tables"/"GSE89377_genewise_statistics.csv",R/"GSE89377_CS_limma_genomewide.csv","CS_pvalue","CS"),
    ("GSE104580 nonresponse − response",BASE.parent/"生信分析_论文级成果包"/"results"/"full_tables"/"GSE104580_genewise_statistics.csv",R/"GSE104580_NR_vs_R_limma_genomewide.csv","pvalue","NR_vs_R")]:
    old=pd.read_csv(oldpath)[["gene",pcol]]; new=pd.read_csv(newpath)[["gene","moderated_p","prior_df"]].drop_duplicates("gene")
    d=old.merge(new,on="gene").dropna(); comparisons.append((dataset,d,label,pcol))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.6)); fig.subplots_adjust(wspace=.38)
for ax,(dataset,d,label,pcol) in zip(axs,comparisons):
    x=-np.log10(d[pcol].clip(lower=1e-50)); y=-np.log10(d.moderated_p.clip(lower=1e-50)); colors=np.where(d.gene.eq("COL18A1"),C["orange"],C["grey"])
    ax.scatter(x,y,s=5,c=colors,alpha=.45,linewidth=0); lim=max(x.max(),y.max())*1.03; ax.plot([0,lim],[0,lim],ls="--",lw=.7,color=C["dark"])
    q=d[d.gene.eq("COL18A1")].iloc[0]; ax.annotate("COL18A1",(-np.log10(q[pcol]),-np.log10(q.moderated_p)),xytext=(5,5),textcoords="offset points",fontsize=7,color=C["orange"])
    ax.set_xlim(0,lim); ax.set_ylim(0,lim); ax.set_xlabel("−log10(Welch P)"); ax.set_ylabel("−log10(moderated P)"); panel(ax,"A" if label=="CS" else "B",dataset)
save(fig,FIG/"FigS9_Limma_sensitivity")
print("Figures S7–S9 exported")
