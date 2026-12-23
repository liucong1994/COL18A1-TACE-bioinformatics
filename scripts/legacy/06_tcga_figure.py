#!/usr/bin/env python3
"""TCGA支持性图：配对表达、微环境、Ishak阴性对照与探索性生存。"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from statsmodels.duration.survfunc import SurvfuncRight, survdiff

BASE=Path(__file__).resolve().parents[1]
TAB=BASE/"results"/"tables"; PROC=BASE/"data"/"processed"; FIG=BASE/"figures"
C={"blue":"#0072B2","orange":"#D55E00","gray":"#888888"}
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.labelsize":8,"axes.titlesize":9,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"pdf.fonttype":42,"svg.fonttype":"none"})
sns.set_style("ticks")

def save(fig):
    for ext in ["pdf","svg"]: fig.savefig(FIG/f"Fig6_TCGA_supportive_analyses.{ext}",bbox_inches="tight")
    fig.savefig(FIG/"Fig6_TCGA_supportive_analyses.png",dpi=400,bbox_inches="tight")
    fig.savefig(FIG/"Fig6_TCGA_supportive_analyses.tiff",dpi=600,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"})

def panel(ax,l,title):
    ax.text(-.16,1.06,l,transform=ax.transAxes,fontsize=11,fontweight="bold",va="top"); ax.set_title(title,loc="left",pad=8,fontweight="bold"); sns.despine(ax=ax)

def km(ax,time,event,label,color):
    sf=SurvfuncRight(time,event); ax.step(sf.surv_times,sf.surv_prob,where="post",label=label,color=color,lw=1.35)

E=pd.read_pickle(PROC/"TCGA_LIHC_gene_panel.pkl")
T=E[E.sample_type.eq("Primary_tumor")]; N=E[E.sample_type.eq("Solid_tissue_normal")]
mod=pd.read_csv(TAB/"Table9_TCGA_microenvironment_correlations.csv")
fig=plt.figure(figsize=(7.5,7.4)); gs=fig.add_gridspec(2,2,hspace=.45,wspace=.48)
ax=fig.add_subplot(gs[0,0]); common=sorted(set(T.patient)&set(N.patient)); tt=T.set_index("patient").loc[common]; nn=N.set_index("patient").loc[common]
for p in common: ax.plot([0,1],[nn.loc[p,"COL18A1"],tt.loc[p,"COL18A1"]],color="#C9CDD1",lw=.45,alpha=.65,zorder=1)
ax.scatter(np.zeros(len(common)),nn.COL18A1,s=14,color=C["blue"],alpha=.7,zorder=2); ax.scatter(np.ones(len(common)),tt.COL18A1,s=14,color=C["orange"],alpha=.7,zorder=2)
ax.set_xlim(-.4,1.4); ax.set_xticks([0,1],[f"Normal\n(n={len(common)})",f"Tumor\n(n={len(common)})"]); ax.set_ylabel("COL18A1 log2(RSEM+1)"); panel(ax,"A","Paired tumor–normal expression")
ax=fig.add_subplot(gs[0,1]); m=mod.sort_values("COL18A1_spearman_rho"); ax.barh(m.module,m.COL18A1_spearman_rho,color=[C["orange"] if v>0 else C["blue"] for v in m.COL18A1_spearman_rho],height=.62)
ax.axvline(0,color="#555555",lw=.7); ax.set_xlabel("COL18A1 Spearman ρ"); panel(ax,"B","Tumor microenvironment correlations")
ax=fig.add_subplot(gs[1,0]); ish=pd.read_csv(TAB/"TableS14_TCGA_Ishak_patient_data.csv") if (TAB/"TableS14_TCGA_Ishak_patient_data.csv").exists() else pd.DataFrame()
if len(ish):
    rng=np.random.default_rng(12); x=ish.Ishak_numeric+rng.uniform(-.12,.12,len(ish)); ax.scatter(x,ish.COL18A1,s=15,color=C["blue"],alpha=.45,edgecolor="none")
    r=pd.read_csv(TAB/"Table10_TCGA_Ishak_negative_control.csv").iloc[0]; ax.text(.97,.96,f"ρ = {r.spearman_rho:.3f}\nP = {r.pvalue:.3f}\nn = {int(r.n)}",transform=ax.transAxes,ha="right",va="top")
    ax.set_xticks(sorted(ish.Ishak_numeric.unique())); ax.set_xlabel("Host liver Ishak fibrosis score"); ax.set_ylabel("Tumor COL18A1")
else: ax.text(.5,.5,"Ishak score unavailable",ha="center",va="center"); ax.axis("off")
panel(ax,"C","Fibrosis negative-control analysis")
ax=fig.add_subplot(gs[1,1]); osdata=pd.read_csv(TAB/"TableS16_TCGA_OS_data.csv") if (TAB/"TableS16_TCGA_OS_data.csv").exists() else pd.DataFrame()
if len(osdata):
    high=osdata.COL18A1_group.eq("High"); km(ax,osdata.loc[high,"OS_time_days"],osdata.loc[high,"OS_event"],f"High (n={high.sum()})",C["orange"]); km(ax,osdata.loc[~high,"OS_time_days"],osdata.loc[~high,"OS_event"],f"Low (n={(~high).sum()})",C["blue"])
    stat,p=survdiff(osdata.OS_time_days,osdata.OS_event,high.astype(int)); ax.text(.97,.96,f"Log-rank P = {p:.3f}",transform=ax.transAxes,ha="right",va="top")
    ax.set_xlabel("Overall survival time (days)"); ax.set_ylabel("Survival probability"); ax.set_ylim(0,1.03); ax.legend(frameon=False,loc="lower left")
else: ax.text(.5,.5,"Overall survival unavailable",ha="center",va="center"); ax.axis("off")
panel(ax,"D","Exploratory median-stratified survival")
save(fig); print("TCGA figure saved",flush=True)
