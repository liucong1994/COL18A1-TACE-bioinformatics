#!/usr/bin/env python3
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
BASE=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,panel,save
R=BASE/"results"/"v3"/"cptac_protein"
x=pd.read_csv(R/"CPTAC_COL18A1_nRPX_sample_level.csv")
w=pd.read_csv(R/"CPTAC_COL18A1_nRPX_paired.csv")
s=json.loads((R/"CPTAC_COL18A1_protein_summary.json").read_text())
fig,axs=plt.subplots(1,3,figsize=(8.3,3.25)); fig.subplots_adjust(wspace=.43)
ax=axs[0]
order=["Adjacent non-tumor","Tumor"]
sns.violinplot(data=x,x="tissue",y="nRPX_log2_ratio",hue="tissue",order=order,hue_order=order,palette=[C["sky"],C["gold"]],inner=None,linewidth=0,cut=0,alpha=.55,legend=False,ax=ax)
rng=np.random.default_rng(28)
for i,g in enumerate(order):
    v=x.loc[x.tissue.eq(g),"nRPX_log2_ratio"].to_numpy(); ax.scatter(rng.normal(i,.055,len(v)),v,s=5,color=C["blue"] if i==0 else C["orange"],alpha=.28,linewidth=0)
    ax.scatter(i,np.median(v),marker="D",s=35,color=C["dark"],zorder=4)
ax.set_ylabel("COL18A1 nRPX (log2 protein ratio)"); ax.set_xlabel(""); panel(ax,"A","CPTAC-LIHC protein abundance")
ax.text(.03,.97,f"Median: {s['adjacent_median']:.1f} → {s['tumor_median']:.1f}\nUnpaired Wilcoxon P = {s['unpaired_ranksum_sensitivity_p']:.2e}",transform=ax.transAxes,va="top",fontsize=6.8)
ax=axs[1]; delta=w.Tumor_minus_adjacent
ax.hist(delta,bins=np.arange(-1.05,1.15,.1),color=C["sky"],edgecolor="white",lw=.5)
ax.axvline(0,color=C["dark"],ls="--",lw=.8); ax.axvline(delta.median(),color=C["orange"],lw=1.4,label=f"Median +{delta.median():.1f}")
ax.set_xlabel("Tumor − adjacent nRPX"); ax.set_ylabel("PDC case pairs"); ax.legend(frameon=False,fontsize=6.5,loc="lower right"); panel(ax,"B","Within-case paired sensitivity")
ax.text(.03,.97,f"{s['n_tumor_higher']} higher / {s['n_tumor_lower']} lower / {s['n_no_difference']} equal\nPaired Wilcoxon P = {s['paired_wilcoxon_p']:.2e}",transform=ax.transAxes,va="top",fontsize=6.8)
ax=axs[2]; ax.axis("off")
text=("Evidence gained\n\n"
      "• Tumor protein is higher in an independent\n  CPTAC cohort, concordant with DIA-MS.\n\n"
      "• All 330 HPA sample IDs map to PDC records;\n  tissue labels are fully concordant.\n\n"
      "Evidence not gained\n\n"
      "• No verified patient-matched transcriptome.\n"
      "• No usable PDC death/follow-up records.\n"
      "• No TACE-response labels.\n"
      "• nRPX values are displayed to one decimal.\n\n"
      "Therefore: protein-context evidence, not\nTACE, mRNA–protein or OS validation.")
ax.text(0,1,text,va="top",fontsize=7.2,linespacing=1.38,color=C["dark"]); panel(ax,"C","Evidence boundaries")
save(fig,BASE/"figures"/"FigS12_CPTAC_protein_evidence")
print("Figure S12 exported")
