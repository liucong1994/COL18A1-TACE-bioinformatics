from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
BASE=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,panel,save
OUT=BASE/"results"/"tcga_extended"; corr=pd.read_csv(OUT/"TCGA_vascular_immune_correlations.csv"); gsea=pd.read_csv(OUT/"TCGA_COL18A1_Hallmark_GSEA.csv")
fig,axs=plt.subplots(1,2,figsize=(7.6,4.4)); fig.subplots_adjust(wspace=.65)
ax=axs[0]; d=corr.sort_values("rho"); labels=[x.replace("ssGSEA: ","") for x in d.analysis]; colors=[C["blue"] if x<0 else C["orange"] for x in d.rho]
ax.barh(labels,d.rho,color=colors,height=.68)
for i,(rho,q) in enumerate(zip(d.rho,d.padj_BH)):
    if q<.05: ax.text(rho+(.015 if rho>=0 else -.015),i,"*",ha="left" if rho>=0 else "right",va="center",fontsize=10,color=C["red"])
ax.axvline(0,color=C["dark"],lw=.7); ax.set_xlabel("Spearman ρ with COL18A1"); panel(ax,"A","Vascular and immune correlates in TCGA-LIHC")
ax.text(.02,.02,"* BH P < 0.05; ssGSEA uses MCP-counter marker sets",transform=ax.transAxes,fontsize=6.2)
ax=axs[1]; sig=gsea[pd.to_numeric(gsea["FDR q-val"],errors="coerce")<.05].copy(); sig["absNES"]=sig.NES.abs(); top=sig.sort_values("absNES",ascending=False).head(14).sort_values("NES")
labels=top.Term.str.replace("Response","Resp.",regex=False).replace({"Pperoxisome":"Peroxisome"}); colors=[C["blue"] if x<0 else C["orange"] for x in top.NES]
ax.barh(labels,top.NES,color=colors,height=.68); ax.axvline(0,color=C["dark"],lw=.7); ax.set_xlabel("Normalized enrichment score"); panel(ax,"B","Hallmark programs by COL18A1 median split")

save(fig,BASE/"figures"/"FigS6_TCGA_ssGSEA_Hallmark")
print("Supplementary Figure S6 exported")
