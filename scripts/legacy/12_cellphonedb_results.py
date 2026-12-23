#!/usr/bin/env python3
"""整理CellPhoneDB CAF↔TEC结果并绘制论文级图；COL18A1不等同于endostatin。"""
from pathlib import Path
import gzip, json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.io import mmread
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

BASE=Path(__file__).resolve().parents[1]; RES=BASE/"results"/"cellphonedb"; TAB=BASE/"results"/"tables"; FIG=BASE/"figures"; RAW=BASE/"data"/"raw"
TAB.mkdir(parents=True,exist_ok=True); FIG.mkdir(exist_ok=True)
C={"blue":"#0072B2","orange":"#D55E00","green":"#009E73","gray":"#A0A4A8"}
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.labelsize":8,"axes.titlesize":9,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"pdf.fonttype":42,"svg.fonttype":"none"})
sns.set_style("ticks")

all_long=[]; direct=[]
for scope in ["HCC","all"]:
    m=pd.read_csv(RES/scope/"statistical_analysis_means_GSE125449.txt",sep="\t")
    p=pd.read_csv(RES/scope/"statistical_analysis_pvalues_GSE125449.txt",sep="\t")
    sc=pd.read_csv(RES/scope/"statistical_analysis_interaction_scores_GSE125449.txt",sep="\t")
    idcols=["id_cp_interaction","interacting_pair","classification","gene_a","gene_b","secreted","receptor_a","receptor_b"]
    for direction in ["CAF|TEC","TEC|CAF"]:
        q=m[idcols+[direction]].rename(columns={direction:"interaction_mean"}).copy()
        q["permutation_p"]=p[direction].values; q["interaction_score"]=sc[direction].values
        q["scope"]=scope; q["direction"]=direction
        all_long.append(q)
long=pd.concat(all_long,ignore_index=True)
long["padj_BH_within_scope_all_CAF_TEC"]=np.nan
for scope in ["HCC","all"]:
    idx=long.scope.eq(scope); long.loc[idx,"padj_BH_within_scope_all_CAF_TEC"]=multipletests(long.loc[idx,"permutation_p"],method="fdr_bh")[1]
long["is_collagen"]=long.interacting_pair.str.startswith("COL")|long.classification.fillna("").str.contains("Collagen",case=False)
long["is_COL18A1"]=long.interacting_pair.str.startswith("COL18A1_")
long["passes_p005"]=(long.permutation_p<.05)&(long.interaction_mean>0)
long.to_csv(TAB/"TableS22_CellPhoneDB_CAF_TEC_all_interactions.csv",index=False)
long[long.is_collagen].to_csv(TAB/"TableS23_CellPhoneDB_CAF_TEC_collagen.csv",index=False)
direct=long[long.is_COL18A1].copy()
direct.to_csv(TAB/"Table12_CellPhoneDB_COL18A1_integrin.csv",index=False)
pd.DataFrame([{"database":"CellPhoneDB v5.0.0 / software v5.0.1","n_interactions":2911,"COL18A1_gene_present":True,
               "COL18A1_UniProt":"P39060","COL18A1_pairs_detected":direct.interacting_pair.nunique(),
               "endostatin_as_separate_transcript":False,"interpretation":"Collagen XVIII-integrin adhesion; not direct endostatin signaling"}]).to_csv(TAB/"TableS24_CellPhoneDB_database_scope.csv",index=False)

# Expression support for the significant COL18A1-integrin alpha1beta1 pair.
genes=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_genes.tsv.gz","rb"),sep="\t",header=None,names=["ensg","symbol"])
barcodes=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_barcodes.tsv.gz","rb"),header=None)[0].tolist()
mat=mmread(gzip.open(RAW/"GSE125449_Set2_matrix.mtx.gz","rb")).tocsr()
ann=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_samples.txt.gz","rb"),sep="\t"); ann.columns=["patient","barcode","cell_type"]; ann=ann.set_index("barcode").loc[barcodes]
ctypes={"S351_P10_LCP34":"HCC","S364_P21_LCP65":"HCC","S365_P22_LCP66":"HCC","S355_P13_LCP42":"iCCA","S358_P16_LCP46":"iCCA","S305_P06_LCP56":"iCCA","S300_P02_LCP60":"iCCA"}
ann["disease"]=ann.patient.map(ctypes)
lib=np.asarray(mat.sum(axis=0)).ravel(); cpm=mat.multiply(1e6/lib).tocsr()
rows=[]
for g in ["COL18A1","ITGA1","ITGB1"]:
    hit=genes.index[genes.symbol.eq(g)].tolist(); v=np.asarray(cpm[hit,:].sum(axis=0)).ravel(); logv=np.log2(v+1)
    for scope,mask0 in [("HCC",ann.disease.eq("HCC").values),("all",np.ones(len(ann),dtype=bool))]:
        for ct in ["CAF","TEC","Malignant cell","HPC-like","TAM","T cell","B cell"]:
            mask=mask0 & ann.cell_type.eq(ct).values; vv=logv[mask]
            rows.append({"scope":scope,"gene":g,"cell_type":ct,"n_cells":len(vv),"mean_log2CPM1":vv.mean(),"pct_expressing":(vv>0).mean()*100})
support=pd.DataFrame(rows); support.to_csv(TAB/"TableS25_COL18A1_integrin_expression_support.csv",index=False)

# Figure 7.
fig=plt.figure(figsize=(7.4,7.2)); gs=fig.add_gridspec(2,2,hspace=.48,wspace=.52)
pair_order=["COL18A1_integrin_a1b1_complex","COL18A1_integrin_a2b1_complex","COL18A1_integrin_a10b1_complex","COL18A1_integrin_a11b1_complex"]
pair_labels=["α1β1","α2β1","α10β1","α11β1"]
for letter,scope,slot in [("A","HCC",gs[0,0]),("B","all",gs[0,1])]:
    ax=fig.add_subplot(slot); d=direct[direct.scope.eq(scope)]
    for direction,color,offset in [("CAF|TEC",C["blue"],-.12),("TEC|CAF",C["orange"],.12)]:
        q=d[d.direction.eq(direction)].set_index("interacting_pair").loc[pair_order]
        x=np.arange(4)+offset; ax.bar(x,q.interaction_mean,width=.22,color=color,alpha=.8,label=direction.replace("|"," → "))
        for xx,(_,r) in zip(x,q.iterrows()):
            ax.text(xx,r.interaction_mean+.025,"P<0.001" if r.permutation_p<.001 else "NS",ha="center",fontsize=6,fontweight="bold" if r.permutation_p<.001 else "normal")
    ax.set_xticks(range(4),pair_labels); ax.set_ylabel("CellPhoneDB interaction mean"); ax.set_xlabel("COL18A1 receptor complex")
    ax.legend(frameon=False); sns.despine(ax=ax); ax.set_title("HCC only" if scope=="HCC" else "HCC + iCCA",loc="left",fontweight="bold")
    ax.text(-.17,1.06,letter,transform=ax.transAxes,fontsize=11,fontweight="bold")
# Detection support.
ax=fig.add_subplot(gs[1,0]); q=support[(support.scope=="HCC")&support.cell_type.isin(["CAF","TEC"])]
for yi,g in enumerate(["COL18A1","ITGA1","ITGB1"]):
    for xi,ct in enumerate(["CAF","TEC"]):
        r=q[(q.gene==g)&(q.cell_type==ct)].iloc[0]
        ax.scatter(xi,yi,s=20+r.pct_expressing*4,c=r.mean_log2CPM1,cmap="viridis",vmin=0,vmax=3,edgecolor="#555555",linewidth=.3)
        ax.text(xi,yi-.25,f"{r.pct_expressing:.0f}%",ha="center",fontsize=7)
ax.set_xticks([0,1],["CAF","TEC"]); ax.set_yticks(range(3),["COL18A1","ITGA1","ITGB1"]); ax.set_ylim(2.6,-.6); sns.despine(ax=ax)
ax.set_title("HCC expression support",loc="left",fontweight="bold"); ax.text(-.17,1.06,"C",transform=ax.transAxes,fontsize=11,fontweight="bold")
sm=plt.cm.ScalarMappable(cmap="viridis",norm=plt.Normalize(0,3)); cb=fig.colorbar(sm,ax=ax,shrink=.55,pad=.04); cb.set_label("Mean log2(CPM+1)",fontsize=7); cb.ax.tick_params(labelsize=6)
# Strongest collagen-integrin interactions for context.
ax=fig.add_subplot(gs[1,1]); q=long[(long.scope=="HCC")&(long.direction=="CAF|TEC")&long.is_collagen&long.passes_p005].copy()
q=q.sort_values("interaction_mean",ascending=False).head(10).sort_values("interaction_mean")
labels=[x.replace("_integrin_","–").replace("_complex","").replace("COL","COL") for x in q.interacting_pair]
ax.barh(labels,q.interaction_mean,color=C["green"],height=.62); ax.set_xlabel("Interaction mean"); ax.set_title("Leading significant collagen interactions\nCAF → TEC, HCC",loc="left",fontweight="bold"); sns.despine(ax=ax)
ax.text(-.25,1.06,"D",transform=ax.transAxes,fontsize=11,fontweight="bold")
fig.text(.99,.99,"Collagen XVIII transcript/protein interactions; not endostatin-specific",ha="right",va="top",fontsize=7,color="#555555")
for ext in ["pdf","svg"]: fig.savefig(FIG/f"Fig7_CellPhoneDB_COL18A1_integrin.{ext}",bbox_inches="tight")
fig.savefig(FIG/"Fig7_CellPhoneDB_COL18A1_integrin.png",dpi=400,bbox_inches="tight")
fig.savefig(FIG/"Fig7_CellPhoneDB_COL18A1_integrin.tiff",dpi=600,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"})
print(direct[["scope","direction","interacting_pair","interaction_mean","permutation_p","padj_BH_within_scope_all_CAF_TEC"]].to_string(index=False),flush=True)
