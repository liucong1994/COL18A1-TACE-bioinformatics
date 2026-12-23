#!/usr/bin/env python3
"""GSE125449：高变基因-PCA-tSNE、细胞分布与COL18A1表达分布。"""
from pathlib import Path
import gzip, json
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patheffects as path_effects

BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"; PROC=BASE/"data"/"processed"; FIG=BASE/"figures"; TAB=BASE/"results"/"tables"
PROC.mkdir(parents=True,exist_ok=True); FIG.mkdir(exist_ok=True); TAB.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.labelsize":8,"axes.titlesize":9,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"pdf.fonttype":42,"svg.fonttype":"none"})
sns.set_style("ticks")

genes=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_genes.tsv.gz","rb"),sep="\t",header=None,names=["ensg","symbol"])
barcodes=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_barcodes.tsv.gz","rb"),header=None)[0].tolist()
mat=mmread(gzip.open(RAW/"GSE125449_Set2_matrix.mtx.gz","rb")).tocsr()
ann=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_samples.txt.gz","rb"),sep="\t"); ann.columns=["patient","barcode","cell_type"]; ann=ann.set_index("barcode").loc[barcodes]
ctypes={"S351_P10_LCP34":"HCC","S364_P21_LCP65":"HCC","S365_P22_LCP66":"HCC","S355_P13_LCP42":"iCCA","S358_P16_LCP46":"iCCA","S305_P06_LCP56":"iCCA","S300_P02_LCP60":"iCCA"}
ann["disease"]=ann.patient.map(ctypes)
keep=ann.cell_type.ne("unclassified").values
mat=mat[:,keep]; ann=ann.loc[keep].copy()
lib=np.asarray(mat.sum(axis=0)).ravel(); cpm=mat.multiply(1e6/lib).tocsr()
# Log normalize full matrix, then select 2,000 genes by dispersion.
logmat=cpm.copy(); logmat.data=np.log2(logmat.data+1)
mean=np.asarray(logmat.mean(axis=1)).ravel(); mean2=np.asarray(logmat.power(2).mean(axis=1)).ravel(); var=mean2-mean**2
disp=var/(mean+1e-6); disp[mean==0]=0
hvg=np.argsort(disp)[-2000:]
X=logmat[hvg,:].toarray().T
X=StandardScaler().fit_transform(X); X=np.clip(X,-10,10)
pca=PCA(n_components=50,svd_solver="randomized",random_state=42)
PC=pca.fit_transform(X)
tsne=TSNE(n_components=2,perplexity=30,init="pca",learning_rate="auto",max_iter=1000,random_state=42,method="barnes_hut")
TS=tsne.fit_transform(PC)
# COL18A1 expression on identical cells.
hit=genes.index[genes.symbol.eq("COL18A1")].tolist(); col=np.asarray(cpm[hit,:].sum(axis=0)).ravel(); col=np.log2(col+1)
print("DIMENSIONS",len(ann),mat.shape,cpm.shape,PC.shape,TS.shape,len(col),len(hit),flush=True)
coord=pd.DataFrame({"barcode":ann.index,"patient":ann.patient.values,"disease":ann.disease.values,"cell_type":ann.cell_type.values,
                    "COL18A1_log2CPM1":col,"tSNE1":TS[:,0],"tSNE2":TS[:,1]})
coord.to_csv(PROC/"GSE125449_dimred_coordinates.csv",index=False)
pd.Series(genes.symbol.iloc[hvg].values,name="symbol").to_csv(PROC/"GSE125449_2000_highly_variable_genes.csv",index=False)
qc={"annotated_cells":len(coord),"genes_input":mat.shape[0],"highly_variable_genes":len(hvg),"PCA_components":50,
    "PCA_explained_variance_fraction":float(pca.explained_variance_ratio_.sum()),"tSNE_perplexity":30,"tSNE_max_iter":1000,"random_seed":42}
(BASE/"results"/"scrna_dimred_qc.json").write_text(json.dumps(qc,indent=2),encoding="utf-8")

colors={"Malignant cell":"#4C78A8","HPC-like":"#72B7B2","T cell":"#E45756","B cell":"#F2CF5B","TAM":"#B279A2","CAF":"#009E73","TEC":"#D55E00"}
order=["Malignant cell","HPC-like","T cell","B cell","TAM","CAF","TEC"]
def save(fig,name):
    for ext in ["pdf","svg"]: fig.savefig(FIG/f"{name}.{ext}",bbox_inches="tight")
    fig.savefig(FIG/f"{name}.png",dpi=400,bbox_inches="tight")
    fig.savefig(FIG/f"{name}.tiff",dpi=600,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)
def panel(ax,l,title):
    ax.text(-.14,1.05,l,transform=ax.transAxes,fontsize=11,fontweight="bold"); ax.set_title(title,loc="left",fontweight="bold",pad=8)
    ax.set_xlabel("tSNE 1"); ax.set_ylabel("tSNE 2"); sns.despine(ax=ax); ax.set_xticks([]); ax.set_yticks([])

fig=plt.figure(figsize=(7.5,7.4)); gs=fig.add_gridspec(2,2,hspace=.35,wspace=.35)
ax=fig.add_subplot(gs[0,0])
for ct in order:
    q=coord[coord.cell_type.eq(ct)]
    ax.scatter(q.tSNE1,q.tSNE2,s=4,c=colors[ct],alpha=.7,linewidth=0)
    ax.text(
        q.tSNE1.median(),q.tSNE2.median(),ct.replace(" cell",""),
        fontsize=6.5,fontweight="bold",ha="center",va="center",
        path_effects=[path_effects.withStroke(linewidth=2,foreground="white")]
    )
panel(ax,"A","Cell types")
ax=fig.add_subplot(gs[0,1])
for dis,c in [("HCC","#0072B2"),("iCCA","#D55E00")]:
    q=coord[coord.disease.eq(dis)]; ax.scatter(q.tSNE1,q.tSNE2,s=4,c=c,alpha=.65,linewidth=0,label=f"{dis} (n={len(q)})")
ax.legend(frameon=False,markerscale=2,loc="upper left",bbox_to_anchor=(1.01,1.02)); panel(ax,"B","Disease of origin")
ax=fig.add_subplot(gs[1,0]); q=coord.sort_values("COL18A1_log2CPM1")
sc=ax.scatter(q.tSNE1,q.tSNE2,s=5,c=q.COL18A1_log2CPM1,cmap="magma",vmin=0,vmax=np.quantile(q.COL18A1_log2CPM1,.99),linewidth=0,alpha=.8)
cb=fig.colorbar(sc,ax=ax,shrink=.7); cb.set_label("COL18A1 log2(CPM+1)"); panel(ax,"C","COL18A1 expression")
ax=fig.add_subplot(gs[1,1]); sns.violinplot(data=coord,x="cell_type",y="COL18A1_log2CPM1",order=order,hue="cell_type",palette=colors,legend=False,cut=0,inner="box",linewidth=.7,ax=ax)
ax.set_xticklabels([x.replace(" cell","") for x in order],rotation=30,ha="right"); ax.set_xlabel(""); ax.set_ylabel("COL18A1 log2(CPM+1)"); sns.despine(ax=ax)
ax.text(-.14,1.05,"D",transform=ax.transAxes,fontsize=11,fontweight="bold"); ax.set_title("COL18A1 distribution by cell type",loc="left",fontweight="bold",pad=8)
save(fig,"FigS3_GSE125449_tSNE_COL18A1")

# Patient composition and HCC-only localization on the same t-SNE coordinates.
fig=plt.figure(figsize=(7.4,3.6)); gs=fig.add_gridspec(1,2,wspace=.45)
ax=fig.add_subplot(gs[0,0]); hcc=coord[coord.disease.eq("HCC")]
patient_colors=dict(zip(sorted(hcc.patient.unique()),["#0072B2","#D55E00","#009E73"]))
for p,c in patient_colors.items():
    q=hcc[hcc.patient.eq(p)]; ax.scatter(q.tSNE1,q.tSNE2,s=6,c=c,alpha=.7,linewidth=0,label=p)
ax.legend(frameon=False,markerscale=2,fontsize=6,loc="upper left",bbox_to_anchor=(1.01,1.02),title="HCC patient"); panel(ax,"A","HCC-only cells by patient")
ax=fig.add_subplot(gs[0,1]); counts=coord.groupby(["disease","patient","cell_type"]).size().rename("n").reset_index()
prop=counts.copy(); prop["percent"]=prop.n/prop.groupby(["disease","patient"]).n.transform("sum")*100
patients=sorted(prop.patient.unique()); bottom=np.zeros(len(patients))
for ct in order:
    q=prop[prop.cell_type.eq(ct)].set_index("patient").reindex(patients).fillna(0); vals=q.percent.values
    ax.bar(range(len(patients)),vals,bottom=bottom,color=colors[ct],width=.75,label=ct,edgecolor="white",linewidth=.25); bottom+=vals
ax.set_xticks(range(len(patients)),patients,rotation=45,ha="right"); ax.set_ylim(0,100); ax.set_ylabel("Cell-type composition (%)"); ax.set_xlabel("Patient")
ax.legend(frameon=False,fontsize=6,ncol=2,loc="upper left",bbox_to_anchor=(1.01,1.02)); sns.despine(ax=ax)
ax.text(-.16,1.06,"B",transform=ax.transAxes,fontsize=11,fontweight="bold"); ax.set_title("Patient-level cell composition",loc="left",fontweight="bold",pad=8)
save(fig,"FigS4_GSE125449_patient_distribution")
print(json.dumps(qc,indent=2),flush=True)
