#!/usr/bin/env python3
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patheffects as pe
BASE=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,CELL,panel,save
OLD=BASE.parent/"生信分析_论文级成果包"; TAB=OLD/"results"/"tables"; OUT=BASE/"results"; FIG=BASE/"figures"

# Figure 4: single-cell localization, patient-level expression and communication.
coord=pd.read_csv(OLD/"data"/"processed"/"GSE125449_dimred_coordinates.csv")
cellsum=pd.read_csv(TAB/"Table4_GSE125449_celltype_summary.csv"); cp=pd.read_csv(TAB/"Table12_CellPhoneDB_COL18A1_integrin.csv")
pat=pd.read_csv(OUT/"gse149614"/"Combined_GSE125449_GSE149614_patient_level.csv")
fig=plt.figure(figsize=(7.8,9.2)); gs=fig.add_gridspec(3,2,hspace=.58,wspace=.48)
ax=fig.add_subplot(gs[0,0]); order=["Malignant cell","HPC-like","T cell","B cell","TAM","CAF","TEC"]
for ct in order:
    q=coord[coord.cell_type.eq(ct)]; ax.scatter(q.tSNE1,q.tSNE2,s=3,c=CELL[ct],alpha=.55,linewidth=0)
    ax.text(q.tSNE1.median(),q.tSNE2.median(),ct.replace(" cell",""),fontsize=5.8,fontweight="bold",ha="center",path_effects=[pe.withStroke(linewidth=1.6,foreground="white")])
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("tSNE 1"); ax.set_ylabel("tSNE 2"); panel(ax,"A","Cellular landscape in GSE125449 Set 2")
ax=fig.add_subplot(gs[0,1]); q=coord.sort_values("COL18A1_log2CPM1"); sc=ax.scatter(q.tSNE1,q.tSNE2,s=3,c=q.COL18A1_log2CPM1,cmap="magma",vmin=0,vmax=np.quantile(q.COL18A1_log2CPM1,.99),linewidth=0,alpha=.7)
cb=fig.colorbar(sc,ax=ax,shrink=.75); cb.set_label("COL18A1 log2(CPM+1)"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("tSNE 1"); ax.set_ylabel("tSNE 2"); panel(ax,"B","COL18A1 expression across cells")
ax=fig.add_subplot(gs[1,0]); q=cellsum[(cellsum.scope=="HCC")&(cellsum.gene=="COL18A1")].set_index("cell_type").reindex(order)
xx=np.arange(len(order)); ax.bar(xx,q.mean_log2CPM1,color=[CELL[x] for x in order],width=.72)
ax.set_xticks(xx,[x.replace(" cell","") for x in order],rotation=35,ha="right"); ax.set_ylabel("Mean log2(CPM+1)"); panel(ax,"C","Cell-type expression in HCC cells")
ax2=ax.twinx(); ax2.scatter(xx,q.pct_expressing,color=C["dark"],s=18,marker="D",label="Expressing cells"); ax2.set_ylabel("Expressing cells (%)"); ax2.set_ylim(0,100); ax2.legend(frameon=False,loc="upper left",fontsize=6)
ax=fig.add_subplot(gs[1,1]); q=pat[pat.cell_type.isin(["CAF","TEC"])&pat.disease.eq("HCC")].copy(); q["group"]=q.dataset+"\n"+q.cell_type
sns.boxplot(data=q,x="dataset",y="COL18A1_pct_expressing",hue="cell_type",palette={"CAF":C["teal"],"TEC":C["orange"]},width=.55,showfliers=False,ax=ax)
sns.stripplot(data=q,x="dataset",y="COL18A1_pct_expressing",hue="cell_type",dodge=True,color=C["dark"],size=3,jitter=.15,alpha=.6,legend=False,ax=ax)
ax.set_xlabel(""); ax.set_ylabel("COL18A1-positive cells (%)"); ax.legend(frameon=False,title="",loc="upper left"); panel(ax,"D","Patient-level expression across two datasets")
ax=fig.add_subplot(gs[2,0]); cp=cp.copy(); cp["pair"]=cp.interacting_pair.str.replace("COL18A1_integrin_","",regex=False).str.replace("_complex","",regex=False); cp["condition"]=cp.scope+"\n"+cp.direction
pair_order=["a1b1","a2b1","a10b1","a11b1"]; cond_order=["HCC\nCAF|TEC","HCC\nTEC|CAF","all\nCAF|TEC","all\nTEC|CAF"]
mat=cp.pivot(index="pair",columns="condition",values="interaction_mean").reindex(pair_order)[cond_order]
sizes=cp.pivot(index="pair",columns="condition",values="interaction_score").reindex(pair_order)[cond_order]
for i,p in enumerate(pair_order):
    for j,c in enumerate(cond_order):
        ax.scatter(j,i,s=20+2*sizes.loc[p,c],c=mat.loc[p,c],cmap="viridis",vmin=0,vmax=.75,edgecolor="#666666",linewidth=.3)
        if cp[(cp.pair==p)&(cp.condition==c)].padj_BH_within_scope_all_CAF_TEC.iloc[0]<.05: ax.text(j,i,"*",ha="center",va="center",fontsize=9,color="white")
ax.set_xticks(range(4),cond_order); ax.set_yticks(range(4),["α1β1","α2β1","α10β1","α11β1"]); ax.set_xlabel("Dataset and annotated direction"); ax.set_ylabel("COL18A1–integrin complex"); panel(ax,"E","Candidate communication by permutation analysis")
ax.text(.02,-.28,"Point size: interaction score; color: mean expression; * BH P < 0.05",transform=ax.transAxes,fontsize=6)
ax=fig.add_subplot(gs[2,1]); q=cp[cp.pair.eq("a1b1")].set_index("condition").reindex(cond_order); bars=ax.bar(range(4),q.interaction_mean,color=[C["blue"],C["sky"],C["teal"],C["green"]],width=.65)
for i,v in enumerate(q.interaction_mean): ax.text(i,v+.025,"P < 0.001",ha="center",fontsize=6.3)
ax.set_xticks(range(4),cond_order); ax.set_ylim(0,.82); ax.set_ylabel("COL18A1–integrin α1β1 mean"); panel(ax,"F","Bidirectional CAF–TEC communication enrichment")
save(fig,FIG/"Fig4_Single_cell_localization_communication")

# Figure 6: independent replication and lineage/patient heterogeneity.
gse145=pd.read_csv(OUT/"gse14520"/"GSE14520_module_correlations.csv").set_index("module")
gse104=pd.read_csv(TAB/"Table5_GSE104580_microenvironment_modules.csv").set_index("module"); tcga=pd.read_csv(TAB/"Table9_TCGA_microenvironment_correlations.csv").set_index("module")
fig,axs=plt.subplots(2,2,figsize=(7.6,6.8)); fig.subplots_adjust(hspace=.55,wspace=.46)
ax=axs[0,0]; q=gse145.loc[["Endothelial","Hypoxia_predefined"]]; xx=np.arange(2); bars=ax.bar(xx,q.rho,color=[C["blue"],C["orange"]],width=.55)
for i,r in enumerate(q.itertuples()): ax.text(i,r.rho+(.025 if r.rho>=0 else -.025),f"P = {r.pvalue:.3g}\n{r.replication_decision.replace('_',' ')}",ha="center",va="bottom" if r.rho>=0 else "top",fontsize=6.5)
ax.axhline(0,color=C["dark"],lw=.7); ax.set_xticks(xx,["Endothelial","Hypoxia"]); ax.set_ylabel("COL18A1 Spearman ρ"); ax.set_ylim(min(-.55,q.rho.min()-.18),max(.35,q.rho.max()+.22)); panel(ax,"A","Directional coherence in GSE14520")
ax=axs[0,1]; labels=["GSE104580","TCGA-LIHC","GSE14520"]; endo=[gse104.loc["Endothelial","COL18A1_spearman_rho"],tcga.loc["Endothelial","COL18A1_spearman_rho"],gse145.loc["Endothelial","rho"]]; hypo=[gse104.loc["Hypoxia_predefined","COL18A1_spearman_rho"],tcga.loc["Hypoxia_predefined","COL18A1_spearman_rho"],gse145.loc["Hypoxia_predefined","rho"]]
xx=np.arange(3); w=.34; ax.bar(xx-w/2,endo,w,color=C["blue"],label="Endothelial"); ax.bar(xx+w/2,hypo,w,color=C["orange"],label="Hypoxia")
ax.axhline(0,color=C["dark"],lw=.7); ax.set_xticks(xx,labels); ax.set_ylabel("Spearman ρ"); ax.legend(frameon=False); panel(ax,"B","Cross-cohort microenvironment comparison")
ax=axs[1,0]; q=cellsum[(cellsum.gene=="COL18A1")&(cellsum.cell_type.isin(["CAF","TEC"]))&cellsum.scope.isin(["HCC","iCCA"])].copy(); q["group"]=q.scope+"\n"+q.cell_type
sns.barplot(data=q,x="scope",y="mean_log2CPM1",hue="cell_type",palette={"CAF":C["teal"],"TEC":C["orange"]},ax=ax)
ax.set_xlabel(""); ax.set_ylabel("Mean COL18A1 log2(CPM+1)"); ax.legend(frameon=False,title=""); panel(ax,"C","Lineage contrast within CAF and TEC")
ax=axs[1,1]; q=pat[pat.cell_type.isin(["CAF","TEC"])].copy(); q["dataset_disease"]=q.dataset+"\n"+q.disease
sns.boxplot(data=q,x="dataset_disease",y="COL18A1_pct_expressing",hue="cell_type",palette={"CAF":C["teal"],"TEC":C["orange"]},width=.55,showfliers=False,ax=ax)
sns.stripplot(data=q,x="dataset_disease",y="COL18A1_pct_expressing",hue="cell_type",dodge=True,color=C["dark"],size=3,jitter=.16,alpha=.55,legend=False,ax=ax)
ax.set_xlabel(""); ax.set_ylabel("COL18A1-positive cells (%)"); ax.legend(frameon=False,title="",loc="upper left"); panel(ax,"D","Patient and lineage heterogeneity")
save(fig,FIG/"Fig6_Cross_cohort_and_lineage_coherence")

# Figure S2: full genome-wide TACE contrast.
full=pd.read_csv(BASE/"results"/"reviewer_extensions"/"GSE104580_NR_vs_R_limma_genomewide.csv"); full=full.dropna(subset=["log2FC","limma_padj_genomewide"])
fig,ax=plt.subplots(figsize=(4.6,4.2)); y=-np.log10(full.limma_padj_genomewide.clip(lower=1e-50)); sig=(full.limma_padj_genomewide<.05)&(full.log2FC.abs()>.5)
ax.scatter(full.log2FC,y,s=4,c=np.where(sig,C["orange"],C["grey"]),alpha=.55,linewidth=0)
for g in ["COL18A1","COL4A5","COL1A1"]:
    q=full[full.gene.eq(g)].iloc[0]; ax.annotate(g,(q.log2FC,-np.log10(q.limma_padj_genomewide)),xytext=(4,4),textcoords="offset points",fontsize=7)
ax.set_xlabel("Nonresponse − response log2FC"); ax.set_ylabel("−log10(genome-wide BH P)"); panel(ax,"A","Genome-wide TACE-associated expression changes")
save(fig,FIG/"FigS2_GSE104580_genomewide")

# Figure S3: independent single-cell QC and annotation support.
qc=pd.read_csv(OUT/"gse149614"/"GSE149614_primary_tumor_cell_qc.csv"); ann=pd.read_csv(OUT/"gse149614"/"GSE149614_annotation_marker_check.csv")
fig=plt.figure(figsize=(7.5,6.8)); gs=fig.add_gridspec(2,2,hspace=.52,wspace=.46)
ax=fig.add_subplot(gs[0,0]); ax.scatter(qc.library_size,qc.mito_ratio*100,s=3,c=np.where(qc.qc_keep,C["teal"],C["red"]),alpha=.35,linewidth=0)
ax.axhline(10,ls="--",lw=.7,color=C["dark"]); ax.axvline(8000,ls="--",lw=.7,color=C["dark"]); ax.set_xlabel("UMI counts per primary-tumor cell"); ax.set_ylabel("Mitochondrial reads (%)"); panel(ax,"A","Independent QC of GSE149614 primary HCC")
ax=fig.add_subplot(gs[0,1]); q=qc[qc.qc_keep & qc.celltype.isin(["Fibroblast","Endothelial"])]; counts=q.groupby(["patient","celltype"]).size().unstack(fill_value=0).reindex(columns=["Fibroblast","Endothelial"],fill_value=0)
counts.plot(kind="bar",stacked=True,color=[C["teal"],C["orange"]],ax=ax,width=.72); ax.set_xlabel(""); ax.set_ylabel("Cells after QC"); ax.set_xticklabels(counts.index,rotation=35,ha="right"); ax.legend(frameon=False,title=""); panel(ax,"B","Patient-level CAF and TEC coverage")
ax=fig.add_subplot(gs[1,:]); d=ann.set_index("cell_type"); sns.heatmap(d[["mean_of_patient_marker_means"]],annot=True,fmt=".2f",cmap="YlGnBu",cbar_kws={"label":"Mean marker log2(CPM+1)"},ax=ax)
ax.set_xlabel(""); ax.set_ylabel(""); ax.set_xticks([]); panel(ax,"C","Canonical marker support for source annotations")
save(fig,FIG/"FigS3_GSE149614_QC_annotation")

# Figure S4: top CAF–TEC interactions across both directions and scopes.
allcp=pd.read_csv(TAB/"TableS22_CellPhoneDB_CAF_TEC_all_interactions.csv")
top=allcp.groupby("interacting_pair").interaction_mean.max().sort_values(ascending=False).head(20).index
q=allcp[allcp.interacting_pair.isin(top)].copy(); q["condition"]=q.scope+" | "+q.direction
mat=q.pivot_table(index="interacting_pair",columns="condition",values="interaction_mean",aggfunc="max").fillna(0)
mat=mat.loc[top]
fig,ax=plt.subplots(figsize=(7.4,6.6)); sns.heatmap(mat,cmap="viridis",linewidths=.2,cbar_kws={"label":"Interaction mean"},ax=ax)
ax.set_xticklabels(ax.get_xticklabels(),rotation=40,ha="right"); ax.set_yticklabels(ax.get_yticklabels(),fontsize=5.7); ax.set_xlabel(""); ax.set_ylabel(""); panel(ax,"A","Top candidate CAF–TEC ligand–receptor interactions")
save(fig,FIG/"FigS4_CellPhoneDB_CAF_TEC_interactions")
print("Figures 4, 6 and S2–S4 exported")
