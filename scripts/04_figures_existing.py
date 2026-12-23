#!/usr/bin/env python3
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from sklearn.metrics import roc_curve
from scipy import stats
BASE=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,CELL,panel,save
OLD=BASE.parent/"生信分析_论文级成果包"; TAB=OLD/"results"/"tables"; PROC=OLD/"data"/"processed"; FIG=BASE/"figures"

# Figure 1: tiered public-data design, no clinical or wet-lab claims.
fig,ax=plt.subplots(figsize=(7.5,5.2)); ax.set_xlim(0,10); ax.set_ylim(0,10); ax.axis("off")
ax.text(.2,9.65,"Tiered analysis of COL18A1 in fibrosis, HCC and TACE response",fontsize=14,fontweight="bold",color=C["dark"])
ax.text(.2,9.18,"Public data reanalysis only · no institutional clinical or experimental data",fontsize=8.5,color=C["red"])
boxes=[(.35,6.05,2.7,2.10,"DISCOVERY","GSE89377\n107 liver specimens\n\nGSE104580\n147 pretreatment HCC",C["blue"]),
       (3.65,6.05,2.7,2.10,"BIOLOGICAL CONTEXT","GSE125449 Set 2\n4,729 annotated cells\n\nGSE149614\n10 patients; primary HCC",C["teal"]),
       (6.95,6.05,2.7,2.10,"ROBUSTNESS","TCGA-LIHC\n371 tumors + 50 normal\n\nGSE14520\nIndependent HCC cohort",C["purple"])]
for x,y,w,h,title,txt,col in boxes:
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=.06,rounding_size=.08",facecolor=col,edgecolor="none",alpha=.95))
    ax.text(x+.15,y+h-.25,title,fontsize=8,fontweight="bold",color="white")
    ax.text(x+.15,y+h-.60,txt,fontsize=7.1,color="white",va="top",linespacing=1.20)
for x in [3.08,6.38]: ax.add_patch(FancyArrowPatch((x,7.18),(x+.5,7.18),arrowstyle="-|>",mutation_scale=13,color=C["grey"],lw=1.5))
analyses=[(.45,3.95,2.55,1.05,"Collagen-family effects","Fixed probes · dual BH correction"),(3.72,3.95,2.55,1.05,"Cellular localization","Patient-level expression · CellPhoneDB"),(6.99,3.95,2.55,1.05,"External coherence","Modules · Ishak negative control · Cox")]
for x,y,w,h,title,txt in analyses:
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=.04",facecolor=C["light"],edgecolor="#C8D4D8")); ax.text(x+.12,y+.70,title,fontweight="bold",fontsize=8,color=C["dark"]); ax.text(x+.12,y+.30,txt,fontsize=6.5,color=C["dark"])
for x in [1.7,5,8.3]: ax.add_patch(FancyArrowPatch((x,6.28),(x,5.08),arrowstyle="-|>",mutation_scale=12,color=C["grey"],lw=1.2))
ax.add_patch(FancyBboxPatch((1.25,.55),7.5,2.05,boxstyle="round,pad=.08",facecolor="#FAFBFC",edgecolor="#B7C4CA"))
ax.text(1.55,2.25,"Interpretation boundaries",fontweight="bold",fontsize=9,color=C["dark"])
ax.text(1.55,1.78,"Association, not causation  ·  Transcript co-expression, not protein interaction  ·  Cells ≠ patients",fontsize=7.5,color=C["dark"])
ax.text(1.55,1.33,"TCGA/GSE14520 are not TACE validation cohorts  ·  Nested CV is not external validation",fontsize=7.5,color=C["dark"])
ax.text(1.55,.88,"MR and spatial analysis stopped at feasibility gates  ·  Virtual KO is supplementary and unstable",fontsize=7.5,color=C["red"])
save(fig,FIG/"Fig1_Tiered_study_design")

# Shared expression objects.
X893=pd.read_pickle(PROC/"GSE89377_gene_expression.pkl").T; M893=pd.read_pickle(PROC/"GSE89377_metadata.pkl").set_index("sample").loc[X893.index]
t2=pd.read_csv(BASE/"results"/"reviewer_extensions"/"GSE89377_limma_collagen.csv"); t2=t2[t2.contrast.eq("CS")].set_index("gene")
order893=["Normal","Chronic_hepatitis","Cirrhosis","Dysplastic_nodule","Early_HCC"]
labels893=["Normal","Chronic\nhepatitis","Cirrhosis","Dysplastic\nnodule","Early HCC"]
genes893=[g for g in t2.index if g in X893.columns]
means=pd.DataFrame({g:X893.loc[M893.group.eq(g),genes893].mean() for g in order893},index=genes893)
zmean=means.sub(means.mean(axis=1),axis=0).div(means.std(axis=1).replace(0,np.nan),axis=0).fillna(0)
fig=plt.figure(figsize=(7.6,8.4)); gs=fig.add_gridspec(2,2,height_ratios=[1.18,.82],hspace=.50,wspace=.45)
ax=fig.add_subplot(gs[0,0]); sns.heatmap(zmean.T,cmap="RdBu_r",center=0,vmin=-2,vmax=2,xticklabels=True,yticklabels=labels893,cbar_kws={"label":"Row-wise Z of group mean"},ax=ax)
for j,g in enumerate(genes893):
    if t2.loc[g,"limma_padj_collagen"]<.05: ax.text(len(order893)+.06,j+.5,"*",va="center",fontsize=9,color=C["red"])
ax.set_xticklabels(genes893,rotation=90,fontsize=5.2); ax.set_xlabel(""); ax.set_ylabel(""); panel(ax,"A","Selective collagen remodeling across liver states")
ax.text(.02,.98,"* collagen-set BH P < 0.05",transform=ax.transAxes,fontsize=6,color=C["red"],va="top",bbox={"facecolor":"white","edgecolor":"none","alpha":.85,"pad":1})
ax=fig.add_subplot(gs[0,1]); q=M893.group.isin(order893[:3]); d=pd.DataFrame({"group":M893.loc[q,"group"],"COL18A1":X893.loc[q,"COL18A1"]})
sns.boxplot(data=d,x="group",y="COL18A1",order=order893[:3],color=C["sky"],width=.55,showfliers=False,ax=ax)
sns.stripplot(data=d,x="group",y="COL18A1",order=order893[:3],color=C["dark"],size=2.2,jitter=.16,alpha=.55,ax=ax)
ax.set_xticks(range(3),labels893[:3]); ax.set_xlabel(""); ax.set_ylabel("COL18A1 log2 expression")
ax.text(.02,.98,f"Cirrhosis − normal = {t2.loc['COL18A1','Cirrhosis_vs_Normal_log2FC']:.3f}\nBH P = {t2.loc['COL18A1','limma_padj_collagen']:.3f}",transform=ax.transAxes,va="top",fontsize=7)
panel(ax,"B","COL18A1 decreases across ordered states")
ax=fig.add_subplot(gs[1,0]); x=t2.stage_trend_rho; y=-np.log10(t2.trend_padj_collagen.astype(float)); cols=[C["orange"] if g=="COL18A1" else C["grey"] for g in t2.index]
ax.scatter(x,y,s=16,c=cols,alpha=.75,linewidth=0)
offsets={"COL18A1":(5,5),"COL1A2":(-50,-10),"COL4A5":(-45,-25),"COL15A1":(-50,14)}
for g in ["COL18A1","COL1A2","COL4A5","COL15A1"]:
    ax.annotate(g,(t2.loc[g,"stage_trend_rho"],-np.log10(t2.loc[g,"trend_padj_collagen"])),xytext=offsets[g],textcoords="offset points",fontsize=6.5)
ax.axhline(-np.log10(.05),ls="--",lw=.7,color=C["dark"]); ax.set_ylim(-.10,2.25); ax.set_xlabel("Spearman ρ: normal → hepatitis → cirrhosis"); ax.set_ylabel("−log10(collagen-set BH P)"); panel(ax,"C","Ordered disease-stage trend")
ax=fig.add_subplot(gs[1,1]); genes=["COL18A1","COL1A2","COL4A5","COL15A1"]; yy=np.arange(len(genes))[::-1]
for y,g in zip(yy,genes):
    lo=t2.loc[g,"CI_low"]; hi=t2.loc[g,"CI_high"]; fc=t2.loc[g,"log2FC"]
    ax.errorbar(fc,y,xerr=[[fc-lo],[hi-fc]],fmt="o",ms=5,color=C["blue"] if fc<0 else C["orange"],capsize=3,lw=1.2)
ax.axvline(0,color=C["dark"],lw=.7,ls="--"); ax.set_yticks(yy,genes); ax.set_xlabel("Cirrhosis − normal log2FC (95% CI)"); panel(ax,"D","Divergent effects within the collagen family")
save(fig,FIG/"Fig2_Fibrosis_collagen_remodeling",tight=False)

# Figure 3: TACE association, composition adjustment, honest discrimination.
X=pd.read_pickle(PROC/"GSE104580_gene_expression.pkl").T; meta=pd.read_pickle(PROC/"GSE104580_metadata.pkl").set_index("sample").loc[X.index]; y=meta.group.eq("Response").astype(int).to_numpy(); score=X.COL18A1.to_numpy()
t3=pd.read_csv(BASE/"results"/"reviewer_extensions"/"GSE104580_limma_collagen.csv").set_index("gene"); adj=pd.read_csv(TAB/"Table6_GSE104580_composition_adjusted_models.csv"); cv=pd.read_csv(TAB/"Table7_GSE104580_candidate_models_nestedCV.csv")
fig,axs=plt.subplots(2,2,figsize=(7.5,6.5)); fig.subplots_adjust(hspace=.50,wspace=.42)
ax=axs[0,0]; d=pd.DataFrame({"group":np.where(y==1,"Responder","Nonresponder"),"COL18A1":score})
sns.boxplot(data=d,x="group",y="COL18A1",order=["Responder","Nonresponder"],palette={"Responder":C["blue"],"Nonresponder":C["orange"]},width=.52,showfliers=False,ax=ax)
sns.stripplot(data=d,x="group",y="COL18A1",order=["Responder","Nonresponder"],color=C["dark"],size=1.8,jitter=.17,alpha=.45,ax=ax)
ax.set_xlabel(""); ax.set_ylabel("Pretreatment COL18A1 log2 expression"); ax.text(.03,.97,f"Nonresponse − response = {t3.loc['COL18A1','NR_vs_Response_log2FC']:.3f}\nCollagen-set BH P = {t3.loc['COL18A1','limma_padj_collagen']:.2e}",transform=ax.transAxes,va="top",fontsize=7); panel(ax,"A","Lower COL18A1 in TACE nonresponders")
ax=axs[0,1]; fpr,tpr,_=roc_curve(y,score); ax.plot(fpr,tpr,color=C["blue"],lw=1.8,label=f"AUC = {t3.loc['COL18A1','AUC_response']:.3f}\n95% CI {t3.loc['COL18A1','AUC_CI_low']:.3f}–{t3.loc['COL18A1','AUC_CI_high']:.3f}")
ax.plot([0,1],[0,1],"--",color=C["grey"],lw=.8); ax.set(xlabel="1 − specificity",ylabel="Sensitivity",xlim=(0,1),ylim=(0,1)); ax.legend(frameon=False,loc="lower right"); panel(ax,"B","Descriptive discrimination, not a clinical tool")
ax=axs[1,0]; sel=adj[((adj.model=="M1_COL18A1")|(adj.model=="M3_COL18A1_Endothelial")|(adj.model=="M4_COL18A1_Endothelial_CAF"))&adj.term.eq("COL18A1")]
labels=["M1: COL18A1","M3: + endothelial","M4: + endothelial + CAF"]; yy=np.arange(3)[::-1]
for yy0,(_,r) in zip(yy,sel.iterrows()):
    ax.errorbar(r.OR_per_SD,yy0,xerr=[[r.OR_per_SD-r.OR_CI_low],[r.OR_CI_high-r.OR_per_SD]],fmt="o",ms=5,color=C["teal"],capsize=3,lw=1.2)
ax.axvline(1,ls="--",color=C["dark"],lw=.7); ax.set_yticks(yy,labels); ax.set_xlabel("Response OR per 1 SD COL18A1 (95% CI)"); ax.set_xlim(.5,3.7); panel(ax,"C","Association attenuates after module adjustment")
ax.text(.98,.75,"M4: OR 1.530; P = 0.050",transform=ax.transAxes,ha="right",fontsize=7,color=C["red"],bbox={"facecolor":"white","edgecolor":"none","alpha":.8,"pad":1})
ax=axs[1,1]; xx=np.arange(len(cv)); apparent=cv.apparent_AUC.to_numpy(); nested=cv.nested_CV_AUC_mean.to_numpy(); err=cv.nested_CV_AUC_SD.to_numpy()
ax.errorbar(xx-.06,apparent,yerr=np.zeros(len(xx)),fmt="o",ms=5,color=C["orange"],label="Apparent AUC")
ax.errorbar(xx+.06,nested,yerr=err,fmt="o",ms=5,color=C["blue"],capsize=3,label="Repeated nested-CV AUC (mean ± SD)")
for i in xx: ax.plot([i-.06,i+.06],[apparent[i],nested[i]],color=C["grey"],lw=.7)
ax.set_xticks(xx,["M1\n1 gene","M2\n2 genes","M3\n3 genes","M4\n23 genes"]); ax.set_ylim(.60,.93); ax.set_ylabel("AUC"); ax.legend(frameon=False,loc="lower right",fontsize=6.3); panel(ax,"D","Apparent gain shrinks under internal validation")
save(fig,FIG/"Fig3_TACE_association_and_discrimination")

# Figure 5: modules, Ishak negative control, TCGA survival.
gse=pd.read_csv(TAB/"Table5_GSE104580_microenvironment_modules.csv").set_index("module"); g893=pd.read_csv(TAB/"TableS18_GSE89377_microenvironment_modules.csv").set_index("module"); tcga=pd.read_csv(TAB/"Table9_TCGA_microenvironment_correlations.csv").set_index("module")
mod_order=["Endothelial","CAF_myofibroblast","Basement_membrane_ECM","Hypoxia_predefined","Neutrophil"]
rhos=pd.DataFrame({"GSE104580":gse.COL18A1_spearman_rho,"GSE89377":g893.COL18A1_spearman_rho,"TCGA-LIHC":tcga.COL18A1_spearman_rho}).reindex(mod_order)
fig=plt.figure(figsize=(7.5,7.1)); gs=fig.add_gridspec(2,2,hspace=.52,wspace=.45)
ax=fig.add_subplot(gs[0,0]); sns.heatmap(rhos,cmap="RdBu_r",center=0,vmin=-.65,vmax=.65,annot=True,fmt=".2f",linewidths=.5,linecolor="white",cbar_kws={"label":"COL18A1 Spearman ρ"},ax=ax)
ax.set_xticklabels(ax.get_xticklabels(),rotation=30,ha="right"); ax.set_yticklabels(["Endothelial","CAF/myofibroblast","Basement membrane/ECM","Hypoxia","Neutrophil"],rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel(ax,"A","Microenvironment correlations across cohorts")
ax=fig.add_subplot(gs[0,1]); mods=pd.read_csv(TAB/"TableS8_GSE104580_module_scores.csv"); long=mods.melt(id_vars=["sample","response_group"],value_vars=["Endothelial","Hypoxia_predefined"],var_name="module",value_name="score")
long["module"]=long.module.map({"Endothelial":"Endothelial","Hypoxia_predefined":"Hypoxia"})
sns.boxplot(data=long,x="module",y="score",hue="response_group",palette={"Response":C["blue"],"Nonresponse":C["orange"]},width=.60,showfliers=False,ax=ax)
sns.stripplot(data=long,x="module",y="score",hue="response_group",dodge=True,color=C["dark"],size=1.6,jitter=.15,alpha=.35,legend=False,ax=ax)
ax.set_xlabel(""); ax.set_ylabel("Module score"); ax.legend(frameon=False,title="",fontsize=6.5,loc="lower left"); panel(ax,"B","Endothelial-high / hypoxia-low responders")
ax.text(.02,.98,f"Endothelial Δ = {gse.loc['Endothelial','Response_minus_NR']:.3f}; BH P = {gse.loc['Endothelial','group_padj_BH']:.1e}\nHypoxia Δ = {gse.loc['Hypoxia_predefined','Response_minus_NR']:.3f}; BH P = {gse.loc['Hypoxia_predefined','group_padj_BH']:.1e}",transform=ax.transAxes,fontsize=6.5,va="top",bbox={"facecolor":"white","edgecolor":"none","alpha":.8,"pad":1})
ax=fig.add_subplot(gs[1,0]); ishak=pd.read_csv(TAB/"TableS14_TCGA_Ishak_patient_data.csv"); jitter=np.random.default_rng(42).normal(0,.06,len(ishak)); ax.scatter(ishak.Ishak_numeric+jitter,ishak.COL18A1,s=18,color=C["blue"],alpha=.55,linewidth=0)
ax.set_xlabel("Host liver Ishak fibrosis score"); ax.set_ylabel("Tumor COL18A1 log2(RSEM+1)"); ax.set_title("Prespecified negative control",loc="left",fontsize=8,color=C["red"]); panel(ax,"C","No association with host fibrosis burden")
ax.text(.03,.97,"ρ = 0.010; P = 0.883; n = 212",transform=ax.transAxes,va="top",fontsize=7)
ax=fig.add_subplot(gs[1,1]); os=pd.read_csv(TAB/"TableS16_TCGA_OS_data.csv"); cox=pd.read_csv(TAB/"Table11_TCGA_overall_survival_Cox.csv")
def km(d):
    d=d.sort_values("OS_time_days"); times=np.r_[0,d.OS_time_days.unique()]; surv=[1.0]; current=1.0
    for t in times[1:]:
        at=(d.OS_time_days>=t).sum(); ev=((d.OS_time_days==t)&(d.OS_event==1)).sum(); current*=1-ev/at if at else 1; surv.append(current)
    return times,np.array(surv)
for group,col in [("High",C["orange"]),("Low",C["blue"])]:
    times,s=km(os[os.COL18A1_group.eq(group)]); ax.step(times,s,where="post",color=col,lw=1.5,label=f"{group} (n={sum(os.COL18A1_group.eq(group))})")
ax.set(xlabel="Overall survival time, days",ylabel="Overall survival probability",ylim=(0,1.02)); ax.legend(frameon=False,loc="lower left"); panel(ax,"D","Exploratory overall-survival association")
r=cox[cox.model.eq("Adjusted_available_clinical")&cox.term.eq("COL18A1_z")].iloc[0]; ax.text(.98,.96,f"Adjusted HR = {r.HR:.3f} (95% CI {r.HR_CI_low:.3f}–{r.HR_CI_high:.3f})\nP = {r.pvalue:.3f}; TCGA is not a TACE cohort",transform=ax.transAxes,fontsize=6.6,ha="right",va="top",bbox={"facecolor":"white","edgecolor":"none","alpha":.8,"pad":1})
save(fig,FIG/"Fig5_Microenvironment_Ishak_survival")
print("Figures 1, 2, 3 and 5 exported")
