#!/usr/bin/env python3
"""Three JHC main figures; separate RGB upload files, no pasted figures in Word."""
from pathlib import Path
import sys,json,shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import seaborn as sns
from sklearn.metrics import roc_curve
from PIL import Image
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE/"scripts"))
from plot_style import C,panel,save
M=json.loads((BASE/"results"/"manuscript_metrics.json").read_text())
OUT=BASE/"JHC_final"/"figures";OUT.mkdir(parents=True,exist_ok=True)
SIG=json.loads((BASE/"results"/"JHC_final"/"published_signature_reevaluation"/"Published_signature_reevaluation_summary.json").read_text())["signatures"]

# Figure 1: association, attenuation, internal increment and published gene sets.
fig,axs=plt.subplots(2,3,figsize=(8.3,6.4));fig.subplots_adjust(hspace=.55,wspace=.48)
X=pd.read_pickle(BASE.parent/"生信分析_论文级成果包"/"data"/"processed"/"GSE104580_gene_expression.pkl").T
meta=pd.read_pickle(BASE.parent/"生信分析_论文级成果包"/"data"/"processed"/"GSE104580_metadata.pkl").set_index("sample").loc[X.index]
d=pd.DataFrame({"Response":meta.group.map({"Response":"Responder","Nonresponse":"Nonresponder"}),"COL18A1":X.COL18A1})
ax=axs[0,0];sns.violinplot(data=d,x="Response",y="COL18A1",hue="Response",palette=[C["blue"],C["orange"]],inner=None,cut=0,linewidth=0,alpha=.45,legend=False,ax=ax)
rng=np.random.default_rng(11)
for i,g in enumerate(["Responder","Nonresponder"]):
    v=d.loc[d.Response.eq(g),"COL18A1"].to_numpy();ax.scatter(rng.normal(i,.045,len(v)),v,s=8,color=C["blue"] if i==0 else C["orange"],alpha=.45,linewidth=0)
ax.set_xlabel("");ax.set_ylabel("COL18A1 expression (log2-like)");panel(ax,"A","COL18A1 and TACE response")
ax.text(.03,.97,f"log2FC = {M['tace']['col18_fc']:.3f}\nModerated BH P = {M['tace']['col18_q_sci']}",transform=ax.transAxes,va="top",fontsize=6.8)
ax=axs[0,1];models=[("M1",M['tace']['or_m1'],M['tace']['or_m1_low'],M['tace']['or_m1_high']),("M3: + endothelial",M['tace']['or_m3'],M['tace']['or_m3_low'],M['tace']['or_m3_high']),("M4: + endothelial + CAF",M['tace']['or_m4'],M['tace']['or_m4_low'],M['tace']['or_m4_high'])]
for i,(lab,est,lo,hi) in enumerate(models):ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=5,color=C["blue"] if i<2 else C["orange"],capsize=3,lw=1.3)
ax.axvline(1,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(3),[m[0] for m in models]);ax.invert_yaxis();ax.set_xlabel("Response odds ratio per SD of COL18A1");ax.set_xlim(.7,3.55);panel(ax,"B","Context-adjusted response association")
ax=axs[0,2];p=pd.read_csv(BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_nestedCV_predictions.csv");p=p[p.repeat.eq(1)];y=p.response.to_numpy();EP=M['v3']['tace_evaluation']['primary_repeat_results']
for key,label,col in [("baseline_probability","Molecular context",C["blue"]),("full_probability","+ COL18A1",C["orange"])]:
    fpr,tpr,_=roc_curve(y,p[key]);auc=EP['baseline_AUC'] if key.startswith("baseline") else EP['full_AUC'];ax.plot(fpr,tpr,lw=1.4,color=col,label=f"{label}: {auc:.3f}")
ax.plot([0,1],[0,1],ls="--",lw=.8,color=C["grey"]);ax.set(xlabel="1 − specificity",ylabel="Sensitivity",xlim=(0,1),ylim=(0,1.01));ax.legend(frameon=False,fontsize=6.4,loc="lower right");panel(ax,"C","Incremental discrimination")
ax.text(.03,.95,f"ΔAUC = {EP['delta_AUC']:.4f}\nDeLong P = {EP['DeLong_p']:.3f}",transform=ax.transAxes,va="top",fontsize=6.8)
ax=axs[1,0];inc=M['increment'];metrics=[("ΔAUC",inc['delta_auc'],inc['delta_auc_low'],inc['delta_auc_high']),("Continuous NRI",inc['nri'],inc['nri_low'],inc['nri_high']),("IDI",inc['idi'],inc['idi_low'],inc['idi_high'])]
for i,(lab,est,lo,hi) in enumerate(metrics):ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=5,color=C["purple"],capsize=3,lw=1.2)
ax.axvline(0,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(3),[m[0] for m in metrics]);ax.invert_yaxis();ax.set_xlabel("Estimate and patient-bootstrap 95% interval");panel(ax,"D","Incremental metrics")
ax=axs[1,1];names=["ANN4","SVM10","TFS5"];labels=["ANN 4 genes","SVM 10 genes","TFS 5 genes"]
for i,name in enumerate(names):
    q=SIG[name];est=q['gene_set_mean_OOF_AUC'];lo=q['gene_set_repeat_2_5'];hi=q['gene_set_repeat_97_5'];ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="o",ms=5,color=[C["blue"],C["teal"],C["orange"]][i],capsize=3,lw=1.2)
ax.set_yticks(range(3),labels);ax.invert_yaxis();ax.set_xlabel("Mean out-of-fold AUC (repeat range)");ax.set_xlim(.55,1);panel(ax,"E","Published gene-set discrimination")
ax=axs[1,2]
for i,name in enumerate(names):
    q=SIG[name];est=q['mean_delta_AUC_over_context'];lo=q['repeat1_bootstrap_2_5'];hi=q['repeat1_bootstrap_97_5'];ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=5,color=[C["blue"],C["teal"],C["orange"]][i],capsize=3,lw=1.2)
ax.axvline(0,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(3),labels);ax.invert_yaxis();ax.set_xlabel("ΔAUC over endothelial–CAF context");panel(ax,"F","Increment over molecular context")
fig.text(.01,.005,"Fixed published gene lists were evaluated by common nested logistic CV; this does not reproduce the original algorithms or remove original feature-selection optimism.",fontsize=6.5,color=C["red"])
save(fig,OUT/"Figure 1")

# Figure 2: existing publication-quality single-cell figure, renamed for JHC.
for ext in ["png","pdf","svg","tiff"]:shutil.copyfile(BASE/"figures"/f"Fig4_Single_cell_localization_communication.{ext}",OUT/f"Figure 2.{ext}")

# Figure 3: IHC, DIA-MS and CPTAC as a main protein-level display.
P=BASE/"results"/"protein_validation";CP=M['v3']['cptac_protein'];w=pd.read_csv(P/"HPA_ProteinTalks_HCC_paired_wide.csv");cpt=pd.read_csv(BASE/"results"/"v3"/"cptac_protein"/"CPTAC_COL18A1_nRPX_sample_level.csv")
fig=plt.figure(figsize=(8.3,6.6));gs=fig.add_gridspec(2,3,hspace=.52,wspace=.48)
ax=fig.add_subplot(gs[0,0]);ax.bar(["High","Medium"],[M['protein']['ihc_high'],M['protein']['ihc_medium']],color=[C["blue"],C["teal"]],width=.55);ax.set_ylabel("HCC patients");ax.set_ylim(0,6.5);panel(ax,"A","HPA IHC classifications")
for i,h in enumerate([3,5]):ax.text(i,h+.18,str(h),ha="center",fontsize=7)
for pos,file,letter,title in [(gs[0,1],"HCC_3477_high.jpg","B","HCC: high staining"),(gs[0,2],"HCC_3196_medium.jpg","C","HCC: medium staining")]:
    ax=fig.add_subplot(pos);ax.imshow(mpimg.imread(BASE/"data"/"protein_images"/file));ax.set_xticks([]);ax.set_yticks([]);panel(ax,letter,title)
ax=fig.add_subplot(gs[1,0]);
for _,r in w.iterrows():ax.plot([0,1],[r['Non-tumor'],r['Tumor']],color=C["grey"],alpha=.30,lw=.5)
ax.scatter(np.zeros(len(w)),w['Non-tumor'],s=8,color=C["blue"],alpha=.55);ax.scatter(np.ones(len(w)),w['Tumor'],s=8,color=C["orange"],alpha=.55);ax.set_xticks([0,1],["Adjacent","Tumor"]);ax.set_ylabel("COL18A1 log2 protein intensity");panel(ax,"D","DIA-MS: 38 pairs")
ax.text(.03,.03,f"Median paired Δ = {M['protein']['ms_median_diff']:.3f}\nWilcoxon P = {M['protein']['ms_p']:.3f}",transform=ax.transAxes,fontsize=6.5,va="bottom",bbox={"facecolor":"white","edgecolor":"none","alpha":.85,"pad":1})
ax=fig.add_subplot(gs[1,1]);order=["Adjacent non-tumor","Tumor"]
sns.violinplot(data=cpt,x="tissue",y="nRPX_log2_ratio",hue="tissue",order=order,hue_order=order,palette=[C["sky"],C["gold"]],inner=None,linewidth=0,cut=0,alpha=.55,legend=False,ax=ax)
for i,g in enumerate(order):
    v=cpt.loc[cpt.tissue.eq(g),"nRPX_log2_ratio"].to_numpy();ax.scatter(rng.normal(i,.05,len(v)),v,s=4,color=C["blue"] if i==0 else C["orange"],alpha=.20,linewidth=0);ax.scatter(i,np.median(v),marker="D",s=30,color=C["dark"],zorder=4)
ax.set_xlabel("");ax.set_ylabel("COL18A1 nRPX (log2 ratio)");panel(ax,"E","CPTAC protein abundance")
ax.text(.03,.97,f"Unpaired P = {CP['unpaired_ranksum_sensitivity_p']:.2e}",transform=ax.transAxes,va="top",fontsize=6.7)
ax=fig.add_subplot(gs[1,2]);effects=[("DIA-MS (38 pairs)",M['protein']['ms_median_diff'],M['protein']['ms_ci_low'],M['protein']['ms_ci_high']),("CPTAC (160 case pairs)",CP['paired_median_difference'],CP['median_bootstrap_CI95_low'],CP['median_bootstrap_CI95_high'])]
for i,(lab,est,lo,hi) in enumerate(effects):ax.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="D",ms=6,color=C["orange"] if i==0 else C["teal"],capsize=4,lw=1.3)
ax.axvline(0,ls="--",lw=.8,color=C["dark"]);ax.set_yticks(range(2),[x[0] for x in effects]);ax.invert_yaxis();ax.set_xlabel("Median tumor − adjacent protein difference");panel(ax,"F","Cross-resource protein direction")
fig.text(.01,.005,"IHC image credit: Human Protein Atlas v26, COL18A1/HPA030933, patients 3477 and 3196 (CC BY 4.0). Neither protein resource has TACE-response labels.",fontsize=6.4,color=C["red"])
save(fig,OUT/"Figure 3")

# Flatten to RGB for journal upload; retain vector sources separately but upload TIFF/PNG.
for n in [1,2,3]:
    for ext in ["png","tiff"]:
        p=OUT/f"Figure {n}.{ext}";im=Image.open(p)
        if im.mode!="RGB":
            bg=Image.new("RGB",im.size,"white")
            if "A" in im.getbands():bg.paste(im,mask=im.getchannel("A"))
            else:bg.paste(im)
            im=bg
        im.save(p,dpi=(600,600) if ext=="tiff" else (400,400),compression="tiff_lzw" if ext=="tiff" else None)
print("JHC main figures 1–3 created")
