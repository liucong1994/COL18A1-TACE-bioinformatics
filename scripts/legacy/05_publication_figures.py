#!/usr/bin/env python3
"""期刊风格主图：统一字体、色盲友好配色、个体点、95%CI、PDF/SVG/TIFF输出。"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import TwoSlopeNorm
import seaborn as sns
from sklearn.metrics import roc_curve, auc
from sklearn.decomposition import PCA

BASE = Path(__file__).resolve().parents[1]
TAB = BASE / "results" / "tables"
FULL = BASE / "results" / "full_tables"
PROC = BASE / "data" / "processed"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

C = {"blue": "#0072B2", "orange": "#D55E00", "green": "#009E73", "purple": "#CC79A7",
     "yellow": "#F0E442", "sky": "#56B4E9", "black": "#222222", "gray": "#8A8D91", "light": "#D9DDE1"}
GROUP_C = {"Normal": "#4C78A8", "Chronic_hepatitis": "#72B7B2", "Cirrhosis": "#E45756",
           "Response": "#0072B2", "Nonresponse": "#D55E00", "HCC": "#0072B2", "iCCA": "#D55E00"}

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": .7,
    "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
sns.set_style("ticks", {"axes.edgecolor": "#333333", "axes.grid": False})


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.svg", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=400, bbox_inches="tight")
    fig.savefig(FIG / f"{name}.tiff", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def panel(ax, letter, title=None):
    ax.text(-0.16, 1.06, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top")
    if title: ax.set_title(title, loc="left", pad=8, fontweight="bold")


def clean(ax):
    sns.despine(ax=ax)
    ax.tick_params(direction="out")


def fmt_p(p):
    if pd.isna(p): return "P = NA"
    return "P < 0.001" if p < .001 else f"P = {p:.3f}"


def boxpoints(ax, df, value, group, order, colors, pval=None, p_label=""):
    rng = np.random.default_rng(123)
    for i, g in enumerate(order):
        v = df.loc[df[group].eq(g), value].dropna().values
        x = np.full(len(v), i) + rng.uniform(-.16, .16, len(v))
        ax.scatter(x, v, s=13, color=colors[g], alpha=.72, edgecolor="white", linewidth=.25, zorder=3)
    bp = ax.boxplot([df.loc[df[group].eq(g), value].dropna() for g in order], positions=range(len(order)),
                    widths=.52, patch_artist=True, showfliers=False, medianprops={"color":"#222222","lw":1.1},
                    whiskerprops={"color":"#555555","lw":.8}, capprops={"color":"#555555","lw":.8})
    for patch, g in zip(bp["boxes"], order):
        patch.set_facecolor(colors[g]); patch.set_alpha(.18); patch.set_edgecolor(colors[g]); patch.set_linewidth(1)
    labels = [f"{g.replace('_',' ')}\n(n={df[group].eq(g).sum()})" for g in order]
    ax.set_xticks(range(len(order)), labels)
    ax.set_xlim(-.55, len(order)-.45)
    if pval is not None:
        ax.text(.98, .98, p_label + fmt_p(pval), transform=ax.transAxes, ha="right", va="top", fontsize=7)
    clean(ax)


def forest(ax, d, effect, lo, hi, pcol, title=""):
    d = d.copy().sort_values(effect)
    y = np.arange(len(d))
    colors = [C["orange"] if e > 0 else C["blue"] for e in d[effect]]
    for i, (_, r) in enumerate(d.iterrows()):
        ax.plot([r[lo], r[hi]], [i, i], color="#6E7378", lw=.75, zorder=1)
        ax.scatter(r[effect], i, s=25 if r[pcol] < .05 else 19,
                   color=C["orange"] if r[effect] > 0 else C["blue"], alpha=1 if r[pcol]<.05 else .55,
                   edgecolor="white", linewidth=.4, zorder=2)
    ax.axvline(0, color="#333333", lw=.7, ls="--")
    ax.set_yticks(y, d.gene)
    ax.set_ylim(-.8, len(d)-.2)
    ax.set_xlabel(title)
    clean(ax)


def fig1_flow():
    q = json.loads((BASE / "results" / "qc_summary.json").read_text(encoding="utf-8"))
    sq = json.loads((BASE / "results" / "scrna_qc.json").read_text(encoding="utf-8"))
    tcga_file = BASE / "results" / "tcga_qc.json"
    tq = json.loads(tcga_file.read_text(encoding="utf-8")) if tcga_file.exists() else {"n_primary_tumor": None, "n_normal": None}
    fig, ax = plt.subplots(figsize=(7.2, 6.0)); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    def box(x,y,w,h,text,color):
        p = FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.12,rounding_size=.08",facecolor=color,edgecolor="#4C5257",lw=.8)
        ax.add_patch(p); ax.text(x+w/2,y+h/2,text,ha="center",va="center",fontsize=8,linespacing=1.45)
    def arrow(x1,y1,x2,y2): ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=10,lw=.8,color="#596068"))
    ax.text(.2,9.7,"A",fontsize=11,fontweight="bold")
    box(2.0,8.5,6.0,.8,"Prespecified collagen-family analysis\nOutcome-independent probe selection; BH correction","#F3F5F7")
    box(.3,6.4,2.8,1.1,f"GSE89377\nLiver disease stages\nN={q[0]['n_samples']}","#E8F1F8")
    box(3.6,6.4,2.8,1.1,f"GSE104580\nPre-TACE HCC\nN={q[1]['n_samples']}","#E8F1F8")
    box(6.9,6.4,2.8,1.1,"Cross-cohort integration\nEffect direction + QC + biology","#E8F1F8")
    arrow(5,8.5,1.7,7.55); arrow(5,8.5,5,7.55); arrow(6.4,6.95,6.85,6.95)
    box(.6,4.2,2.8,1.15,"Collagen remodeling\nCH / cirrhosis vs normal\nOrdered stage trend","#F7F2EA")
    box(3.6,4.2,2.8,1.15,"TACE response association\nNR−R effect + 95%CI\nAUC: response positive","#F7F2EA")
    box(6.8,4.2,2.8,1.15,"Priority candidates\nCOL18A1, COL4A5\nSensitivity analyses","#F7F2EA")
    arrow(1.7,6.4,2,5.4); arrow(5,6.4,5,5.4); arrow(8.3,6.4,8.2,5.4)
    box(.4,1.8,2.8,1.2,f"GSE125449 Set 2\n{sq['annotated_cells_used']:,} annotated cells\n{sq['HCC_patients']} HCC + {sq['iCCA_patients']} iCCA patients","#EAF5F0")
    box(3.6,1.8,2.8,1.2,"Vascular / stromal modules\nCorrelation + group differences\nComposition-adjusted models","#EAF5F0")
    tcga_text = (f"TCGA-LIHC support\n{tq['n_primary_tumor']} tumors / {tq['n_normal']} normals\nNot a TACE validation cohort" if tq["n_primary_tumor"] is not None else "TCGA-LIHC support\nPending accessible source data\nNot used in current inference")
    box(6.8,1.8,2.8,1.2,tcga_text,"#EAF5F0")
    arrow(2,4.2,1.8,3.05); arrow(5,4.2,5,3.05); arrow(8.2,4.2,8.2,3.05)
    box(2.2,.25,5.6,.75,"Independent pre-TACE tissue qRT-PCR / IHC validation\nRequired separately; not replaced by public-data analyses","#FDEDEC")
    arrow(5,1.8,5,1.05)
    save(fig,"Fig1_Study_design")


def fig2_fibrosis():
    d = pd.read_csv(TAB / "Table2_GSE89377_collagen.csv")
    expr = pd.read_pickle(PROC / "GSE89377_gene_expression.pkl")
    meta = pd.read_pickle(PROC / "GSE89377_metadata.pkl").set_index("sample")
    d = d[d.status.eq("tested")].copy()
    show = d[d.expression_qc_pass].copy()
    top = show.assign(a=show.Cirrhosis_vs_Normal_log2FC.abs()).sort_values("a",ascending=False).head(14)
    fig = plt.figure(figsize=(7.4,8.3)); gs = fig.add_gridspec(2,2,height_ratios=[1.25,1],hspace=.48,wspace=.55)
    ax = fig.add_subplot(gs[0,0]); forest(ax,top,"Cirrhosis_vs_Normal_log2FC","CS_log2FC_CI_low","CS_log2FC_CI_high","CS_padj_collagen","Cirrhosis − normal (log2 fold change)"); panel(ax,"A","Collagen effect sizes")
    heat = show.set_index("gene").loc[top.gene,["CH_vs_Normal_log2FC","Cirrhosis_vs_Normal_log2FC","stage_trend_rho"]]
    heat.columns = ["CH−N\nlog2FC","CS−N\nlog2FC","Stage\nSpearman ρ"]
    ax = fig.add_subplot(gs[0,1]); sns.heatmap(heat,cmap="vlag",center=0,vmin=-1,vmax=1,linewidths=.5,linecolor="white",cbar_kws={"label":"Effect / correlation","shrink":.65},ax=ax)
    ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(axis="x",rotation=0); panel(ax,"B","Direction across disease stages")
    order=["Normal","Chronic_hepatitis","Cirrhosis"]
    for letter,g,slot in [("C","COL18A1",gs[1,0]),("D","COL4A5",gs[1,1])]:
        ax=fig.add_subplot(slot); long=expr.loc[g].rename("expression").to_frame().join(meta[["group"]])
        r=d[d.gene.eq(g)].iloc[0]
        boxpoints(ax,long,"expression","group",order,GROUP_C,r.trend_padj_collagen,"Trend BH ")
        ax.set_ylabel("log2 normalized expression"); ax.set_xlabel(""); panel(ax,letter,g)
    save(fig,"Fig2_GSE89377_collagen_remodeling")


def fig3_tace():
    d=pd.read_csv(TAB/"Table3_GSE104580_collagen.csv"); X=pd.read_pickle(PROC/"GSE104580_gene_expression.pkl")
    meta=pd.read_pickle(PROC/"GSE104580_metadata.pkl").set_index("sample")
    show=d[d.expression_qc_pass].copy(); top=show.assign(a=show.NR_vs_Response_log2FC.abs()).sort_values("a",ascending=False).head(14)
    fig=plt.figure(figsize=(7.5,8.4)); gs=fig.add_gridspec(3,2,height_ratios=[1.3,1,1],hspace=.5,wspace=.5)
    ax=fig.add_subplot(gs[0,:]); forest(ax,top,"NR_vs_Response_log2FC","log2FC_CI_low","log2FC_CI_high","padj_collagen","Nonresponse − response (log2 fold change)"); panel(ax,"A","TACE-associated collagen genes")
    for letter,g,slot in [("B","COL18A1",gs[1,0]),("C","COL4A5",gs[1,1])]:
        ax=fig.add_subplot(slot); long=X.loc[g].rename("expression").to_frame().join(meta[["group"]]); r=d[d.gene.eq(g)].iloc[0]
        boxpoints(ax,long,"expression","group",["Response","Nonresponse"],GROUP_C,r.padj_collagen,"Collagen BH ")
        if g == "COL4A5": ax.text(.98,.895,f"Genome-wide BH {fmt_p(r.padj_genomewide)}",transform=ax.transAxes,ha="right",va="top",fontsize=7)
        ax.set_ylabel("log2 normalized expression"); ax.set_xlabel(""); panel(ax,letter,g)
    y=meta.group.eq("Response").astype(int).values
    for letter,g,slot in [("D","COL18A1",gs[2,0]),("E","COL4A5",gs[2,1])]:
        ax=fig.add_subplot(slot); fpr,tpr,_=roc_curve(y,X.loc[g].values); a=auc(fpr,tpr); r=d[d.gene.eq(g)].iloc[0]
        ax.plot(fpr,tpr,color=C["blue"],lw=1.4,label=f"AUC = {a:.3f}\n95%CI {r.AUC_CI_low:.3f}–{r.AUC_CI_high:.3f}")
        ax.plot([0,1],[0,1],ls="--",lw=.7,color="#777777"); ax.set(xlim=(0,1),ylim=(0,1),xlabel="1 − specificity",ylabel="Sensitivity")
        ax.legend(loc="lower right",frameon=False); ax.set_aspect("equal",adjustable="box"); clean(ax)
        ax.text(-.23,1.06,letter,transform=ax.transAxes,fontsize=11,fontweight="bold",va="top"); ax.set_title(f"{g}: response-positive ROC",loc="left",pad=8,fontweight="bold")
    save(fig,"Fig3_GSE104580_TACE_collagen")


def fig4_integration():
    a=pd.read_csv(TAB/"Table2_GSE89377_collagen.csv"); b=pd.read_csv(TAB/"Table3_GSE104580_collagen.csv")
    d=a.merge(b,on="gene",suffixes=("_liver","_TACE")); d=d[d.expression_qc_pass_liver & d.expression_qc_pass_TACE]
    mod=pd.read_csv(TAB/"Table5_GSE104580_microenvironment_modules.csv")
    adj=pd.read_csv(TAB/"Table6_GSE104580_composition_adjusted_models.csv")
    cv=pd.read_csv(TAB/"TableS11_nested_CV_repeats.csv")
    fig=plt.figure(figsize=(7.5,7.8)); gs=fig.add_gridspec(2,2,hspace=.45,wspace=.5)
    ax=fig.add_subplot(gs[0,0]); colors=[C["orange"] if x*y>0 else C["gray"] for x,y in zip(d.Cirrhosis_vs_Normal_log2FC,d.NR_vs_Response_log2FC)]
    ax.scatter(d.Cirrhosis_vs_Normal_log2FC,d.NR_vs_Response_log2FC,s=28,c=colors,alpha=.75,edgecolor="white",linewidth=.35)
    for g in ["COL18A1","COL4A5","COL1A1","COL8A2","COL15A1"]:
        if g in set(d.gene):
            r=d[d.gene.eq(g)].iloc[0]; ax.annotate(g,(r.Cirrhosis_vs_Normal_log2FC,r.NR_vs_Response_log2FC),xytext=(4,4),textcoords="offset points",fontsize=7,fontweight="bold" if g in ["COL18A1","COL4A5"] else "normal")
    ax.axhline(0,color="#777777",lw=.6,ls="--"); ax.axvline(0,color="#777777",lw=.6,ls="--")
    ax.set_xlabel("Cirrhosis − normal (log2FC)"); ax.set_ylabel("TACE NR − R (log2FC)"); clean(ax); panel(ax,"A","Cross-cohort effect integration")
    ax=fig.add_subplot(gs[0,1]); m=mod.sort_values("COL18A1_spearman_rho"); ax.barh(m.module,m.COL18A1_spearman_rho,color=[C["orange"] if v>0 else C["blue"] for v in m.COL18A1_spearman_rho],height=.62)
    ax.axvline(0,color="#555555",lw=.7); ax.set_xlabel("COL18A1 Spearman ρ"); ax.set_ylabel(""); clean(ax); panel(ax,"B","Microenvironment modules")
    ax=fig.add_subplot(gs[1,0]); q=adj[adj.term.eq("COL18A1")].copy(); ypos=np.arange(len(q))
    for i,(_,r) in enumerate(q.iterrows()): ax.plot([r.OR_CI_low,r.OR_CI_high],[i,i],color="#666666",lw=.8); ax.scatter(r.OR_per_SD,i,s=30,color=C["blue"])
    ax.axvline(1,color="#555555",lw=.7,ls="--"); ax.set_yticks(ypos,["M1","M3","M4"][:len(q)]); ax.set_xscale("log"); ax.set_xlabel("Response OR per 1 SD COL18A1 (95%CI)"); clean(ax); panel(ax,"C","Adjustment for cell-composition modules")
    ax=fig.add_subplot(gs[1,1]); order=["M1","M2","M3","M4_extended_collagen"]; labels=["M1","M2","M3","M4"]
    sns.boxplot(data=cv,x="model",y="nested_CV_OOF_AUC",order=order,color="#DDEBF3",showfliers=False,width=.55,ax=ax)
    sns.stripplot(data=cv,x="model",y="nested_CV_OOF_AUC",order=order,color=C["blue"],size=2.5,jitter=.18,alpha=.6,ax=ax)
    ax.set_xticks(range(4),labels); ax.set_xlabel("Fixed candidate model"); ax.set_ylabel("Nested CV out-of-fold AUC"); ax.set_ylim(.45,1); clean(ax); panel(ax,"D","Repeated nested cross-validation")
    save(fig,"Fig4_Integrated_candidate_and_microenvironment")


def fig5_scrna():
    s=pd.read_csv(TAB/"Table4_GSE125449_celltype_summary.csv"); p=pd.read_csv(TAB/"TableS6_GSE125449_patient_level.csv")
    types=["Malignant cell","HPC-like","T cell","B cell","TAM","CAF","TEC"]
    genes=["COL18A1","COL4A5","COL1A1","VWF","PECAM1","KDR","LUM","FAP","ACTA2"]
    fig=plt.figure(figsize=(7.6,7.6)); gs=fig.add_gridspec(2,2,height_ratios=[1.35,1],hspace=.42,wspace=.42)
    for letter,scope,slot in [("A","All",gs[0,0]),("B","HCC",gs[0,1])]:
        ax=fig.add_subplot(slot); q=s[(s.scope.eq(scope)) & s.gene.isin(genes)]
        for yi,g in enumerate(genes):
            for xi,t in enumerate(types):
                r=q[(q.gene.eq(g)) & q.cell_type.eq(t)]
                if len(r): ax.scatter(xi,yi,s=8+r.pct_expressing.iloc[0]*2.1,c=r.mean_log2CPM1.iloc[0],cmap="viridis",vmin=0,vmax=3,edgecolor="#666666",linewidth=.2)
        ax.set_xticks(range(len(types)),[t.replace(" cell","") for t in types],rotation=35,ha="right"); ax.set_yticks(range(len(genes)),genes); ax.set_ylim(-.7,len(genes)-.3); clean(ax); panel(ax,letter,f"{scope}: mean expression and detection")
    ax=fig.add_subplot(gs[1,0]); q=p[p.cell_type.isin(["Malignant cell","CAF","TEC"])]
    sns.stripplot(data=q,x="cell_type",y="COL18A1_mean_log2CPM1",hue="disease",palette=GROUP_C,jitter=.16,size=6,alpha=.85,ax=ax)
    ax.set_xlabel(""); ax.set_ylabel("Patient-level mean COL18A1\nlog2(CPM+1)"); ax.legend(frameon=False,title=""); clean(ax); panel(ax,"C","Patient-level localization")
    ax=fig.add_subplot(gs[1,1]); q=s[(s.scope.eq("HCC")) & s.gene.eq("COL18A1")].set_index("cell_type").loc[types].reset_index()
    ax.barh(q.cell_type,q.pct_expressing,color=[C["green"] if t in ["CAF","TEC"] else C["blue"] for t in q.cell_type],height=.62)
    ax.set_xlabel("COL18A1+ cells in HCC (%)"); ax.set_ylabel(""); clean(ax); panel(ax,"D","HCC-only detection fraction")
    # Shared color guide.
    sm=plt.cm.ScalarMappable(cmap="viridis",norm=plt.Normalize(0,3)); cb=fig.colorbar(sm,ax=fig.axes[:2],shrink=.55,pad=.02); cb.set_label("Mean log2(CPM+1)")
    fig.text(.985,.972,"Dot area = percentage of expressing cells",ha="right",va="top",fontsize=7,color="#4C5257")
    save(fig,"Fig5_GSE125449_single_cell_source")


def figS1_qc():
    fig,axs=plt.subplots(2,2,figsize=(7.4,6.2)); fig.subplots_adjust(hspace=.45,wspace=.4)
    for row,name in enumerate(["GSE89377","GSE104580"]):
        X=pd.read_pickle(PROC/f"{name}_gene_expression.pkl"); meta=pd.read_pickle(PROC/f"{name}_metadata.pkl").set_index("sample").loc[X.columns]
        ax=axs[row,0]
        for s in X.columns: sns.kdeplot(X[s].dropna(),ax=ax,color="#6C8EBF",alpha=.08,lw=.4)
        ax.set_xlabel("log2 normalized expression"); ax.set_ylabel("Density"); clean(ax); panel(ax,"AB"[row],f"{name}: sample distributions")
        ax=axs[row,1]; V=X.T.fillna(X.mean(axis=1)).values; pcs=PCA(n_components=2,random_state=1).fit_transform(V)
        groups=meta.group.unique()
        for g in groups:
            idx=meta.group.eq(g).values; ax.scatter(pcs[idx,0],pcs[idx,1],s=18,alpha=.75,label=g.replace("_"," "),edgecolor="white",linewidth=.25)
        ax.set_xlabel("PC1"); ax.set_ylabel("PC2"); ax.legend(frameon=False,fontsize=6); clean(ax); panel(ax,"CD"[row],f"{name}: sample-level PCA")
    save(fig,"FigS1_sample_quality_control")


def figS2_probe_sensitivity():
    a=pd.read_csv(TAB/"TableS4_GSE89377_probe_sensitivity.csv"); b=pd.read_csv(TAB/"TableS5_GSE104580_probe_sensitivity.csv")
    fig,axs=plt.subplots(1,2,figsize=(7.4,3.25)); fig.subplots_adjust(wspace=.48)
    genes=["COL18A1","COL4A5"]
    for col,(d,effect,name) in enumerate([(a,"CS_vs_N_log2FC","GSE89377"),(b,"NR_vs_R_log2FC","GSE104580")]):
        ax=axs[col]
        for yi,g in enumerate(genes):
            q=d[d.gene.eq(g)].sort_values("mean_expression",ascending=False).reset_index(drop=True)
            if not len(q): continue
            offsets=np.linspace(.11,-.11,len(q))
            ax.plot(q[effect],np.full(len(q),yi)+offsets,color="#AAB1B7",lw=.8,zorder=1)
            for j,r in q.iterrows():
                yy=yi+offsets[j]
                ax.scatter(r[effect],yy,s=42,color=C["blue"] if j==0 else C["sky"],edgecolor="white",linewidth=.5,zorder=2)
                ax.annotate(r.probe,(r[effect],yy),xytext=(4,3),textcoords="offset points",fontsize=6,color="#4C5257")
        ax.axvline(0,color="#555555",lw=.7,ls="--"); ax.set_yticks([0,1],genes); ax.set_ylim(1.45,-.45)
        ax.set_xlabel("log2 fold change"); clean(ax); panel(ax,"AB"[col],f"{name}: all available probes")
    save(fig,"FigS2_probe_sensitivity")


def main():
    fig1_flow(); fig2_fibrosis(); fig3_tace(); fig4_integration(); fig5_scrna(); figS1_qc(); figS2_probe_sensitivity()
    print("Publication figures saved to",FIG,flush=True)

if __name__=="__main__": main()
