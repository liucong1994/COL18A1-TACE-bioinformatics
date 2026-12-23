#!/usr/bin/env python3
"""TCGA扩展：血管评分、MCP标志物ssGSEA、COL18A1高低组Hallmark GSEA。"""
from pathlib import Path
import sys,json,time
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE=Path(__file__).resolve().parents[1]; OLD=BASE.parent/"生信分析_论文级成果包"
sys.path.insert(0,str(BASE/".deps")); sys.path.insert(0,str(BASE.parent/"虚拟敲除_COL18A1"/".deps"))
import gseapy
OUT=BASE/"results"/"tcga_extended"; OUT.mkdir(parents=True,exist_ok=True)
RAW=OLD/"data"/"raw"; E=pd.read_csv(RAW/"TCGA.LIHC.sampleMap_HiSeqV2.gz",sep="\t",index_col=0).T
E=E[E.index.str[13:15]=="01"].copy(); E=E[~E.index.duplicated(keep="first")]
COL=pd.to_numeric(E.COL18A1)
def z(s): return (s-s.mean())/s.std(ddof=0)
# 预先定义的三基因血管生成/缺氧评分。
three=pd.concat([z(pd.to_numeric(E[g])) for g in ["ANGPT2","SERPINE1","SPP1"]],axis=1).mean(axis=1)
rho,p=stats.spearmanr(COL,three)
base=pd.DataFrame([{"analysis":"ANGPT2–SERPINE1–SPP1 score","n":len(COL),"rho":rho,"pvalue":p}])

# MCP-counter公开标志物作为ssGSEA基因集；不称其为绝对细胞比例。
markers={
"T cells":"CD28 CD3D CD3G CD5 CD6 CTLA4 FLT3LG ICOS MAL PBX4 SIRPG THEMIS TNFRSF25 TRAT1",
"CD8 T cells":"CD8B",
"Cytotoxic lymphocytes":"CD8A EOMES FGFBP2 GNLY KLRC3 KLRC4 KLRD1",
"B lineage":"BANK1 CD19 CD22 CD79A CR2 FCRL2 IGKC MS4A1 PAX5",
"NK cells":"CD160 KIR2DL1 KIR2DL3 KIR2DL4 KIR3DL1 KIR3DS1 NCR1 PTGDR SH2D1B",
"Monocytic lineage":"ADAP2 CSF1R FPR3 KYNU PLA2G7 RASSF4 TFEC",
"Myeloid dendritic cells":"CD1A CD1B CD1E CLEC10A CLIC2",
"Neutrophils":"CA4 CEACAM3 CXCR1 CXCR2 CYP4F3 FCGR3B HAL KCNJ15 MEGF9 SLC25A37 STEAP4 TLE3 TNFRSF10C VNN3",
"Endothelial cells":"ACVRL1 APLN BCL6B BMP6 BMX CDH5 CLEC14A DIPK2B EDN1 ADGRL4 EMCN ESAM ESM1 FAM124B HECW2 HHIP KDR MMRN1 MMRN2 MYCT1 PALMD PEAR1 PGF PLXNA2 PTPRB ROBO4 SHANK3 SHE TEK TIE1 VEPH1 VWF",
"Fibroblasts":"COL1A1 COL3A1 COL6A1 COL6A2 DCN GREM1 PAMR1 TAGLN"}
markers={k:v.split() for k,v in markers.items()}
# 单个标志物仅作描述，不参与多重检验主分析；CD8 T cells可报告但需谨慎。
def ssgsea_sample(expr,genes):
    order=np.argsort(-expr.to_numpy()); sorted_e=expr.to_numpy()[order]; N=len(order)
    out={}
    for name,gg in genes.items():
        present=sorted(set(gg)&set(expr.index))
        if len(present)<2:
            out[name]=np.nan; continue
        hit_mask=np.isin(expr.index[order],present); weights=np.abs(sorted_e)**.25
        hit=np.cumsum(weights*hit_mask)/np.sum(weights*hit_mask)
        miss=np.cumsum(~hit_mask)/(N-len(present)); curve=hit-miss
        score=curve.sum(); scale=np.max(np.abs(curve)); out[name]=score/scale if scale>0 else 0
    return out
scores=pd.DataFrame([ssgsea_sample(E.loc[i],markers) for i in E.index],index=E.index)
scores.insert(0,"COL18A1",COL); scores["ANGPT2_SERPINE1_SPP1_score"]=three
scores.to_csv(OUT/"TCGA_patient_vascular_immune_scores.csv")
rows=[]
for name in markers:
    d=scores[["COL18A1",name]].dropna()
    if len(d)<10: continue
    r,p=stats.spearmanr(d.COL18A1,d[name]); rows.append({"analysis":f"ssGSEA: {name}","n":len(d),"rho":r,"pvalue":p,"marker_n":len(markers[name])})
res=pd.concat([base,pd.DataFrame(rows)],ignore_index=True); res["padj_BH"]=multipletests(res.pvalue,method="fdr_bh")[1]
res.to_csv(OUT/"TCGA_vascular_immune_correlations.csv",index=False)

# COL18A1中位数分组，仅用于GSEA，不用作生存阈值优化。
group=COL>=COL.median(); high=E.loc[group]; low=E.loc[~group]
t=stats.ttest_ind(high,low,axis=0,equal_var=False,nan_policy="omit").statistic
ranked=pd.DataFrame({"gene":E.columns,"t_stat_high_vs_low":t}).dropna().sort_values("t_stat_high_vs_low",ascending=False)
ranked.to_csv(OUT/"TCGA_COL18A1_high_low_gene_ranking.csv",index=False)
hallmark={}
for line in (BASE/"data"/"gene_sets"/"MSigDB_Hallmark_2020.txt").read_text(encoding="utf-8").splitlines():
    parts=line.rstrip("\t").split("\t")
    if len(parts)>=3: hallmark[parts[0]]=[g.split(",")[0].strip() for g in parts[2:] if g.strip()]
print("GSEA",len(hallmark),"Hallmark sets",len(ranked),"ranked genes",flush=True)
pre=gseapy.prerank(rnk=ranked,gene_sets=hallmark,permutation_num=1000,min_size=10,max_size=500,
                   permutation_type="gene_set",seed=42,threads=1,outdir=None,verbose=False)
g=pre.res2d.copy(); g.to_csv(OUT/"TCGA_COL18A1_Hallmark_GSEA.csv",index=False)
fdr_col=next(c for c in g.columns if c.lower().startswith("fdr"))
qc={"n_primary_tumor":len(E),"three_gene_rho":float(base.loc[0,"rho"]),"three_gene_p":float(base.loc[0,"pvalue"]),"ssgsea_method":"normalized weighted ssGSEA, alpha=0.25; MCP-counter marker sets",
    "gsea_groups":{"high":int(group.sum()),"low":int((~group).sum())},"gsea_ranking":"Welch t statistic, high minus low COL18A1",
    "gsea_permutations":1000,"gsea_permutation_type":"gene_set","gsea_seed":42,"gseapy_version":gseapy.__version__,
    "gsea_columns":g.columns.tolist(),"gsea_fdr_lt_005":int(pd.to_numeric(g[fdr_col],errors="coerce").lt(.05).sum())}
(OUT/"TCGA_extended_qc.json").write_text(json.dumps(qc,indent=2),encoding="utf-8")
print(res.to_string(index=False)); print(g.sort_values("FDR q-val").head(15).to_string(index=False)); print(json.dumps(qc,indent=2),flush=True)
