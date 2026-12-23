#!/usr/bin/env python3
"""GSE14520独立HCC队列：微环境复现和探索性Cox。"""
from pathlib import Path
import csv,gzip,json,re
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.duration.hazard_regression import PHReg

BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"; OUT=BASE/"results"/"gse14520"; OUT.mkdir(parents=True,exist_ok=True)
OLD=BASE.parent/"生信分析_论文级成果包"
MODULES=json.loads((OLD/"results"/"module_definitions.json").read_text(encoding="utf-8"))

def load_series(path):
    rows=[]; samples=[]; titles=[]; chars=[]; in_table=False
    with gzip.open(path,"rt",encoding="utf-8",errors="replace") as f:
        for line in f:
            line=line.rstrip("\n")
            if line.startswith("!Sample_title"): titles=next(csv.reader([line],delimiter="\t",quotechar='"'))[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals=next(csv.reader([line],delimiter="\t",quotechar='"'))[1:]; chars.append(vals)
            elif line.startswith("!series_matrix_table_begin"):
                in_table=True; samples=next(csv.reader([next(f)],delimiter="\t",quotechar='"'))[1:]
            elif line.startswith("!series_matrix_table_end"): in_table=False
            elif in_table and line and not line.startswith("!"):
                vals=next(csv.reader([line],delimiter="\t",quotechar='"'))
                if len(vals)==len(samples)+1: rows.append(vals)
    expr=pd.DataFrame(rows,columns=["probe"]+samples).set_index("probe").apply(pd.to_numeric,errors="coerce")
    keys=[]
    for vals in chars:
        k=vals[0].split(":",1)[0].strip() if vals else "unknown"; keys.append(k)
    meta=pd.DataFrame(index=samples); meta["title"]=titles
    for key,vals in zip(keys,chars):
        vals=[v.split(":",1)[1].strip() if ":" in v else v for v in vals]
        # 同名临床字段保留为列表形式，避免静默覆盖。
        if key in meta: key=key+"_duplicate"
        meta[key]=vals
    return expr,meta

def annotation(path):
    rows=[]; header=None; inside=False
    with gzip.open(path,"rt",encoding="utf-8",errors="replace") as f:
        for line in f:
            line=line.rstrip("\n")
            if line.startswith("!platform_table_begin"):
                inside=True; header=next(f).rstrip("\n").split("\t"); continue
            if line.startswith("!platform_table_end"): break
            if inside and line:
                vals=next(csv.reader([line],delimiter="\t",quotechar='"')); vals += [""]*(len(header)-len(vals)); rows.append(vals[:len(header)])
    a=pd.DataFrame(rows,columns=header).set_index(header[0]); a=a[~a.index.duplicated(keep="first")]
    sym=next((c for c in a.columns if c.lower() in ["symbol","gene symbol","gene_symbol","gene_symbol"]),None)
    if sym: s=a[sym].fillna("").astype(str).str.split(" /// ").str[0].str.strip()
    else:
        assign=next((c for c in a.columns if "gene_assignment" in c.lower() or "gene assignment" in c.lower()),None)
        if assign is None: raise ValueError("No symbol or gene assignment column")
        s=a[assign].fillna("").astype(str).str.extract(r"//\s*([^/]+?)\s*//",expand=False).fillna("").str.strip()
    return s[s.ne("")&s.ne("---")&s.ne("nan")]

expr,meta=load_series(RAW/"GSE14520-GPL3921_series_matrix.txt.gz"); mapping=annotation(RAW/"GPL3921.annot.gz")
expr=expr.loc[expr.index.isin(mapping.index)].copy(); expr["symbol"]=mapping.loc[expr.index].values
expr=expr[expr.symbol.ne("")].copy()
# 用原始补充表中的Affy_GSM与表达矩阵逐例匹配，组织类型不使用标题猜测。
clin=pd.read_csv(RAW/"GSE14520_Extra_Supplement.txt.gz",sep="\t").set_index("Affy_GSM")
tumor=pd.Series(expr.columns.isin(clin.index[clin["Tissue Type"].eq("Tumor")]),index=expr.columns)
# 主分析固定为纳入肿瘤中平均表达最高的探针，不按结局选探针。
expr["mean_all"]=expr.loc[:,tumor.values].mean(axis=1); expr=expr.sort_values("mean_all",ascending=False).drop_duplicates("symbol")
expr=expr.set_index("symbol").drop(columns="mean_all")
assert tumor.sum()>=50, f"Too few tumors: {tumor.sum()}"
meta["tumor_include"]=meta.index.isin(clin.index[clin["Tissue Type"].eq("Tumor")])
meta["patient"]=clin["LCS ID"].reindex(meta.index).values
meta.to_csv(OUT/"GSE14520_sample_metadata_all.csv")
tumor_columns=tumor.index[tumor].tolist()
X=expr.loc[:,tumor_columns].T; X=X.loc[~X.index.duplicated(keep="first")]
assert "COL18A1" in X.columns
scores={}
for m,genes in MODULES.items():
    avail=[g for g in genes if g in X.columns and X[g].std(ddof=0)>0]
    scores[m]=pd.concat([(X[g]-X[g].mean())/X[g].std(ddof=0) for g in avail],axis=1).mean(axis=1)
S=pd.DataFrame(scores); S.insert(0,"sample",S.index); S.to_csv(OUT/"GSE14520_module_scores.csv",index=False)
rows=[]
for m in MODULES:
    rho,p=stats.spearmanr(X.COL18A1,S[m]); expected=1 if m=="Endothelial" else -1 if m=="Hypoxia_predefined" else 0
    if expected==0: decision="not_prespecified_direction"
    elif np.sign(rho)!=expected: decision="not_replicated"
    elif p<.05: decision="consistent"
    else: decision="directionally_consistent"
    rows.append({"module":m,"n":len(X),"rho":rho,"pvalue":p,"expected_sign":expected,"replication_decision":decision})
res=pd.DataFrame(rows); res["padj_BH"]=multipletests(res.pvalue,method="fdr_bh")[1]; res.to_csv(OUT/"GSE14520_module_correlations.csv",index=False)

# 临床字段映射基于实际名称；无字段时明确省略而非虚拟补齐。
timekey="Survival months"; eventkey="Survival status"; agekey="Age"; sexkey="Gender"; stagekey="TNM staging"; etikey="HBV viral status"
fields={"time":timekey,"event":eventkey,"age":agekey,"sex":sexkey,"stage":stagekey,"etiology":etikey}
(OUT/"GSE14520_clinical_field_map.json").write_text(json.dumps(fields,indent=2),encoding="utf-8")

def numeric(s): return pd.to_numeric(pd.Series(s).astype(str).str.extract(r"([-+]?\d+(?:\.\d+)?)",expand=False),errors="coerce").to_numpy()
def event(s):
    raw=pd.Series(s); num=pd.to_numeric(raw,errors="coerce")
    x=raw.astype(str).str.lower()
    text=x.map(lambda v:1 if any(k in v for k in ["dead","death","deceased","yes"]) else 0 if any(k in v for k in ["alive","living","no"]) else np.nan)
    return num.where(num.isin([0,1])).fillna(text).to_numpy()
def stage_num(s):
    x=pd.Series(s).astype(str).str.lower()
    return x.map(lambda v:4 if "iv" in v else 3 if "iii" in v else 2 if "ii" in v else 1 if re.search(r"(?:^|\s)i(?:\s|$)",v) else np.nan).to_numpy()
if timekey and eventkey:
    D=pd.DataFrame(index=clin.index); D["patient"]=clin["LCS ID"]; colz=(X.COL18A1-X.COL18A1.mean())/X.COL18A1.std(ddof=0); D["COL18A1_z"]=colz.reindex(D.index); D["time"]=numeric(clin[timekey]); D["event"]=event(clin[eventkey])
    if agekey: D["age"]=numeric(clin[agekey])
    if sexkey: D["male"]=clin[sexkey].astype(str).str.lower().map({"male":1,"m":1,"female":0,"f":0}).to_numpy()
    if stagekey: D["stage"]=stage_num(clin[stagekey])
    if etikey:
        eti_raw=clin[etikey].replace({".":np.nan,"":np.nan})
        D["etiology_available"]=eti_raw.notna().to_numpy()
        eti=pd.get_dummies(eti_raw,prefix="etiology",drop_first=True,dtype=float)
        for c in eti.columns: D[c]=eti[c].to_numpy()
    D=D.loc[D.COL18A1_z.notna()]; D=D[~D.patient.duplicated(keep="first")].copy()
    base=["COL18A1_z"]+[c for c in ["age","male","stage"] if c in D]
    eti=[c for c in D.columns if c.startswith("etiology_") and c!="etiology_available"]
    # 病因哑变量按原始HBV状态纳入；缺失病因的病例不进入调整模型。
    terms=base+eti
    fitdata=D.dropna(subset=terms+["time","event"]); fitdata=fitdata[(fitdata.time>0)&fitdata.event.isin([0,1])]
    if eti: fitdata=fitdata[fitdata.etiology_available]
    if len(fitdata)>=30 and fitdata.event.sum()>=10:
        fit=PHReg(fitdata.time.astype(float),fitdata[terms].astype(float),status=fitdata.event.astype(float)).fit(); ci=fit.conf_int(); out=[]
        for i,term in enumerate(terms): out.append({"term":term,"n":len(fitdata),"events":int(fitdata.event.sum()),"HR":np.exp(fit.params[i]),"CI_low":np.exp(ci[i,0]),"CI_high":np.exp(ci[i,1]),"pvalue":fit.pvalues[i]})
        pd.DataFrame(out).to_csv(OUT/"GSE14520_Cox_adjusted.csv",index=False)
        # Schoenfeld残差与事件时间的相关作为探索性比例风险检查。
        values=fitdata[terms].astype(float).to_numpy(); risk_score=np.exp(values@fit.params); phrows=[]
        for ti,term in enumerate(terms):
            residuals=[]; times=[]
            for idx in fitdata.index[fitdata.event.eq(1)]:
                t0=float(fitdata.loc[idx,"time"]); risk=fitdata.time.ge(t0).to_numpy(); w=risk_score*risk
                expected=(values*w[:,None]).sum(axis=0)/w.sum()
                residuals.append(values[fitdata.index.get_loc(idx),ti]-expected[ti]); times.append(t0)
            rho,p=stats.spearmanr(times,residuals)
            phrows.append({"term":term,"PH_residual_time_rho":rho,"PH_check_p":p})
        pd.DataFrame(phrows).to_csv(OUT/"GSE14520_PH_assumption_check.csv",index=False)
        fitdata[terms+["time","event","patient"]].to_csv(OUT/"GSE14520_Cox_analysis_data.csv",index=False)
qc={"samples_total":len(meta),"tumor_samples":len(X),"genes_mapped":len(expr),"modules":res.to_dict("records"),"clinical_fields":fields,
    "cox_performed":(OUT/"GSE14520_Cox_adjusted.csv").exists(),"probe_rule":"highest mean expression across included tumors"}
(OUT/"GSE14520_qc.json").write_text(json.dumps(qc,indent=2),encoding="utf-8")
print(json.dumps(qc,indent=2),flush=True)
if (OUT/"GSE14520_Cox_adjusted.csv").exists(): print(pd.read_csv(OUT/"GSE14520_Cox_adjusted.csv").to_string(index=False))
