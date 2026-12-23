#!/usr/bin/env python3
"""GSE149614原发HCC：独立QC、标志物核查与患者级COL18A1定位。"""
from pathlib import Path
import json,time
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"; OUT=BASE/"results"/"gse149614"; OUT.mkdir(parents=True,exist_ok=True)
OLD=BASE.parent/"生信分析_论文级成果包"
meta=pd.read_csv(RAW/"GSE149614_HCC.metadata.updated.txt.gz",sep="\t")
tumor=meta[meta.site.eq("Tumor")].copy(); assert tumor.patient.nunique()==10
path=RAW/"GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
# 官方文件首行没有独立的gene表头：所有表头字段均为细胞ID，首行首字段是第一个细胞。
header=pd.read_csv(path,sep="\t",nrows=0); cell_cols=header.columns.tolist()
assert set(tumor.Cell).issubset(set(cell_cols)), "Metadata/cell IDs do not align"
assert len(cell_cols)==len(set(cell_cols)), "Duplicate cell identifiers in count matrix"
cell_index={c:i for i,c in enumerate(cell_cols)}
tumor_indices=np.array([cell_index[c] for c in tumor.Cell])
markers=sorted(set("""COL18A1 COL1A1 COL1A2 COL3A1 COL4A1 COL4A2 COL4A5 COL15A1 VWF PECAM1 CDH5 EMCN ESAM KDR
ACTA2 TAGLN PDGFRB FAP LUM DCN ALB AFP APOA1 EPCAM KRT19 KRT7 CD3D CD8A CD68 CSF1R CD14 MS4A1 CD79A
HIF1A VEGFA SLC2A1 CA9 LDHA""".split()))
# Ensembl回退仅用于目标，若平台采用Ensembl而非symbol。
aliases={"COL18A1":"ENSG00000182871"}; markers=sorted(set(markers)|set(aliases.values()))
lib=np.zeros(len(cell_cols),dtype=np.float64); ndetect=np.zeros(len(cell_cols),dtype=np.int32); mt=np.zeros(len(cell_cols),dtype=np.float64)
selected=[]; start=time.time(); count_dtypes={c:np.int32 for c in cell_cols}
for i,chunk in enumerate(pd.read_csv(path,sep="\t",header=None,skiprows=1,names=["Gene"]+cell_cols,index_col=0,chunksize=1000,dtype=count_dtypes)):
    chunk=chunk.loc[~chunk.index.duplicated(keep="first")]
    lib+=chunk.sum(axis=0).to_numpy(); ndetect+=(chunk>0).sum(axis=0).to_numpy()
    mtmask=chunk.index.astype(str).str.upper().str.startswith("MT-")
    if mtmask.any(): mt+=chunk.loc[mtmask].sum(axis=0).to_numpy()
    sel=chunk[chunk.index.isin(markers)]
    if len(sel): selected.append(sel.groupby(level=0).sum())
    if (i+1)%5==0: print("chunks",i+1,"genes_seen",(i+1)*1000,"minutes",round((time.time()-start)/60,1),flush=True)
lib_t=lib[tumor_indices]; nd_t=ndetect[tumor_indices]; mt_t=mt[tumor_indices]/np.maximum(lib_t,1)
keep=(lib_t>=200)&(lib_t<=8000)&(nd_t>=200)&(mt_t<=.10)
tumor["library_size"]=lib_t; tumor["detected_genes"]=nd_t; tumor["mito_ratio"]=mt_t; tumor["qc_keep"]=keep
tumor.to_csv(OUT/"GSE149614_primary_tumor_cell_qc.csv",index=False)
X=pd.concat(selected,axis=0); X=X[~X.index.duplicated(keep="first")]
if "COL18A1" not in X.index and aliases["COL18A1"] in X.index:
    X=X.rename(index={aliases["COL18A1"]:"COL18A1"})
assert "COL18A1" in X.index
X=X.iloc[:,tumor_indices]; X=X.loc[:,keep]
meta_keep=tumor.loc[keep].copy(); assert np.array_equal(X.columns,meta_keep.Cell.to_numpy())
X.to_csv(OUT/"GSE149614_primary_tumor_selected_counts.csv.gz")
# 以独立QC后的完整文库量归一化，保留原始注释并单独核查标志物。
logcpm=np.log2(X.div(lib_t[keep],axis=1)*1e6+1)
rows=[]
for (patient,ct),idx in meta_keep.groupby(["patient","celltype"]).groups.items():
    idx=np.array(list(idx)); pos=meta_keep.index.get_indexer(idx)
    for gene in markers:
        if gene not in logcpm.index: continue
        v=logcpm.loc[gene].iloc[pos].to_numpy()
        rows.append({"patient":patient,"cell_type":ct,"gene":gene,"n_cells":len(pos),"mean_log2CPM1":v.mean(),"pct_expressing":100*np.mean(v>0),
                     "median_library_size":float(np.median(meta_keep.loc[idx,"library_size"])),"median_mito_ratio":float(np.median(meta_keep.loc[idx,"mito_ratio"]))})
res=pd.DataFrame(rows); res.to_csv(OUT/"GSE149614_patient_celltype_marker_summary.csv",index=False)
# 统一为CAF/TEC标签，并汇总患者级指标。
target=res[res.gene.eq("COL18A1")].copy(); target["compartment"]=target.cell_type.map({"Fibroblast":"CAF","Endothelial":"TEC"}).fillna(target.cell_type)
target.to_csv(OUT/"GSE149614_patient_level_COL18A1.csv",index=False)
# 标志物表达摘要用于独立注释核查，不重新合并聚类。
canon={"Endothelial":["VWF","PECAM1","CDH5","EMCN"],"Fibroblast":["COL1A1","COL1A2","COL3A1","LUM","DCN"],
       "Hepatocyte":["ALB","APOA1","EPCAM"],"T/NK":["CD3D","CD8A"],"Myeloid":["CD68","CSF1R","CD14"],"B":["MS4A1","CD79A"]}
annotation=[]
for ct,gg in canon.items():
    q=res[res.cell_type.eq(ct)&res.gene.isin(gg)]
    annotation.append({"cell_type":ct,"markers":";".join(gg),"mean_of_patient_marker_means":q.mean_log2CPM1.mean(),
                       "median_marker_pct":q.pct_expressing.median(),"n_patients":q.patient.nunique()})
pd.DataFrame(annotation).to_csv(OUT/"GSE149614_annotation_marker_check.csv",index=False)
# 与GSE125449患者级结果合并，但不合并细胞或聚类。
old=pd.read_csv(OLD/"results"/"tables"/"TableS6_GSE125449_patient_level.csv")
old2=old[["disease","patient","cell_type","COL18A1_mean_log2CPM1","COL18A1_pct_expressing"]].copy(); old2["dataset"]="GSE125449"
new=target[["patient","compartment","mean_log2CPM1","pct_expressing","n_cells"]].rename(columns={"compartment":"cell_type","mean_log2CPM1":"COL18A1_mean_log2CPM1","pct_expressing":"COL18A1_pct_expressing"})
new["disease"]="HCC"; new["dataset"]="GSE149614"
combined=pd.concat([old2,new[old2.columns]],ignore_index=True); combined.to_csv(OUT/"Combined_GSE125449_GSE149614_patient_level.csv",index=False)
summary={"metadata_cells":len(meta),"matrix_cells":len(cell_cols),"primary_tumor_cells":len(tumor),"patients":int(tumor.patient.nunique()),"qc_cells_retained":int(keep.sum()),"qc_patients_retained":int(meta_keep.patient.nunique()),
         "qc_library_range":[200,8000],"qc_min_detected_genes":200,"qc_max_mito_ratio":.10,"selected_counts_shape":list(X.shape),
         "patient_compartment_summary":{}}
for dataset,d in combined.groupby("dataset"):
    summary["patient_compartment_summary"][dataset]={}
    for ct in ["CAF","TEC"]:
        q=d[d.cell_type.eq(ct)]
        summary["patient_compartment_summary"][dataset][ct]={"patients":int(q.patient.nunique()),
            "median_pct":float(q.COL18A1_pct_expressing.median()),"range_pct":[float(q.COL18A1_pct_expressing.min()),float(q.COL18A1_pct_expressing.max())],
            "median_mean_log2CPM1":float(q.COL18A1_mean_log2CPM1.median()),"range_mean_log2CPM1":[float(q.COL18A1_mean_log2CPM1.min()),float(q.COL18A1_mean_log2CPM1.max())]}
(OUT/"GSE149614_extension_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
record_path=RAW/(path.name+".download.json")
if record_path.exists():
    record=json.loads(record_path.read_text(encoding="utf-8")); record["gzip_integrity"]="passed by complete chunked parsing"; record["analysis_completed_at"]=time.strftime("%Y-%m-%dT%H:%M:%S"); record_path.write_text(json.dumps(record,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2),flush=True)
