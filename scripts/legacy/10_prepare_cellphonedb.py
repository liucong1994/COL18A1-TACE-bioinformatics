#!/usr/bin/env python3
"""为CellPhoneDB准备GSE125449原始计数h5ad；保留HCC-only主分析与全队列敏感性。"""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse
import anndata as ad

BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"; OUT=BASE/"data"/"cellphonedb"
OUT.mkdir(parents=True,exist_ok=True)
genes=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_genes.tsv.gz","rb"),sep="\t",header=None,names=["ensg","symbol"])
barcodes=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_barcodes.tsv.gz","rb"),header=None)[0].astype(str).tolist()
mat=mmread(gzip.open(RAW/"GSE125449_Set2_matrix.mtx.gz","rb")).tocsr()
ann=pd.read_csv(gzip.open(RAW/"GSE125449_Set2_samples.txt.gz","rb"),sep="\t")
ann.columns=["patient","barcode","cell_type_original"]; ann=ann.set_index("barcode").loc[barcodes]
ctypes={"S351_P10_LCP34":"HCC","S364_P21_LCP65":"HCC","S365_P22_LCP66":"HCC","S355_P13_LCP42":"iCCA","S358_P16_LCP46":"iCCA","S305_P06_LCP56":"iCCA","S300_P02_LCP60":"iCCA"}
ann["disease"]=ann.patient.map(ctypes)
keep_cells=ann.cell_type_original.ne("unclassified").values
ann=ann.loc[keep_cells].copy(); mat=mat[:,keep_cells]
map_type={"Malignant cell":"Malignant","HPC-like":"HPC_like","T cell":"T_cell","B cell":"B_cell","TAM":"TAM","CAF":"CAF","TEC":"TEC"}
ann["cell_type"]=ann.cell_type_original.map(map_type)
# Gene symbols: remove blanks, sum duplicate symbols using a sparse membership matrix.
symbols=genes.symbol.fillna("").astype(str).str.strip()
keep=symbols.ne("")&symbols.ne("nan")
mat=mat[keep.values,:]; symbols=symbols[keep]
unique=symbols.drop_duplicates().tolist(); idx=pd.Series(np.arange(len(unique)),index=unique)
G=sparse.csr_matrix((np.ones(len(symbols)),([idx[s] for s in symbols],np.arange(len(symbols)))),shape=(len(unique),len(symbols)))
mat=(G@mat).tocsr()
obs=ann[["patient","disease","cell_type"]].copy(); obs.index=obs.index.astype(str)
var=pd.DataFrame(index=pd.Index(unique,name="gene_symbol"))
for scope,mask in [("all",np.ones(len(obs),dtype=bool)),("HCC",obs.disease.eq("HCC").values)]:
    a=ad.AnnData(X=mat[:,mask].T.tocsr(),obs=obs.loc[mask].copy(),var=var.copy())
    a.write_h5ad(OUT/f"GSE125449_{scope}.h5ad",compression="gzip")
    print(scope,a.shape,a.obs.cell_type.value_counts().to_dict(),flush=True)
print("genes",len(unique),"duplicate_symbols_aggregated",int(symbols.duplicated().sum()),flush=True)
