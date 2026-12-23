#!/usr/bin/env python3
"""直接调用CellPhoneDB 5.0.1官方统计方法，1000次细胞标签置换。"""
from pathlib import Path
import os
import pandas as pd
from multiprocessing import freeze_support
from anndata import read_h5ad
from cellphonedb.src.core.methods.cpdb_statistical_analysis_method import call

BASE=Path(__file__).resolve().parents[1]; DATA=BASE/"data"/"cellphonedb"; DB=BASE/"data"/"cellphonedb_db"/"cellphonedb.zip"
def main():
    for scope in ["HCC","all"]:
        a=read_h5ad(DATA/f"GSE125449_{scope}.h5ad")
        meta=a.obs.reset_index(names="cell")[["cell","cell_type"]].copy()
        meta_path=DATA/f"meta_{scope}.tsv"; meta.to_csv(meta_path,sep="\t",index=False)
        out=BASE/"results"/"cellphonedb"/scope; out.mkdir(parents=True,exist_ok=True)
        print("RUN",scope,a.shape,flush=True)
        result=call(cpdb_file_path=str(DB),meta_file_path=str(meta_path),counts_file_path=a,
                    counts_data="gene_name",output_path=str(out),iterations=1000,threshold=.10,
                    threads=1,debug_seed=20261219,result_precision=6,pvalue=.05,
                    output_suffix="GSE125449",score_interactions=True)
        print("DONE",scope,{k:(getattr(v,'shape',None)) for k,v in result.items()},flush=True)

if __name__ == "__main__":
    freeze_support()
    main()
