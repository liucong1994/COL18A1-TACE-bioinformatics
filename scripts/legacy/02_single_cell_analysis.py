#!/usr/bin/env python3
"""GSE125449 Set2：细胞来源描述、HCC-only与患者层级汇总；不进行细胞级伪重复检验。"""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
OUT = BASE / "results" / "tables"
PROC = BASE / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)
PROC.mkdir(parents=True, exist_ok=True)

genes = pd.read_csv(gzip.open(RAW / "GSE125449_Set2_genes.tsv.gz", "rb"), sep="\t", header=None, names=["ensg", "symbol"])
barcodes = pd.read_csv(gzip.open(RAW / "GSE125449_Set2_barcodes.tsv.gz", "rb"), header=None)[0].tolist()
mat = mmread(gzip.open(RAW / "GSE125449_Set2_matrix.mtx.gz", "rb")).tocsr()
assert mat.shape == (len(genes), len(barcodes))
ann = pd.read_csv(gzip.open(RAW / "GSE125449_Set2_samples.txt.gz", "rb"), sep="\t")
ann.columns = ["patient", "barcode", "cell_type"]
ann = ann.set_index("barcode").loc[barcodes]
assert (ann.index == barcodes).all()
ctypes = {"S351_P10_LCP34": "HCC", "S364_P21_LCP65": "HCC", "S365_P22_LCP66": "HCC",
          "S355_P13_LCP42": "iCCA", "S358_P16_LCP46": "iCCA", "S305_P06_LCP56": "iCCA", "S300_P02_LCP60": "iCCA"}
ann["disease"] = ann["patient"].map(ctypes)
assert ann.disease.notna().all()
lib = np.asarray(mat.sum(axis=0)).ravel()
assert np.all(lib > 0)
cpm = mat.multiply(1e6 / lib).tocsr()

PANEL = ["COL18A1", "COL4A5", "COL1A1", "VWF", "PECAM1", "KDR", "LUM", "FAP", "ACTA2"]
TYPES = ["Malignant cell", "HPC-like", "T cell", "B cell", "TAM", "CAF", "TEC"]

def gene_log2cpm(symbol):
    hits = genes.index[genes.symbol.eq(symbol)].tolist()
    if not hits:
        return None
    v = np.asarray(cpm[hits, :].sum(axis=0)).ravel()
    return np.log2(v + 1)

expr = {}
for g in PANEL:
    v = gene_log2cpm(g)
    if v is not None:
        expr[g] = v
    else:
        print("MISSING", g, flush=True)
E = pd.DataFrame(expr, index=barcodes)
E["patient"] = ann.patient.values
E["disease"] = ann.disease.values
E["cell_type"] = ann.cell_type.values
E = E[E.cell_type.isin(TYPES)].copy()

rows = []
for scope, d in [("All", E), ("HCC", E[E.disease.eq("HCC")]), ("iCCA", E[E.disease.eq("iCCA")])]:
    for g in PANEL:
        if g not in d: continue
        for ct in TYPES:
            v = d.loc[d.cell_type.eq(ct), g]
            if not len(v): continue
            rows.append({"scope": scope, "gene": g, "cell_type": ct, "n_cells": len(v),
                         "n_patients": d.loc[d.cell_type.eq(ct), "patient"].nunique(),
                         "mean_log2CPM1": v.mean(), "pct_expressing": (v > 0).mean() * 100})
summary = pd.DataFrame(rows)
summary.to_csv(OUT / "Table4_GSE125449_celltype_summary.csv", index=False)

patient = E.groupby(["disease", "patient", "cell_type"], observed=True)[PANEL].agg(["mean", lambda x: (x > 0).mean() * 100])
patient.columns = [f"{g}_{'mean_log2CPM1' if stat == 'mean' else 'pct_expressing'}" for g, stat in patient.columns]
patient = patient.reset_index()
patient.to_csv(OUT / "TableS6_GSE125449_patient_level.csv", index=False)
E.to_pickle(PROC / "GSE125449_panel_cell_expression.pkl")

counts = E.groupby(["disease", "patient", "cell_type"]).size().rename("n_cells").reset_index()
counts.to_csv(OUT / "TableS7_GSE125449_cell_counts.csv", index=False)
qc = {"matrix_genes": len(genes), "matrix_cells": len(barcodes), "annotated_cells_used": len(E),
      "HCC_cells": int(E.disease.eq("HCC").sum()), "iCCA_cells": int(E.disease.eq("iCCA").sum()),
      "HCC_patients": int(E.loc[E.disease.eq("HCC"), "patient"].nunique()),
      "iCCA_patients": int(E.loc[E.disease.eq("iCCA"), "patient"].nunique()),
      "normalization": "log2(CPM+1)", "inference": "descriptive; patient-level values retained; no cell-level p values"}
(BASE / "results" / "scrna_qc.json").write_text(__import__("json").dumps(qc, ensure_ascii=False, indent=2), encoding="utf-8")
print(qc, flush=True)
print(summary[(summary.gene.eq("COL18A1")) & (summary.scope.isin(["All", "HCC"]))].to_string(index=False), flush=True)
