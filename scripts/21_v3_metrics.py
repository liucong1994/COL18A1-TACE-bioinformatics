#!/usr/bin/env python3
"""Integrate verified v3 results into the manuscript metric store."""
from pathlib import Path
import json
BASE=Path(__file__).resolve().parents[1]; R=BASE/"results"
p=R/"manuscript_metrics.json"; m=json.loads(p.read_text(encoding="utf-8"))
m["v3"]={
 "gse14520_clinical":json.loads((R/"v3"/"gse14520_clinical_increment"/"GSE14520_clinical_increment_summary.json").read_text()),
 "tace_evaluation":json.loads((R/"v3"/"tace_model_evaluation"/"GSE104580_model_evaluation_summary.json").read_text()),
 "cptac_protein":json.loads((R/"v3"/"cptac_protein"/"CPTAC_COL18A1_protein_summary.json").read_text())
}
p.write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps({"gse14520_delta_C":m["v3"]["gse14520_clinical"]["delta_C_mean"],"tace_DeLong_p":m["v3"]["tace_evaluation"]["primary_repeat_results"]["DeLong_p"]},indent=2))
