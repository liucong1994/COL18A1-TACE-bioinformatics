#!/usr/bin/env python3
"""整合数据集概况、候选筛选表，并生成带格式的Excel结果工作簿。"""
from pathlib import Path
from datetime import date
import json, re
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE=Path(__file__).resolve().parents[1]; TAB=BASE/"results"/"tables"
q=json.loads((BASE/"results"/"qc_summary.json").read_text(encoding="utf-8"))
sq=json.loads((BASE/"results"/"scrna_qc.json").read_text(encoding="utf-8"))
rows=[
 {"Dataset":"GSE89377","Platform":"Illumina HumanHT-12 / GPL6947","Samples":q[0]["n_samples"],"Groups":json.dumps(q[0]["groups"],ensure_ascii=False),"Role":"Fibrosis-related collagen remodeling; primary discovery"},
 {"Dataset":"GSE104580","Platform":"Affymetrix (series-matrix annotation)","Samples":q[1]["n_samples"],"Groups":json.dumps(q[1]["groups"],ensure_ascii=False),"Role":"Pre-TACE response-associated collagen screen; primary discovery"},
 {"Dataset":"GSE125449 Set 2","Platform":"Single-cell RNA-seq","Samples":sq["annotated_cells_used"],"Groups":f"{sq['HCC_patients']} HCC + {sq['iCCA_patients']} iCCA patients; {sq['HCC_cells']} HCC + {sq['iCCA_cells']} iCCA cells","Role":"Cell-source localization; patient-level sensitivity analysis"},
]
tcga_path=BASE/"results"/"tcga_qc.json"
if tcga_path.exists():
    tq=json.loads(tcga_path.read_text(encoding="utf-8"))
    rows.append({"Dataset":"TCGA-LIHC","Platform":"RNA-seq HiSeqV2 RSEM (UCSC Xena legacy)","Samples":tq.get("expression_samples_total",tq["n_primary_tumor"]+tq["n_normal"]),"Groups":f"{tq['n_primary_tumor']} primary tumors; {tq['n_normal']} solid normal; {tq.get('n_other_excluded',0)} other excluded","Role":"External biological support; NOT a TACE validation cohort"})
pd.DataFrame(rows).to_csv(TAB/"Table1_public_datasets.csv",index=False)

a=pd.read_csv(TAB/"Table2_GSE89377_collagen.csv"); b=pd.read_csv(TAB/"Table3_GSE104580_collagen.csv")
d=a.merge(b,on="gene",suffixes=("_GSE89377","_GSE104580"))
d["QC_pass_both"]=d.expression_qc_pass_GSE89377.fillna(False)&d.expression_qc_pass_GSE104580.fillna(False)
d["same_direction_CS_and_NR"]=np.sign(d.Cirrhosis_vs_Normal_log2FC)==np.sign(d.NR_vs_Response_log2FC)
conditions=[d.QC_pass_both & d.same_direction_CS_and_NR & (d.CS_padj_collagen<.05)&(d.padj_collagen<.05)&(d.NR_vs_Response_log2FC.abs()>=.5),
            d.QC_pass_both & d.same_direction_CS_and_NR & (d.padj_genomewide<.05)]
d["screen_category"]=np.select(conditions,["Priority_by_prespecified_rule","Secondary_by_prespecified_rule"],default="Not_prioritized")
cols=["gene","screen_category","QC_pass_both","same_direction_CS_and_NR","mean_expression_GSE89377","mean_expression_GSE104580",
      "Cirrhosis_vs_Normal_log2FC","CS_log2FC_CI_low","CS_log2FC_CI_high","CS_padj_collagen","stage_trend_rho","trend_padj_collagen",
      "NR_vs_Response_log2FC","log2FC_CI_low","log2FC_CI_high","padj_collagen","AUC_response","AUC_CI_low","AUC_CI_high"]
d[cols].sort_values(["screen_category","gene"]).to_csv(TAB/"TableS3_cross_cohort_candidate_screen.csv",index=False)

wb=Workbook(); ws=wb.active; ws.title="说明"
notes=[
 ["胶原基因重塑与TACE应答：公共数据生信分析结果"],
 [f"生成日期：{date.today().isoformat()}"],
 ["主要效应方向","GSE89377=肝硬化−正常；GSE104580=无应答−应答。AUC以应答为正类，因此AUC<0.5表示反向区分。"],
 ["探针规则","每个基因选择全样本平均表达最高探针；不根据结局或P值选探针。全部胶原探针结果另表保留。"],
 ["多重检验","BH校正；胶原候选集与全基因组校正结果分列。"],
 ["单细胞推断","仅作细胞来源描述；保留患者级汇总，不将细胞数作为患者样本量。"],
 ["模型","固定候选基因组合；10折外层×20重复，5折内层调参；标准化和调参均在训练折内。"],
 ["解释边界","公共数据发现不等于本中心临床验证；TCGA不是TACE验证队列；模块评分不等同于血管功能。"],
 ["文件说明","各CSV为完整数值结果；Figures包含PDF/SVG/PNG/600dpi TIFF；Scripts为可复现代码。"],
]
for r in notes: ws.append(r)
ws["A1"].font=Font(name="微软雅黑",size=16,bold=True,color="FFFFFF"); ws["A1"].fill=PatternFill("solid",fgColor="17365D"); ws.merge_cells("A1:H1"); ws.row_dimensions[1].height=30
for row in range(3,len(notes)+1):
    ws.cell(row,1).font=Font(name="微软雅黑",bold=True,color="17365D"); ws.cell(row,2).alignment=Alignment(wrap_text=True,vertical="top")
ws.column_dimensions["A"].width=20; ws.column_dimensions["B"].width=100

used_names={"说明"}
def sheet_name(path):
    base=re.sub(r"[^A-Za-z0-9_]","_",path.stem)[:31]
    name=base; i=2
    while name in used_names:
        suffix=f"_{i}"; name=base[:31-len(suffix)]+suffix; i+=1
    used_names.add(name); return name

for path in sorted(TAB.glob("*.csv")):
    try: df=pd.read_csv(path)
    except Exception: continue
    ws=wb.create_sheet(sheet_name(path))
    ws.append(list(df.columns))
    for row in df.itertuples(index=False,name=None): ws.append([None if (isinstance(v,float) and np.isnan(v)) else v for v in row])
    ws.freeze_panes="A2"; ws.auto_filter.ref=ws.dimensions
    for cell in ws[1]:
        cell.font=Font(name="Arial",bold=True,color="FFFFFF",size=10); cell.fill=PatternFill("solid",fgColor="2F5597"); cell.alignment=Alignment(wrap_text=True,vertical="center")
    ws.row_dimensions[1].height=34
    thin=Side(style="hair",color="D9E2F3")
    for r in range(2,min(ws.max_row,5000)+1):
        if r%2==0:
            for c in range(1,ws.max_column+1): ws.cell(r,c).fill=PatternFill("solid",fgColor="F4F7FB")
        for c in range(1,ws.max_column+1):
            cell=ws.cell(r,c); cell.font=Font(name="Arial",size=9); cell.border=Border(bottom=thin)
            if isinstance(cell.value,float): cell.number_format="0.000E+00" if abs(cell.value)<.001 and cell.value!=0 else "0.0000"
    for j,col in enumerate(df.columns,1):
        sample=[str(col)]+[str(v) for v in df[col].dropna().head(80)]
        width=min(42,max(10,max(map(len,sample),default=10)+2)); ws.column_dimensions[get_column_letter(j)].width=width

out=BASE/"results"/"生信分析结果总表.xlsx"; wb.save(out)
print(out,flush=True)
