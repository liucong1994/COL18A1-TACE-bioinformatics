#!/usr/bin/env python3
from pathlib import Path
import json,re,zipfile,hashlib
import pandas as pd
from PIL import Image
BASE=Path(__file__).resolve().parents[1]
required=[BASE/"Manuscript_COL18A1_TACE_v3.docx",BASE/"Supplementary_Material_v3.docx",BASE/"Cover_Letter_v3.docx",BASE/"submission_support"/"Reporting_Checklist_v3.xlsx",BASE/"results"/"COL18A1_pure_bioinformatics_complete_results_v3.xlsx"]
for p in required: assert p.exists() and p.stat().st_size>1000,p
figure_stems=["Fig1_Tiered_study_design","Fig2_Fibrosis_collagen_remodeling","Fig3_TACE_association_and_discrimination","Fig4_Single_cell_localization_communication","Fig5_Microenvironment_Ishak_survival","Fig6_Cross_cohort_and_lineage_coherence","FigS1_Probe_sensitivity","FigS2_GSE104580_genomewide","FigS3_GSE149614_QC_annotation","FigS4_CellPhoneDB_CAF_TEC_interactions","FigS5_COL18A1_virtual_knockout","FigS6_TCGA_ssGSEA_Hallmark","FigS7_Clinical_availability_and_increment","FigS8_Public_protein_validation","FigS9_Limma_sensitivity","FigS10_GSE14520_clinical_increment","FigS11_TACE_calibration_DeLong_DCA","FigS12_CPTAC_protein_evidence"]
for stem in figure_stems:
    for ext in ["png","pdf","svg","tiff"]:
        p=BASE/"figures"/f"{stem}.{ext}"; assert p.exists() and p.stat().st_size>1000,p
    im=Image.open(BASE/"figures"/f"{stem}.png"); assert im.size[0]>1500 and im.size[1]>800,(stem,im.size)
# 主稿正文（参考文献之前）不得包含禁用主张或任何模拟实验内容。
with zipfile.ZipFile(BASE/"Manuscript_COL18A1_TACE_v3.docx") as z:
    xml=z.read("word/document.xml").decode(); text="".join(re.findall(r"<w:t[^>]*>(.*?)</w:t>",xml)); main=text.split("References",1)[0]
    for term in ["SIMULATED","qRT-PCR","HUVEC","LX-2","predicting","predictive","signature","预测模型","TODO","TBD","[AUTHOR","[AFFILIATION"]: assert term.lower() not in main.lower(),term
    assert "No institutional clinical or experimental data" in text
    assert "Ishak" in text and "0.050" in text
    assert "CPTAC" in text and "DeLong" in text and "ΔC-index" in text and "0.789" in text
with zipfile.ZipFile(BASE/"Supplementary_Material_v3.docx") as z:
    assert z.testzip() is None
visual={}
for name in ["manuscript_v3","cover_v3","supplement_v3"]:
    qa=json.loads((BASE/"quality_control"/name/"report.json").read_text(encoding="utf-8"))
    assert qa["fidelity"]["byCategory"]["content-loss"]==0 and not qa["nearBlankPages"]
    assert not [p for p in qa["pageFiles"] if p.get("clipped")]
    visual[name]={"pages":qa["pages"],"content_loss":0,"near_blank_pages":0,"clipped_pages":0}
report={"all_passed":True,"required_documents":len(required),"figure_sets":len(figure_stems),"figure_files":len(figure_stems)*4,
        "references":len(json.loads((BASE/"data"/"references_master.json").read_text(encoding="utf-8"))),"simulated_or_wetlab_content_in_main":False,"forbidden_claims_in_main":False,"visual_qa":visual}
(BASE/"交付核验记录_v3.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
archive=BASE.parent/"COL18A1纯生信_SCI论文完整投稿包_v3.zip"
include=[]
for p in BASE.rglob("*"):
    if not p.is_file(): continue
    if p.name in ["Manuscript_COL18A1_TACE.docx","Supplementary_Material.docx","Cover_Letter.docx","Reporting_Checklist.xlsx","COL18A1_pure_bioinformatics_complete_results.xlsx","交付核验记录.json"]: continue
    if any(tag in p.name for tag in ["_v1.","_v2."]): continue
    if p.name in ["PDC000198_files.json","PDC000198_protein_fresh_url.json","PDC000198_quant_response.bin","PDC000198_COL18A1_quant_response.bin","PDC_environment.js","PDC_main.js","PDC_swagger-spec.js","PDC_Case_schema.json"]: continue
    if any(x in p.parts for x in [".deps","__pycache__","node_modules","quality_control","tools"]): continue
    if "raw" in p.parts and p.suffix not in [".json",".txt"]: continue
    include.append(p)
with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in include: z.write(p,Path("COL18A1_pure_bioinformatics_submission")/p.relative_to(BASE))
    # 保留新脚本所依赖的上游目录结构；原始大文件和旧报告不重复打包。
    for root in [BASE.parent/"生信分析_论文级成果包",BASE.parent/"虚拟敲除_COL18A1"]:
        for p in root.rglob("*"):
            if not p.is_file(): continue
            rel=p.relative_to(root); first=rel.parts[0]
            allowed=first in ["scripts","results"] or (first=="data" and (len(rel.parts)==2 or rel.parts[1]=="processed")) or (first=="figures" and (p.stem in ["FigS2_probe_sensitivity","Fig8_COL18A1_virtual_knockout"]))
            if not allowed or any(x in p.parts for x in [".deps","__pycache__","node_modules","raw","quality_control"]): continue
            if p.suffix.lower() in [".docx",".pptx",".pdf",".zip"]: continue
            z.write(p,Path(root.name)/rel); include.append(p)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    names=set(z.namelist())
    for name in ["生信分析_论文级成果包/scripts/01_microarray_analysis.py","生信分析_论文级成果包/data/processed/GSE125449_dimred_coordinates.csv","生信分析_论文级成果包/data/mygene_reporter.json","生信分析_论文级成果包/results/module_definitions.json","虚拟敲除_COL18A1/results/integrated/HCC_COL18A1_integrated_stability.csv","COL18A1_pure_bioinformatics_submission/Manuscript_COL18A1_TACE_v3.docx"]:
        assert name in names,name
report["package_integrity"]="passed"; report["archive_files"]=len(include)
(BASE/"交付核验记录_v3.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
# Rebuild once so the archive contains the final verification report itself.
with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in include:
        arc=Path("COL18A1_pure_bioinformatics_submission")/p.relative_to(BASE) if p.is_relative_to(BASE) else p.relative_to(BASE.parent)
        z.write(p,arc)
with zipfile.ZipFile(archive) as z: assert z.testzip() is None
sha=hashlib.sha256(archive.read_bytes()).hexdigest()
archive.with_suffix(".sha256").write_text(f"{sha}  {archive.name}\n",encoding="utf-8")
out=dict(report); out["archive_bytes"]=archive.stat().st_size; out["archive_sha256"]=sha
print(json.dumps(out,ensure_ascii=False,indent=2))
