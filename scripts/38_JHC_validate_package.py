#!/usr/bin/env python3
from pathlib import Path
import json,zipfile,hashlib,re
import numpy as np
import pandas as pd
from PIL import Image
from openpyxl import load_workbook
BASE=Path(__file__).resolve().parents[1];OUT=BASE/"JHC_final"
required=["Manuscript_JHC.docx","Supplementary_Material_JHC.docx","Cover_Letter_JHC.docx","Suggested_Reviewers_JHC.docx","Author_Metadata_and_Declarations_JHC.docx","Reporting_Checklist_JHC.xlsx","Submission_Guide_and_Figure_QC_JHC.xlsx","COL18A1_JHC_complete_results.xlsx","Manuscript_format_and_word_count.json","Reference_crosswalk_JHC.csv","Final_Item_by_Item_Checklist_JHC.xlsx","TFS5_source_verification.json","Response_to_Reviewers_JHC.docx","Analysis_Plan_and_Provenance_JHC.docx"]
for f in required:
    p=OUT/f;assert p.is_file() and p.stat().st_size>(100 if p.suffix==".json" else 1000),f
qc=json.loads((OUT/"Manuscript_format_and_word_count.json").read_text())
assert qc["abstract_words"]<=300 and qc["plain_language_summary_words"]<=250
assert qc["main_text_words_including_methods_and_figure_table_labels"]<=5000
assert qc["references_cited"]==41 and qc["main_display_items"]=="3 figures + 1 multipart editable table"
with zipfile.ZipFile(OUT/"Manuscript_JHC.docx") as z:
    names=z.namelist();xml=z.read("word/document.xml").decode();footer="".join(z.read(n).decode() for n in names if n.startswith("word/footer") and n.endswith(".xml"))
    assert "w:footnoteReference" not in xml
    if "word/footnotes.xml" in names:
        foot=z.read("word/footnotes.xml").decode();ids=re.findall(r'<w:footnote[^>]*w:id="(-?\d+)"',foot);assert set(ids)<= {"-1","0"},ids
    assert not any(n.startswith("word/media/") for n in names)
    assert "w:lnNumType" in xml and 'w:top="1701"' in xml and 'w:left="1701"' in xml
    assert "PAGE" in footer
    text="".join(re.findall(r"<w:t[^>]*>(.*?)</w:t>",xml))
    assert "${" not in text and "TODO" not in text and "TBD" not in text
    assert "SVM10" in text and "TFS5" in text and "DeLong" in text and "CPTAC" in text
    assert "Stromal–vascular localization without incremental discrimination" in text
    assert "limits of transcriptome-derived" not in text and "Figure 1E" not in text and "Figure 1F" not in text
    assert "out-of-bootstrap" in text and "module-score–adjusted" in text and "optimistic internal upper bounds" in text
    assert "prespecified" not in text.lower()
    assert "Verified author names" not in text and "The research team must supply" not in text
    assert 'w:fill="FFF2CC"' in xml and "https://github.com/liucong1994/COL18A1-TACE-bioinformatics" in text
    assert "Hui Zhang" in text and "Jianyu Wang" in text and "Long Liu" in text and "Lei Yuan" in text
    assert "XWKYHT20240066" in text and "Public archival repository / Zenodo DOI" not in text
with zipfile.ZipFile(OUT/"Supplementary_Material_JHC.docx") as z:
    st="".join(re.findall(r"<w:t[^>]*>(.*?)</w:t>",z.read("word/document.xml").decode()))
    for n in range(1,8):assert f"Supplementary Note {n}." in st,n
    for n in range(1,15):assert f"Supplementary Figure S{n}." in st,n
# Check the final visible cover, not the earlier superseded rendering.
visual={}
for label,folder in [("manuscript","manuscript_latest"),("supplement","supplement_latest"),("cover","cover_final"),("reviewers","reviewers"),("metadata","metadata_latest"),("response","response_final"),("provenance","provenance")]:
    d=OUT/"quality_control"/folder;q=json.loads((d/"report.json").read_text(encoding="utf-8"))
    assert q["fidelity"]["byCategory"]["content-loss"]==0 and not q["nearBlankPages"]
    assert not [p for p in q["pageFiles"] if p.get("clipped")]
    im=np.asarray(Image.open(d/"contact-sheet.png").convert("L"));assert float(im.std())>5,(label,im.std())
    visual[label]={"pages":q["pages"],"content_loss":0,"near_blank_pages":0,"clipped_pages":0}
# Main figures and separate RGB supplementary figures.
figqc=[]
for n in [1,2,3]:
    for ext,dpi0 in [("tiff",600),("png",400)]:
        p=OUT/"figures"/f"Figure {n}.{ext}";im=Image.open(p);dpi=im.info.get("dpi",(0,0))
        assert im.mode=="RGB" and p.stat().st_size<50*1048576 and round(dpi[0])>=dpi0,p
        figqc.append({"file":p.name,"mode":im.mode,"dpi":round(dpi[0]),"result":"PASS"})
supp=OUT/"supplementary_figures";supp.mkdir(exist_ok=True)
for n in range(1,15):
    matches=list((BASE/"figures").glob(f"FigS{n}_*.tiff"));assert len(matches)==1,(n,matches)
    src=matches[0];im=Image.open(src)
    if im.mode!="RGB":
        bg=Image.new("RGB",im.size,"white")
        if "A" in im.getbands():bg.paste(im,mask=im.getchannel("A"))
        else:bg.paste(im)
        im=bg
    dest=supp/f"Supplementary Figure S{n}.tiff";im.save(dest,dpi=(600,600),compression="tiff_lzw")
    assert dest.stat().st_size<50*1048576
wb=load_workbook(OUT/"COL18A1_JHC_complete_results.xlsx",read_only=True)
assert len(wb.sheetnames)==75 and all(ws.max_row>=2 for ws in wb.worksheets)
sig=json.loads((BASE/"results"/"JHC_final"/"published_signature_reevaluation"/"Published_signature_reevaluation_summary.json").read_text())
assert set(sig["signatures"])=={"ANN4","SVM10","TFS5"}
assert all(v["genes_available_n"]==len(v["genes"]) for v in sig["signatures"].values())
cw=pd.read_csv(OUT/"Reference_crosswalk_JHC.csv");assert len(cw)==41 and cw.new_number.tolist()==list(range(1,42)) and cw.source_master_number.nunique()==41
report={"technical_validation_passed":True,"article_type":"Original Research","abstract_words":qc["abstract_words"],"plain_language_summary_words":qc["plain_language_summary_words"],"main_text_words":qc["main_text_words_including_methods_and_figure_table_labels"],"main_figures":3,"main_tables":1,"references_cited":qc["references_cited"],"result_workbook_sheets":75,"supplementary_figure_sets":14,"patient_bootstrap_completed":500,"visual_qa_complete":True,"visual_qa_note":"Current manuscript, supplement, cover, reviewer, metadata, response and provenance documents all passed final-view visual QA.","visual_qa":visual,"figure_qc":figqc,"word_footnotes_for_references":False,"pasted_figures_in_main":False,"simulated_or_wetlab_content":False,"author_verification_required":["ORCID identifiers and official English institution name/street address/postcode","Author-specific contributions and all-author approval","Financial and non-financial competing interests","Preprint status and local institutional policy","Reviewer conflict screening"]}
(OUT/"交付核验记录_JHC.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
archive=BASE.parent/"COL18A1_JHC_最终投稿包.zip"
include=[]
for p in OUT.rglob("*"):
    if not p.is_file() or "quality_control" in p.parts:continue
    include.append((p,Path("COL18A1_JHC_submission")/p.relative_to(OUT)))
for p in (BASE/"scripts").rglob("*"):
    if p.is_file() and p.suffix in [".py",".js"] and not any(x in p.parts for x in ["node_modules","__pycache__"]):include.append((p,Path("COL18A1_JHC_submission/reproducibility/submission_project/scripts")/p.relative_to(BASE/"scripts")))
for p in (BASE/"results").rglob("*"):
    if not p.is_file():continue
    if p.suffix==".xlsx" or any(x in p.name for x in ["_v1.","_v2.","_v3."]):continue
    include.append((p,Path("COL18A1_JHC_submission/reproducibility/submission_project/results")/p.relative_to(BASE/"results")))
selected=[BASE/"data"/"references_master.json",BASE/"data"/"HPA_COL18A1_liver_cancer_detailed.html",BASE/"data"/"PDC000198_clinical.json",BASE/"data"/"PDC000198_biospecimen.json"]
selected+=list((BASE/"data"/"protein_images").glob("*.jpg"))
for p in selected:include.append((p,Path("COL18A1_JHC_submission/reproducibility/submission_project/data")/p.relative_to(BASE/"data")))
for root in [BASE.parent/"生信分析_论文级成果包",BASE.parent/"虚拟敲除_COL18A1"]:
    for p in root.rglob("*"):
        if not p.is_file():continue
        rel=p.relative_to(root);first=rel.parts[0]
        allowed=first in ["scripts","results"] or (first=="data" and (len(rel.parts)==2 or rel.parts[1]=="processed")) or (first=="figures" and p.stem in ["FigS2_probe_sensitivity","Fig8_COL18A1_virtual_knockout"])
        if not allowed or any(x in p.parts for x in [".deps","__pycache__","node_modules","raw","quality_control"]):continue
        if p.suffix.lower() in [".docx",".pptx",".pdf",".zip"]:continue
        include.append((p,Path("COL18A1_JHC_submission/reproducibility")/root.name/rel))
# Deduplicate archive paths while retaining final content.
unique={str(arc).replace("\\","/"):(p,arc) for p,arc in include};include=list(unique.values())
with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p,arc in include:z.write(p,arc)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(set(z.namelist()))
    assert "COL18A1_JHC_submission/Manuscript_JHC.docx" in z.namelist()
sha=hashlib.sha256(archive.read_bytes()).hexdigest();archive.with_suffix(".sha256").write_text(f"{sha}  {archive.name}\n",encoding="utf-8")
final=dict(report);final["archive_files"]=len(include);final["archive_bytes"]=archive.stat().st_size;final["archive_sha256"]=sha;final["package_integrity"]="passed"
print(json.dumps(final,ensure_ascii=False,indent=2))
