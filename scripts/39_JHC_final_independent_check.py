from pathlib import Path
import zipfile,hashlib,json
base=Path(__file__).resolve().parents[1];zpath=base.parent/"COL18A1_JHC_最终投稿包.zip"
sha=hashlib.sha256(zpath.read_bytes()).hexdigest()
with zipfile.ZipFile(zpath) as z:
    names=z.namelist();assert z.testzip() is None;assert len(names)==len(set(names))
    required=["Manuscript_JHC.docx","Supplementary_Material_JHC.docx","Cover_Letter_JHC.docx","Reporting_Checklist_JHC.xlsx","COL18A1_JHC_complete_results.xlsx","Submission_Guide_and_Figure_QC_JHC.xlsx","Reference_crosswalk_JHC.csv","Final_Item_by_Item_Checklist_JHC.xlsx","TFS5_source_verification.json","Response_to_Reviewers_JHC.docx","Analysis_Plan_and_Provenance_JHC.docx","交付核验记录_JHC.json"]
    for f in required:assert f"COL18A1_JHC_submission/{f}" in names,f
    for n in [1,2,3]:assert f"COL18A1_JHC_submission/figures/Figure {n}.tiff" in names
    for n in range(1,15):assert f"COL18A1_JHC_submission/supplementary_figures/Supplementary Figure S{n}.tiff" in names
    assert not [n for n in names if n.endswith(".docx") and any(x in n for x in ["_v1","_v2","_v3"])]
    assert not [n for n in names if any(x in n for x in ["signedURL","fresh_url","PDC_environment.js"])]
    assert any("生信分析_论文级成果包/scripts/01_microarray_analysis.py" in n for n in names)
    assert any("虚拟敲除_COL18A1/results/integrated/HCC_COL18A1_integrated_stability.csv" in n for n in names)
sidecar=zpath.with_suffix(".sha256").read_text(encoding="utf-8").strip();assert sha in sidecar
print(json.dumps({"independent_check":"PASSED","archive_files":len(names),"archive_bytes":zpath.stat().st_size,"archive_MiB":zpath.stat().st_size/1048576,"sha256":sha},ensure_ascii=False,indent=2))
