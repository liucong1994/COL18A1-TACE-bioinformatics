from pathlib import Path
import zipfile,hashlib,re
from openpyxl import load_workbook
base=Path(__file__).resolve().parents[1]
zpath=base.parent/"COL18A1纯生信_SCI论文完整投稿包_v3.zip"
sha=hashlib.sha256(zpath.read_bytes()).hexdigest()
with zipfile.ZipFile(zpath) as z:
    names=z.namelist()
    assert z.testzip() is None
    versioned=[n for n in names if "_v1." in n or "_v2." in n]
    assert versioned==["生信分析_论文级成果包/data/collagen_genes_v1.txt"],versioned
    assert len(names)==len(set(names))==440
    assert "COL18A1_pure_bioinformatics_submission/交付核验记录_v3.json" in names
wb=load_workbook(base/"results"/"COL18A1_pure_bioinformatics_complete_results_v3.xlsx",read_only=True)
assert len(wb.sheetnames)==62
assert all(ws.max_row>=2 for ws in wb.worksheets)
for name in ["Manuscript_COL18A1_TACE_v3.docx","Supplementary_Material_v3.docx","Cover_Letter_v3.docx"]:
    with zipfile.ZipFile(base/name) as d:
        text="".join(re.findall(r"<w:t[^>]*>(.*?)</w:t>",d.read("word/document.xml").decode()))
    assert "${" not in text
    assert "CPTAC" in text
    print(name,"characters",len(text),"bytes",(base/name).stat().st_size)
sidecar=zpath.with_suffix(".sha256").read_text(encoding="utf-8").strip()
assert sha in sidecar
print("zip_bytes",zpath.stat().st_size,"zip_sha256",sha,"files",len(names),"workbook_sheets",len(wb.sheetnames),"old_versions",0,"duplicates",0)
print("Independent final check passed")
