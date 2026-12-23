from pathlib import Path
from docx import Document
from docx.enum.text import WD_COLOR_INDEX
BASE=Path(__file__).resolve().parents[1];OUT=BASE/"JHC_final"
for name in ["Manuscript_JHC.docx","Author_Metadata_and_Declarations_JHC.docx"]:
    p=OUT/name;doc=Document(p);changed=0
    paragraphs=list(doc.paragraphs)
    for table in doc.tables:
        for row in table.rows:
            for cell in row.cells:paragraphs.extend(cell.paragraphs)
    for para in paragraphs:
        for run in para.runs:
            if run.text and set(run.text)=={"_"}:
                run.font.highlight_color=WD_COLOR_INDEX.YELLOW;changed+=1
    doc.save(p);print(name,"highlighted blank fields",changed)
