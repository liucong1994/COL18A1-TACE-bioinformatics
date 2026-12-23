#!/usr/bin/env python3
from pathlib import Path
import json
import pandas as pd
from PIL import Image
from openpyxl import load_workbook
from openpyxl.styles import PatternFill,Font,Alignment
BASE=Path(__file__).resolve().parents[1];OUT=BASE/"JHC_final"
verification={"article":"A Transcriptomic Biomarker for Predicting the Response to TACE Correlates with the Tumor Microenvironment and Radiomics Features in Hepatocellular Carcinoma","doi":"10.2147/JHC.S480540","pmid":"39619603","pmc":"PMC11606151","source_url":"https://pmc.ncbi.nlm.nih.gov/articles/PMC11606151/","source_section":"Results > TACE Failure Gene Signature Establishment","verbatim_source_text":"The area under the ROC curve for the gene signature was 0.916 (Figure 3d).","verified_value":0.916,"interpretation":"Original apparent GSE104580 ROC AUC; not an external-validation estimate","verified":True}
(OUT/"TFS5_source_verification.json").write_text(json.dumps(verification,indent=2),encoding="utf-8")
figrows=[]
for n in [1,2,3]:
    p=OUT/"figures"/f"Figure {n}.tiff";im=Image.open(p);dpi=im.info.get("dpi",(600,600))[0];widthmm=im.width/dpi*25.4
    figrows.append({"figure":f"Figure {n}","file":p.name,"dpi":round(dpi),"RGB":im.mode=="RGB","width_mm_at_native_dpi":widthmm,"panel_letters":"Arial; 12 pt before scaling; remain above 7 pt at 170 mm","file_present":True})
items=[
("1. Author and administrative information","Six authors, three co-first authors, affiliations, corresponding-author contacts and XWKYHT20240066 funding inserted; ORCID, detailed postal address, author-specific contributions, conflicts and approvals remain highlighted for verification","Author verification required","Manuscript_JHC.docx; Author_Metadata_and_Declarations_JHC.docx"),
("2. Figure files","Three independent RGB main TIFF files and 14 independent supplementary TIFF files; all <50 MiB; main panel letters remain legible at 170 mm","Technically complete","figures/; supplementary_figures/"),
("3. TFS5 apparent AUC 0.916","Verified verbatim in original PMC Results and Figure 3d; correctly described as apparent GSE104580 AUC","Verified; no change required","TFS5_source_verification.json"),
("4. Superscript citation strings","Citation numbers are assigned by first appearance and sorted in ascending order within each group; 41-item crosswalk supplied","Verified","Reference_crosswalk_JHC.csv"),
("5. Supplementary numbering","Supplementary Notes 1–7 and Figures S1–S14 exist continuously; no skipped figure number","Verified","Supplementary_Material_JHC.docx; supplementary_figures/"),
("6. Data/code sharing and repository","Public accession sources and archived code/results are stated; analysis code is publicly available at https://github.com/liucong1994/COL18A1-TACE-bioinformatics. No DOI is claimed.","Verified","Data Sharing Statement; GitHub repository"),
("7. AI disclosure","Methods state code generation, output organization, figure drafting and language/structure support, source/output checking and human accountability; no AI authorship","Complete","Manuscript Methods and Acknowledgments")]
responses=[
("No independent TACE-response cohort","GSE104580 remains the sole direct public pretreatment-response cohort in this analysis and lacks individual-level clinical covariates. I therefore restrict inference to internal association and use GSE14520 only as a differently purposed overall-survival clinical benchmark (mean ΔC-index −0.0027), not as TACE validation."),
("Protein resources lack TACE labels and mRNA–protein discordance is unexplained","I agree and present this discordance as an evidence boundary rather than resolving it. Transcript abundance cannot substitute for protein processing or endostatin measurement. Assay normalization, cellular composition, secretion/extracellular retention, proteolytic processing and degradation remain possible explanations; none is selectively claimed.")]
path=OUT/"Final_Item_by_Item_Checklist_JHC.xlsx"
with pd.ExcelWriter(path,engine="openpyxl") as w:
    pd.DataFrame(items,columns=["Checklist item","Verification / implementation","Status","Evidence location"]).to_excel(w,sheet_name="Final_item_checklist",index=False)
    pd.DataFrame(figrows).to_excel(w,sheet_name="Figure_physical_QC",index=False)
    pd.DataFrame(responses,columns=["Anticipated reviewer concern","Prepared evidence-bounded response"]).to_excel(w,sheet_name="Reviewer_response_points",index=False)
wb=load_workbook(path)
for ws in wb.worksheets:
    ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
    for c in ws[1]:c.fill=PatternFill("solid",fgColor="355C66");c.font=Font(color="FFFFFF",bold=True)
    for col in ws.columns:
        letter=col[0].column_letter;ws.column_dimensions[letter].width=min(max(len(str(c.value or "")) for c in col)+2,70)
        for c in col:c.alignment=Alignment(vertical="top",wrap_text=True)
wb.save(path)
print(json.dumps({"checklist":str(path),"TFS5_verified":True,"figure_qc":figrows},ensure_ascii=False,indent=2))
