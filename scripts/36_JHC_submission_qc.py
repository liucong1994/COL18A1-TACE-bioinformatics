#!/usr/bin/env python3
"""JHC-specific reporting, figure, submission and author-action workbooks."""
from pathlib import Path
import json,shutil
import pandas as pd
from PIL import Image
from openpyxl import load_workbook
from openpyxl.styles import PatternFill,Font,Alignment
BASE=Path(__file__).resolve().parents[1];OUT=BASE/"JHC_final"
qc=json.loads((OUT/"Manuscript_format_and_word_count.json").read_text())
# Preserve the verified STROBE/REMARK/TRIPOD sheets and add target-journal checks.
reporting=OUT/"Reporting_Checklist_JHC.xlsx"
shutil.copyfile(BASE/"submission_support"/"Reporting_Checklist_v3.xlsx",reporting)
jhc=[
("Article type","Original Research; JHC has no Brief Report category","Met","Title page"),
("Structured abstract","Original Research requires structured abstract; <=300 words",f"Met: {qc['abstract_words']} words","Abstract"),
("Keywords","3–6 keywords","Met: 6 keywords","Title page"),
("Plain-language summary","Optional; <=250 words and distinct from abstract",f"Provided: {qc['plain_language_summary_words']} words; no unexplained abbreviations","After Abstract"),
("Formatting","Microsoft Word, double spacing, 3-cm margins, page and line numbers, American English","Met","Entire manuscript"),
("Main-text length","No fixed journal maximum; modification target <=5000 words",f"Met: {qc['main_text_words_including_methods_and_figure_table_labels']} words by generator count","Introduction–Conclusions"),
("Display items","Modification target: 3 figures + 1 table","Met","Main display files"),
("Figures","Separate files; one per figure; English; Arial; multipart labels; RGB; <50 MB","Met","Figure 1–3 TIFF/PNG"),
("Figure resolution","Color/combination images: 600 dpi TIFF; separate 400-dpi PNG copies","Met","Figure QC workbook"),
("Tables","Editable, not images; legends above tables","Met: one multipart editable Word table","Table 1"),
("References","Sequential superscript Arabic numerals after punctuation; no Word footnotes; numerical list",f"Met: {qc['references_cited']} cited references","References"),
("Declarations","Ethics, consent, data sharing, funding, disclosure and author contributions","Scientific statements complete; author-specific items require verification","Declarations"),
("Data sharing","Public accession links and archived code/results","Met","Data Sharing Statement"),
("AI use","No AI authorship; authors responsible; assistance disclosed","Met; final author approval required","Methods and Acknowledgments"),
("Third-party images","HPA v26 attribution, specific URL and CC BY 4.0; ProteinTalks numerical data only","Met","Figure 3 legend"),
("Clinical-trial registration","Not a clinical trial","Not applicable","Study design"),
("Preprint","Disclose if posted","Author verification required","Cover letter"),
("Manuscript ID","Not assigned before submission","Rename later only if editorial office requests","File naming")]
with pd.ExcelWriter(reporting,engine="openpyxl",mode="a",if_sheet_exists="replace") as w:
    pd.DataFrame(jhc,columns=["JHC requirement","Official/modified requirement","Status","Location/action"]).to_excel(w,sheet_name="JHC_Target",index=False)
# Standalone submission guide.
mods=[
("Title–data alignment","Title narrowed to COL18A1-specific stromal–vascular localization without incremental discrimination; no class-wide biomarker claim","Completed"),
("Same-cohort gene-set evidence","Retained in Supplementary Note 6/Table and Figure S13 as optimistic internal upper bounds, not comparative evidence","Completed"),
("ΔAUC consistency","0.004676 and DeLong P=0.789 use identical repeat-1 predictions; 0.002535 is the 20-repeat mean; baseline is endothelial–CAF throughout","Completed"),
("Figure 1 print legibility","Main Figure 1 reduced to A–D; gene-set benchmark moved to Figure S13","Completed"),
("Plain Language Summary","Rewritten without unexplained abbreviations and limited to <=250 words","Completed"),
("Reference crosswalk",f"{qc['references_cited']} references assigned automatically by first appearance; old-to-new number crosswalk supplied for verification","Completed"),
("CPTAC precision","HPA v26 display is the analytic input; one decimal place; higher precision not reconstructed or imputed","Completed"),
("Third-round ΔAUC presentation","Abstract leads with 20-repeat mean 0.0025 and labels repeat-1 DeLong CI/P explicitly; earlier 0.003 is documented as rounding of 0.002534605","Completed"),
("Citation allocation","Collagen heterogeneity, COL18A1 precursor biology and transcript/protein processing split into separate statements with targeted citations","Completed"),
("Prior published models","Original ANN/SVM/TFS AUC values stated with a non-disputing interpretation of same-cohort internal performance","Completed"),
("Molecular-baseline interpretation","Two six-gene module scores identified as a joint tissue-composition model; existing endothelial-only nested-CV AUC supplied","Completed"),
("Brier and cell-expression reporting","Brier values moved to supplement; malignant-cell mean expression and positivity retained in main Results","Completed"),
("Ishak abstract reporting","rho=0.010 and 42.9% missingness included in the abstract","Completed"),
("Excessive length","Original Research; 1851-word generator-counted main text; design/secondary analyses moved to supplement","Completed"),
("Only four main display items","Three separate main figures plus one editable multipart table","Completed"),
("Protein layer must be a main figure","Figure 3 combines HPA IHC, 38-pair DIA-MS, CPTAC and paired effect estimates","Completed"),
("JHC-specific cover letter","Positions prior JHC TACE work as context without disputing reported performance","Completed"),
("Reviewer selection","Three independent-field suggestions; no authors of re-evaluated GSE104580 papers; author conflict check still required","Action required"),
("Authorship trust","Qualified clinical/pathology collaboration may be added only if all ICMJE/JHC criteria are met; no honorary authorship","Author decision required"),
("Administrative declarations","Six authors, three equal first authors, corresponding-author contacts and XWKYHT20240066 funding have been inserted. ORCID, detailed postal address, author-specific contributions, competing interests and all-author approval still require verification","Author verification required"),
("Public code repository","Analysis code and reproducibility files are available at https://github.com/liucong1994/COL18A1-TACE-bioinformatics","Completed")]
files=[
("Manuscript_JHC.docx","Main manuscript","Upload as Microsoft Word manuscript"),
("Cover_Letter_JHC.docx","Cover letter","Upload as cover letter after author verification"),
("Supplementary_Material_JHC.docx","Supplementary document","Upload as supplementary material"),
("Figure 1.tiff","Main Figure 1","Upload separately; RGB 600-dpi TIFF"),
("Figure 2.tiff","Main Figure 2","Upload separately; RGB 600-dpi TIFF"),
("Figure 3.tiff","Main Figure 3","Upload separately; RGB 600-dpi TIFF; HPA attribution in legend"),
("COL18A1_JHC_complete_results.xlsx","Complete results","Supplementary machine-readable workbook"),
("Reporting_Checklist_JHC.xlsx","Reporting checklist","Supporting/reporting file"),
("Suggested_Reviewers_JHC.docx","Reviewer suggestions","Use for submission fields after conflict screening; not necessarily uploaded"),
("Author_Metadata_and_Declarations_JHC.docx","Author action form","Do not upload as scientific supplement; use to finalize declarations"),
("Final_Item_by_Item_Checklist_JHC.xlsx","Final item-by-item verification","Use for final administrative and technical sign-off"),
("TFS5_source_verification.json","Original-value evidence","Verification record; no separate journal upload required"),
("Response_to_Reviewers_JHC.docx","Prepared point-by-point response","Use if the editor requests a response; not required for initial submission"),
("Analysis_Plan_and_Provenance_JHC.docx","Analysis provenance","Supplementary/reproducibility record; not a prospective protocol"),
("Figure 1.png / Figure 2.png / Figure 3.png","PNG alternatives","Optional accepted-format alternatives to TIFF")]
alt=[
("Figure 1","Six-panel figure showing lower COL18A1 in TACE nonresponders, attenuation after molecular-context adjustment, nonsignificant DeLong increment, null-spanning incremental metrics, and common-framework evaluation of three published gene sets."),
("Figure 2","Single-cell maps and patient-level summaries showing heterogeneous COL18A1 expression concentrated in CAF and tumor-endothelial compartments, with candidate bidirectional COL18A1–integrin communication."),
("Figure 3","Public IHC images and classifications together with DIA-MS and CPTAC analyses showing higher COL18A1 protein abundance in HCC tumor tissue despite lower tumor mRNA.")]
figqc=[]
for n in [1,2,3]:
    for ext,dpi_target in [("tiff",600),("png",400)]:
        p=OUT/"figures"/f"Figure {n}.{ext}";im=Image.open(p);dpi=im.info.get("dpi",(0,0))
        figqc.append({"File":p.name,"Width_px":im.width,"Height_px":im.height,"Mode":im.mode,"DPI_x":round(dpi[0]),"DPI_y":round(dpi[1]),"MiB":p.stat().st_size/1048576,"Accepted_format":ext in ["tiff","png"],"Under_50MiB":p.stat().st_size<50*1048576,"RGB_no_transparency":im.mode=="RGB","Result":"PASS" if im.mode=="RGB" and p.stat().st_size<50*1048576 and round(dpi[0])>=dpi_target else "REVIEW"})
with pd.ExcelWriter(OUT/"Submission_Guide_and_Figure_QC_JHC.xlsx",engine="openpyxl") as w:
    pd.DataFrame(mods,columns=["Modification item","Implementation","Status"]).to_excel(w,sheet_name="Modification_response",index=False)
    pd.DataFrame(files,columns=["File","Upload category","Action/note"]).to_excel(w,sheet_name="Submission_file_map",index=False)
    pd.DataFrame(figqc).to_excel(w,sheet_name="Figure_QC",index=False)
    pd.DataFrame(alt,columns=["Figure","Author-written alternative text"]).to_excel(w,sheet_name="Figure_alt_text",index=False)
    pd.DataFrame([{"Official source":"JHC manuscript structure","URL":"https://www.dovepress.com/author-guidelines/manuscript-structure","Accessed":"2026-12-22"},{"Official source":"Manuscript preparation","URL":"https://www.dovepress.com/author-guidelines/manuscript-preparation","Accessed":"2026-12-22"},{"Official source":"Figures and tables","URL":"https://www.dovepress.com/author-guidelines/figures-tables","Accessed":"2026-12-22"},{"Official source":"Reference style","URL":"https://www.dovepress.com/author-guidelines/reference-stylesheet","Accessed":"2026-12-22"},{"Official source":"HPA license","URL":"https://www.proteinatlas.org/about/licence","Accessed":"2026-12-22"}]).to_excel(w,sheet_name="Official_sources",index=False)
for path in [reporting,OUT/"Submission_Guide_and_Figure_QC_JHC.xlsx"]:
    wb=load_workbook(path)
    for ws in wb.worksheets:
        ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
        for c in ws[1]:c.fill=PatternFill("solid",fgColor="355C66");c.font=Font(color="FFFFFF",bold=True)
        for col in ws.columns:
            letter=col[0].column_letter;width=min(max(len(str(c.value or "")) for c in col[:100])+2,65);ws.column_dimensions[letter].width=max(12,width)
            for c in col[:100]:c.alignment=Alignment(vertical="top",wrap_text=True)
    wb.save(path)
print(json.dumps({"reporting_checklist":str(reporting),"figure_qc":figqc,"manuscript_qc":qc},ensure_ascii=False,indent=2))
