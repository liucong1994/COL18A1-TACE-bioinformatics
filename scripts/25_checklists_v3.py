#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import PatternFill,Font,Alignment
BASE=Path(__file__).resolve().parents[1]; OUT=BASE/"submission_support"; OUT.mkdir(exist_ok=True)
strobe=[
("Title and abstract","Indicate the study design and summarize the work","Title page and structured abstract"),
("Background/rationale","Explain the scientific background and rationale","Introduction, paragraphs 1–4"),
("Objectives","State objectives and hypotheses","Introduction, final paragraph"),
("Study design","Present key design elements","Methods—Study design and reporting"),
("Setting","Describe data sources and context","Methods—Data sources and roles"),
("Participants","Describe selection, inclusion and sample accounting","Methods—Data sources; Table 1"),
("Variables","Define outcomes, exposures and covariates","Methods—Microarray, modules, TCGA and GSE14520"),
("Data sources/measurement","Give sources and measurement methods","Methods—Microarray preprocessing; Single-cell analysis"),
("Bias","Describe efforts to address bias","Methods—Probe rules; Module adjustment; Independent coherence"),
("Study size","Explain available sample sizes","Table 1; Results—Cohort composition"),
("Quantitative variables","Explain handling of continuous variables","Methods—Module models; Cox; GSEA"),
("Statistical methods","Describe statistical methods and correction","Methods—All statistical subsections"),
("Participants/results","Report sample numbers at each stage","Results—Cohort composition and single-cell extension"),
("Descriptive data","Summarize datasets and measurements","Table 1; Supplementary results workbook"),
("Outcome data","Report association and survival outcomes","Results—TACE association; TCGA and GSE14520"),
("Main results","Give unadjusted and adjusted estimates with CI","Results—COL18A1 association; Figure 3"),
("Other analyses","Report sensitivity and subgroup analyses","Results—Single-cell, independent coherence and supplementary analyses"),
("Key results","Summarize key results with reference to objectives","Discussion, first paragraph"),
("Limitations","Discuss limitations and potential bias","Discussion—Limitations"),
("Interpretation","Give a cautious overall interpretation","Discussion and Conclusions"),
("Generalizability","Discuss generalizability","Discussion—Limitations and next evidence threshold"),
("Funding","Report funding source","Declarations; requires author verification")]
remark=[
("Hypothesis","State a focused marker hypothesis","Introduction, final paragraph"),
("Population","Describe the population and data provenance","Methods—Data sources and roles"),
("Specimens","Describe specimen characteristics and handling","Public repository descriptions; Methods"),
("Assay methods","Describe platforms and computational processing","Methods—Microarray and single-cell analysis"),
("Study design","Define endpoints and prespecified analyses","Methods—Study design; Data sources; Statistics"),
("Analysis","Describe statistical analysis and multiplicity control","Methods—Dual BH correction; Internal validation; Cox"),
("Results","Report effect estimates and uncertainty","Results; Figures 2–6; Results workbook"),
("Discussion","Discuss strengths, limitations and future validation","Discussion"),
("Data availability","Provide data and code access","Declarations—Data and code availability")]
tripod=[
("Title","1","Exploratory COL18A1 association study; no claim of a developed clinical prediction model"),
("Abstract","2","Structured abstract with public-data design, missing clinical covariates and exploratory discrimination"),
("Background","3a–c","Introduction: TACE context, repeated GSE104580 modeling, intended research purpose; sociodemographic inequalities cannot be evaluated"),
("Objectives","4","Introduction final paragraph: association, context, localization and public protein evidence"),
("Data","5a–b","Methods—Data sources and roles; accession provenance supplied, accrual dates unavailable in public records"),
("Participants","6a–c","Methods—Data sources; public eligibility metadata and treatment labels are limited"),
("Data preparation","7","Methods—Microarray and single-cell preprocessing, fixed probe and QC rules"),
("Outcome","8a–c","GSE104580 submitter response labels; no independent radiologic re-adjudication or assessor blinding information"),
("Predictors","9a–c","Fixed collagen list, modules and probe rules; no outcome assessor information available"),
("Sample size","10","All eligible public samples; no formal sample-size calculation; small cohorts explicitly acknowledged"),
("Missing data","11","Clinical availability Table 1 and Ishak missingness (42.9%); no imputation"),
("Analytical methods","12a–g","Empirical-Bayes inference, composition models, repeated nested CV, ΔAUC/DeLong/NRI/IDI, calibration, exploratory DCA, clinical-context ΔC-index and bootstrap"),
("Class imbalance","13","No imbalance correction or recalibration was applied"),
("Fairness","14","Not evaluable because individual sociodemographic data are unavailable; not interpreted as fairness evidence"),
("Model output","15","OOF probabilities and threshold-0.5 metrics are descriptive only, not a clinical output"),
("Training versus evaluation","16","Internal nested CV only; no independent TACE evaluation cohort"),
("Ethical approval","17","Public de-identified data; institutional requirements must be confirmed before submission"),
("Funding","18a","Xuzhou Municipal Health Commission Science and Technology Project (General Project XWKYHT20240066)"),
("Conflicts of interest","18b","Research team must declare conflicts"),
("Protocol","18c","No formal prospective protocol was prepared"),
("Registration","18d","The analysis was not registered"),
("Data sharing","18e","Declarations—Data availability; accession and public-image/protein URLs"),
("Code sharing","18f","Declarations—Code availability; scripts, seeds, versions and verification records"),
("Patient and public involvement","19","No patient or public involvement"),
("Participants/results","20a–c","Cohort flow and Table 1 clinical availability; missing data are not replaced"),
("Model development participants","21","147 samples (81 responders/66 nonresponders), with analysis-specific n reported"),
("Model specification","22","Composition-model coefficients, fixed predictors and complete code supplied; no clinical model proposed"),
("Model performance","23","AUC with CI, repeated nested CV, ΔAUC/DeLong/NRI/IDI, calibration and exploratory DCA; GSE14520 ΔC-index for OS only; no external performance claim"),
("Model updating","24","No recalibration or model updating was performed"),
("Discussion","25","Interpretation is limited to association, biological context and hypothesis generation"),
("Limitations","26","Single TACE cohort, unavailable clinical covariates, protein discordance, missing Ishak and single-cell limits"),
("Implications","27","Independent pretreatment-tissue replication, clinical covariates, endostatin and functional testing required")]
submission=[
("Scientific manuscript","Complete English IMRaD manuscript with figures and references","Ready in manuscript file"),
("Supplementary material","Feasibility notes, methods and supplementary figures","Ready in supplementary file"),
("Figures","PDF/SVG plus 400-dpi PNG and 600-dpi TIFF","Ready in figure directory"),
("Result tables","Complete machine-readable tables and workbook","Ready in results directory"),
("Data/code availability","URLs, file hashes, scripts, gene lists and software versions","Public code: https://github.com/liucong1994/COL18A1-TACE-bioinformatics"),
("Authors and affiliations","Hui Zhang, Jianyu Wang and Long Liu as co-first authors; Xiaoyang Xu; Chen Zhao; Lei Yuan as corresponding author; Department of Interventional Radiology, Xuzhou Cancer Hospital","Completed from author-supplied information; official English postal details require verification"),
("Author approval","All authors approve manuscript and submission","Research team must confirm"),
("Funding and conflicts","Funding XWKYHT20240066 inserted; conflicts and author-specific contributions require team verification","Partially completed"),
("Target journal","Journal-specific formatting, word limits and article charges","Must be checked against selected journal"),
("Administrative declarations","Ethics wording, ORCID, cover-letter signature and submission metadata","Must be confirmed by the research team")]
with pd.ExcelWriter(OUT/"Reporting_Checklist_v3.xlsx",engine="openpyxl") as w:
    pd.DataFrame(strobe,columns=["STROBE item","Requirement","Manuscript location"]).to_excel(w,sheet_name="STROBE",index=False)
    pd.DataFrame(remark,columns=["REMARK domain","Requirement","Manuscript location"]).to_excel(w,sheet_name="REMARK",index=False)
    pd.DataFrame(tripod,columns=["TRIPOD+AI section","Item","Manuscript implementation / limitation"]).to_excel(w,sheet_name="TRIPOD+AI",index=False)
    pd.DataFrame(submission,columns=["Submission item","Content","Status/action"]).to_excel(w,sheet_name="Submission_checklist",index=False)
wb=load_workbook(OUT/"Reporting_Checklist_v3.xlsx")
for ws in wb.worksheets:
    ws.freeze_panes="A2"; ws.auto_filter.ref=ws.dimensions
    for c in ws[1]: c.fill=PatternFill("solid",fgColor="355C66"); c.font=Font(color="FFFFFF",bold=True)
    ws.column_dimensions["A"].width=28; ws.column_dimensions["B"].width=65; ws.column_dimensions["C"].width=65
    for row in ws.iter_rows():
        for c in row: c.alignment=Alignment(vertical="top",wrap_text=True)
wb.save(OUT/"Reporting_Checklist_v3.xlsx")
print("Reporting checklist created")
