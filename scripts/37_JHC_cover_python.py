from pathlib import Path
import json
from docx import Document
from docx.shared import Pt,Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH,WD_COLOR_INDEX
from docx.oxml.ns import qn
BASE=Path(__file__).resolve().parents[1];OUT=BASE/"JHC_final"
M=json.loads((BASE/"results"/"manuscript_metrics.json").read_text())
RS=json.loads((BASE/"results"/"JHC_final"/"resampling_sensitivity"/"COL18A1_patient_bootstrap_OOB_summary.json").read_text())
S=json.loads((BASE/"results"/"JHC_final"/"published_signature_reevaluation"/"Published_signature_reevaluation_summary.json").read_text())["signatures"]
doc=Document();sec=doc.sections[0];sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Cm(2.54)
styles=doc.styles
for name in ["Normal","Title","Heading 1"]:
    st=styles[name];st.font.name="Times New Roman";st.font.size=Pt(11 if name=="Normal" else 14);st._element.rPr.rFonts.set(qn("w:eastAsia"),"SimSun"
    )
styles["Normal"].paragraph_format.line_spacing=1.18;styles["Normal"].paragraph_format.space_after=Pt(5)
header=sec.header.paragraphs[0];header.text="Journal of Hepatocellular Carcinoma | Cover Letter";header.alignment=WD_ALIGN_PARAGRAPH.CENTER
for r in header.runs:r.font.size=Pt(8);r.font.color.rgb=None
title="Stromal–vascular localization without incremental discrimination: COL18A1 and transarterial chemoembolization response in hepatocellular carcinoma"
doc.add_heading("Cover Letter",level=1)
paras=[
"Dear Editor of the Journal of Hepatocellular Carcinoma,",
f"We submit “{title}” as Original Research. Your journal has published GSE104580-derived work, including the five-gene TACE failure signature, as well as related TACE prognostic and refractoriness studies. We do not dispute their reported performance. Instead, we examine where transcript-level signals retain internal association, whether they add information beyond molecular context, and where RNA evidence stops short of clinical or protein-level support.",
f"COL18A1 was lower in TACE nonresponders, but its response association attenuated after endothelial–CAF module-score adjustment. The 20-repeat mean ΔAUC was {M['increment']['delta_auc']:.4f}, and complete patient-bootstrap out-of-bootstrap median ΔAUC was {RS['delta_median']:.4f} (95% percentile interval {RS['delta_percentile_2_5']:.3f} to {RS['delta_percentile_97_5']:.3f}), including the null. COL18A1 also did not improve overall-survival discrimination beyond clinical covariates in GSE14520 (mean ΔC-index {M['v3']['gse14520_clinical']['delta_C_mean']:.4f}).",
f"Supplementary analyses of ANN4, SVM10 and TFS5 are included only to illustrate the limits of same-cohort internal benchmarks. Apparent increments are treated as optimistic upper bounds because all lists were derived from GSE104580; they are not used for comparative claims or to generalize the COL18A1 result.",
"A further strength is direct protein-level evaluation. Public IHC establishes detectability, while DIA-MS and independent CPTAC-LIHC both show higher tumor protein despite lower tumor mRNA. This reproducible layer-specific discordance shifts the paper away from a biomarker performance claim toward a transparent evaluation of biological context and evidence boundaries.",
"Calibration and decision curves are explicitly internal diagnostics. No independent TACE validation, clinical utility, causal mechanism or new experimental data are claimed. Kimi (Moonshot AI) assisted with code generation, output organization, figure drafting and language/structure; this is disclosed in the manuscript. No AI tool is an author. The named authors remain responsible for independent review, originality, validity and integrity."
]
for t in paras:doc.add_paragraph(t)
doc.add_paragraph("Corresponding author: Lei Yuan\nDepartment of Interventional Radiology, Xuzhou Cancer Hospital, Xuzhou, Jiangsu Province, China\nEmail: yuanlei83@163.com\nTelephone: +86 18796282276")
doc.add_paragraph("Analysis code: https://github.com/liucong1994/COL18A1-TACE-bioinformatics")
doc.add_paragraph("Sincerely,")
doc.add_paragraph("Lei Yuan")
doc.save(OUT/"Cover_Letter_JHC.docx")
print(OUT/"Cover_Letter_JHC.docx")
