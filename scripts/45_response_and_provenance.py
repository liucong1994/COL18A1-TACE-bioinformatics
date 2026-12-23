from pathlib import Path
from datetime import datetime
import json
from docx import Document
from docx.shared import Pt,Cm
from docx.oxml.ns import qn
BASE=Path(__file__).resolve().parents[1];OUT=BASE/"JHC_final"
RS=json.loads((BASE/"results"/"JHC_final"/"resampling_sensitivity"/"COL18A1_patient_bootstrap_OOB_summary.json").read_text())
DIA=json.loads((BASE/"results"/"JHC_final"/"resampling_sensitivity"/"DIA_MS_sign_rank_sensitivity.json").read_text())
CPT=json.loads((BASE/"results"/"JHC_final"/"resampling_sensitivity"/"CPTAC_ties_permutation_sensitivity.json").read_text())
MOD=json.loads((BASE/"results"/"module_definitions.json").read_text())
def newdoc(title):
 d=Document();s=d.sections[0];s.top_margin=s.bottom_margin=s.left_margin=s.right_margin=Cm(2.54)
 for name in ["Normal","Title","Heading 1","Heading 2"]:
  st=d.styles[name];st.font.name="Times New Roman";st.font.size=Pt(11 if name=="Normal" else 14);st._element.rPr.rFonts.set(qn("w:eastAsia"),"SimSun")
 d.styles["Normal"].paragraph_format.line_spacing=1.18;d.styles["Normal"].paragraph_format.space_after=Pt(5)
 d.add_heading(title,0);return d
responses=[
("Major 1. DeLong inference on pooled cross-validation predictions","I agree. Fixed-model and independent-test-sample assumptions are not satisfied by pooled out-of-fold predictions from overlapping training sets. DeLong P values and intervals have therefore been removed from the primary inference and are retained only as clearly labelled exploratory legacy output.","Methods—Response models and internal evaluation; Results; Figure 1; Supplementary Note 5"),
("Primary replacement: complete patient-level bootstrap","Five hundred patient-bootstrap resamples were completed. Both models were fully refitted, inner tuning used five-fold patient-grouped CV, and only out-of-bootstrap patients were evaluated. Median OOB ΔAUC was %.4f (95%% percentile interval %.3f to %.3f), including the null. This remains internal variability, not external validation or equivalence testing."%(RS["delta_median"],RS["delta_percentile_2_5"],RS["delta_percentile_97_5"]),"Figure S14; complete bootstrap result CSV"),
("Major 2. 'Prespecified' versus absence of prospective registration","I removed prospective implications. The manuscript now uses 'analyst-fixed' and explicitly states that no prospective protocol or registration exists. Reviewer-driven bootstrap, overlap and sensitivity analyses are labelled post hoc. No repository timestamp is invented.","Methods—Study design; Supplementary Note 7; Analysis_Plan_and_Provenance_JHC.docx"),
("Major 3. Repeat-1 selection and 20-repeat presentation","Repeat-1 is now illustrative only. Main reporting uses the 20-repeat distribution (median and IQR) and the complete patient-bootstrap analysis. The exploratory DeLong range across repeats is disclosed without using it for inference.","Methods; Results; Figures 1 and S14"),
("Module terminology and full gene disclosure","I replaced 'composition-adjusted' with 'module-score–adjusted' because no cell-fraction deconvolution was performed. Complete endothelial, CAF, ECM, hypoxia and neutrophil gene lists are now supplied. No additional deconvolution was introduced because the question concerns module-score increment, not cell-fraction estimation.","Methods; Supplementary Note 7"),
("VIF, module correlation and M4 borderline result","VIF is now included in Table 1B. Endothelial–CAF Spearman rho=0.491 and VIF<1.63 are reported, and the M4 COL18A1 result is explicitly labelled borderline rather than independent evidence.","Table 1B; Results"),
("Published-gene-set overlap","A complete 3×5 overlap matrix was added. TFS5 shares EMCN with the endothelial module, so its apparent increment is partly non-independent of the background. No DeLong inference is used for these comparisons.","Supplementary Notes 6–7; overlap matrix CSV"),
("NRI, IDI and calibration reporting","Point estimates and intervals are now stated: continuous NRI 0.307 and IDI 0.0042 with their non-refit bootstrap intervals. Repeat-1 calibration intercepts and slopes are reported for both models and clearly labelled illustrative.","Results; Supplementary Figures S7 and S11"),
("Equivalence wording and the 0.039/0.07 arithmetic issue","I agree that the exploratory repeat-1 DeLong interval had an upper limit of 0.039, not 0.07. Nevertheless, I removed it from primary inference and make no equivalence claim. The complete patient-bootstrap interval remains compatible with small positive and negative effects.","Discussion; Response letter"),
("CPTAC nRPX ties and sensitivity","The HPA display remains the one-decimal analytic input. Twenty-five zero-difference ties were retained without imputation. A 100,000-run paired sign-flip permutation yielded P=%.1e, supporting the paired direction under a distinct sensitivity framework."%CPT["sign_flip_permutation_mean_p"],"Methods; Results; Supplementary Note 5"),
("DIA-MS direction and magnitude sensitivity","I now report the direction-only sign test (25/38 positive; P=%.3f), positive/negative absolute-rank sums (%.1f/%.1f), and the |difference|≥0.1 sensitivity analysis (n=32; P=%.3f). This transparently shows that Wilcoxon significance incorporates magnitude rather than direction alone."%(DIA["sign_test_two_sided_p"],DIA["positive_absolute_rank_sum"],DIA["negative_absolute_rank_sum"],DIA["sensitivity_wilcoxon_p"]),"Results; Supplementary Note 5"),
("GSE14520 225 versus 218","All seven excluded patients lacked HBV status, six also lacked TNM stage, and four lacked age/sex or survival fields. The exclusion audit is supplied.","Methods; exclusion-audit CSV"),
("Reporting checklists","The text now says reporting was informed by applicable STROBE, REMARK and TRIPOD+AI elements, without claiming formal full compliance. Item-level checklists are included.","Methods; Reporting_Checklist_JHC.xlsx"),
("CellPhoneDB version","CellPhoneDB v5.0.1 is an existing release line, and the release tag v5.0.1 is now stated explicitly. I did not substitute an older version.","Methods—Single-cell expression and communication"),
("Minor editorial items","The endothelial-only statement now includes the joint baseline mean AUC; 16,913 uses a thousands separator; 'expression-matched' was removed; GSE89377 group sizes and GSE149614 patient counts were added.","Methods and Results")]
d=newdoc("Response to Reviewers | COL18A1 and TACE")
d.add_paragraph("Manuscript: Stromal–vascular localization without incremental discrimination: COL18A1 and transarterial chemoembolization response in hepatocellular carcinoma")
d.add_paragraph("This document is a prepared response draft for editorial use if requested. Scientific changes are implemented in the accompanying files; author-specific administrative declarations remain blank and highlighted for verified completion.")
for title,text,loc in responses:
 d.add_heading(title,1);d.add_paragraph("Response: "+text);d.add_paragraph("Location/evidence: "+loc)
d.save(OUT/"Response_to_Reviewers_JHC.docx")
# Provenance document does not pretend to be a prospective protocol.
d=newdoc("Analysis Plan and Provenance")
d.add_paragraph("Document generated during revision: "+datetime.now().astimezone().isoformat(timespec="seconds"))
d.add_paragraph("This document records analysis provenance. It is not a prospectively registered protocol and does not establish an initial-commit timestamp. Analysis code and reproducibility files are publicly archived at https://github.com/liucong1994/COL18A1-TACE-bioinformatics; no DOI is claimed.")
d.add_heading("Analyst-fixed elements in the current analysis pipeline",1)
for x in ["Forty-five-gene collagen-family list and highest-mean-expression probe rule.","GSE89377 cirrhosis/normal and hepatitis/normal contrasts and ordered normal–hepatitis–cirrhosis analysis.","GSE104580 nonresponse-minus-response effect direction and response as the positive ROC class.","COL18A1 exclusion from modules, gene-level Z standardization and module averaging.","Nested-CV fold structure, random seeds, quality-control rules and analyst-fixed decision-curve threshold grid."]:d.add_paragraph(x)
d.add_heading("Complete module definitions",1)
for k,v in MOD.items():d.add_paragraph(k+": "+", ".join(v)+".")
d.add_heading("Explicitly post hoc reviewer-driven additions",1)
for x in ["Published ANN4/SVM10/TFS5 gene-list re-evaluation and overlap audit.","Five hundred complete patient-bootstrap OOB refits.","CPTAC tie audit and sign-flip permutation sensitivity.","DIA-MS sign-test, rank-sum and small-difference sensitivity analyses.","Terminology and reporting changes implemented during revision."]:d.add_paragraph(x)
d.add_paragraph("Interpretation remains restricted to public-data association, internal variability and evidence boundaries. No prospective or external-validation claim is made.")
d.save(OUT/"Analysis_Plan_and_Provenance_JHC.docx")
print("Response letter and analysis provenance created")
