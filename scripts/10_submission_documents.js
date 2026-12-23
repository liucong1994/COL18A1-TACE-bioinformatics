import fs from "node:fs";
import path from "node:path";
import {AlignmentType,Document,Footer,Header,HeadingLevel,HighlightColor,ImageRun,Packer,PageNumber,Paragraph,ShadingType,Table,TableCell,TableRow,TextRun,WidthType} from "docx";
const base=path.dirname(process.argv[2]);
const suffix=path.basename(process.argv[2]).includes("_v2")?"_v2":"";
function makeDoc(title,children){return new Document({sections:[{properties:{page:{margin:{top:1260,right:1260,bottom:1260,left:1260}}},headers:{default:new Header({children:[new Paragraph({alignment:AlignmentType.CENTER,children:[new TextRun({text:title,font:"Times New Roman",size:17,color:"355C66"})]})]})},footers:{default:new Footer({children:[new Paragraph({alignment:AlignmentType.CENTER,children:[new TextRun({children:[PageNumber.CURRENT],font:"Times New Roman",size:18})]})]})},children}]});}
const p=(t,o={})=>{const n={...o}; const custom=n.children; delete n.children; if(n.highlight){delete n.highlight; n.shading={type:"clear",fill:"FFF2CC"};} return new Paragraph({spacing:{after:130,line:300},...n,children:custom||[new TextRun({text:t,font:"Times New Roman",size:21,...n})]});};
const h=(t,l=1)=>p(t,{heading:l===1?HeadingLevel.HEADING_1:HeadingLevel.HEADING_2,bold:true,size:l===1?28:24,spacing:{before:240,after:120}});
const img=(file,width=610)=>{const data=fs.readFileSync(path.join(base,"figures",file));const ratio=data.readUInt32BE(20)/data.readUInt32BE(16);const w=Math.round(Math.min(width,650/ratio));return p("",{children:[new ImageRun({type:"png",data,transformation:{width:w,height:Math.round(w*ratio)}})],alignment:AlignmentType.CENTER});};
const note=(t)=>p(t,{color:"9C0006",highlight:HighlightColor.YELLOW});
const cell=(t,w,head=false)=>new TableCell({width:{size:w,type:WidthType.DXA},margins:{top:70,bottom:70,left:90,right:90},shading:{type:ShadingType.CLEAR,fill:head?"EAF1F3":"FFFFFF"},children:[p(t,{size:17})]});
const tab=(heads,rows,widths)=>new Table({width:{size:widths.reduce((a,b)=>a+b,0),type:WidthType.DXA},columnWidths:widths,rows:[new TableRow({tableHeader:true,children:heads.map((x,i)=>cell(x,widths[i],true))}),...rows.map(r=>new TableRow({children:r.map((x,i)=>cell(x,widths[i]))}))]});

const cover=[
 h("Cover letter",1),
 p("Dear Editor,"),
 p("We are pleased to submit the manuscript entitled “Stromal–vascular expression phenotype of collagen XVIII (COL18A1) in hepatocellular carcinoma: an exploratory analysis of transarterial chemoembolization response association and multi-cohort context” for consideration as an original research article."),
 p("GSE104580 has already been repeatedly modeled, including artificial-neural-network and support-vector approaches. This manuscript therefore does not enter a performance contest or claim first use of this dataset. Its purpose is to examine collagen-family context, CAF/TEC expression, candidate communication, public protein evidence and explicit negative controls using a fixed gene list, empirical-Bayes inference, patient-aware single-cell analysis and repeated nested cross-validation."),
 p("Lower pretreatment COL18A1 is associated with TACE non-response, but it offers no clear incremental discrimination over an endothelial–CAF background. Public HCC IHC supports protein detectability, whereas paired DIA-MS shows a direction discordant with mRNA. We also disclose that individual clinical covariates are unavailable, report null incremental NRI/IDI intervals and retain unstable virtual-knockout findings. These safeguards make the work a transparent hypothesis-generating study."),
 p("The manuscript is entirely a public-data reanalysis and contains no institutional clinical or experimental data. Public-data sources, accession numbers, code, processed results, fixed gene lists and software versions are supplied with the submission. I believe this work will interest readers studying HCC microenvironment biology, collagen remodeling and locoregional-treatment response."),
 note("Before submission, the research team must confirm authorship, affiliations, funding, conflicts of interest, author approval and compliance with the target journal’s instructions. No such administrative information has been invented."),
 p("Sincerely,"),p("The research team")
];
fs.writeFileSync(path.join(base,`Cover_Letter${suffix}.docx`),await Packer.toBuffer(makeDoc("COL18A1 manuscript | Cover letter",cover)));

const supp=[
 h("Supplementary Material",1),
 p("Manuscript: Stromal–vascular expression phenotype of collagen XVIII (COL18A1) in hepatocellular carcinoma: an exploratory analysis of transarterial chemoembolization response association and multi-cohort context."),
 h("Supplementary Note 1. MR and spatial feasibility stop rules",2),
 p("The prespecified MR exposure was liver COL18A1 expression supported by a strong tissue-relevant cis-eQTL. COL18A1 was absent from the GTEx v8 liver significant-eGene list, and the single-tissue query returned no significant cis-eQTL. No valid instrument was therefore available; MR and colocalization were not run. Relaxing the instrument threshold would have produced weak, post hoc evidence."),
 p("GSE156626 was inspected as a potential spatial resource. Its 96-target ROI panel did not contain COL18A1 and lacked sufficient CAF markers, so it could not answer CAF–TEC COL18A1 colocalization. A second public HCC spatial resource yielded file metadata but not an accessible expression/spot-coordinate matrix. Neither published images nor simulated coordinates were substituted for actual spatial data."),
 h("Supplementary Note 2. Reporting and interpretation controls",2),
 p("The work follows applicable STROBE, REMARK and TRIPOD+AI principles: dataset-specific scientific questions, fixed candidate genes, documented probe selection, sample accounting, explicit negative controls, complete effect estimates, patient-aware single-cell analysis, internal-validation limits and data/code availability. The mappings are provided in Reporting_Checklist_v2.xlsx. The analysis was not registered and no formal prospective protocol was prepared."),
 p("The terms association and coherence are used instead of clinical utility claims. TCGA and GSE14520 are not TACE-validation cohorts. Cells are not independent patients. CellPhoneDB direction is annotation-defined, and transcript co-expression is not proof of protein interaction. Nested cross-validation is not independent external validation. Virtual-knockout results are exploratory because of low cross-seed stability."),
 h("Supplementary Note 3. Software, seeds and reproducibility",2),
 p("Core analyses used Python 3.12 with NumPy, pandas, SciPy, scikit-learn, statsmodels, Matplotlib and Seaborn. CellPhoneDB version 5.0.1 used 1,000 permutations, expression threshold 0.10 and debug_seed 20261219. scTenifoldpy 0.5.1 implemented scTenifoldKnk with 10 bootstrap networks and five random seeds (42, 2026, 1219, 125449 and 1801). gseapy 1.3.2 performed Hallmark preranked analysis with 1,000 gene-set permutations and seed 42. PCA/t-SNE used 2,000 highly variable genes, 50 components, perplexity 30, 1,000 iterations and seed 42."),
 p("The archive contains fixed gene lists, module definitions, download URLs, SHA256 values, result tables, figure source code and verification records. Raw public data are available from the listed repositories and are not presented as newly generated experimental data."),
 p("Supplementary Table S1. Public datasets, sample composition and noninterchangeable analytical roles.",{keepNext:true}),
 tab(["Dataset","Content","Prespecified role"],[["GSE89377","107 liver specimens","Fibrosis-associated collagen remodeling"],["GSE104580","147 pretreatment HCC tumors","TACE-response association"],["GSE125449 Set 2","4,729 cells; 3 HCC + 4 iCCA","Cellular localization and communication"],["GSE149614","16,913 primary-tumor cells after QC; 10 patients","Patient-level single-cell extension"],["TCGA-LIHC","371 tumors + 50 normal tissues","Biological support; Ishak negative control"],["GSE14520","225 HCC tumors","Independent biological coherence; no TACE labels"]],[1700,3300,3000]),
 h("Supplementary Note 4. Reviewer-driven statistical and protein additions",2),
 p("Differential expression was re-evaluated using an empirical-Bayes moderated t-statistic implemented with limma's two-group fitFDist moment estimator. Ordinary Welch results remain available as sensitivity analyses. Clinical covariates were not inferred: all individual-level clinical fields except TACE response are missing in GSE104580. ΔAUC, continuous NRI and IDI are reported only over an explicitly nonclinical endothelial–CAF baseline."),
 p("Public protein evaluation used HPA030933 IHC with patient-level deduplication and 38 paired HCC DIA-MS samples. All eight HCC IHC samples had high/medium staining, whereas the median paired DIA-MS difference was +0.247 (Wilcoxon P=0.027), showing a direction discordant with mRNA. Neither resource is a TACE cohort or measures endostatin cleavage."),
 h("Supplementary figures",2),
 p("Supplementary Figure S1. Probe-sensitivity analysis for the microarray candidates. The highest-mean-expression probe rule is compared with alternative mappings to identify directionally robust associations.",{keepNext:true}),
 img("FigS1_Probe_sensitivity.png"),
 p("Supplementary Figure S2. Genome-wide expression contrast between TACE nonresponders and responders in GSE104580. The x-axis shows nonresponse-minus-response log2FC and the y-axis shows −log10 genome-wide BH-adjusted P.",{keepNext:true}),
 img("FigS2_GSE104580_genomewide.png"),
 p("Supplementary Figure S3. Independent QC and annotation support for GSE149614 primary HCC. (A) Library size and mitochondrial fraction. (B) Patient-level CAF/TEC coverage after QC. (C) Canonical marker support for source annotations. Datasets were not merged for clustering.",{keepNext:true}),
 img("FigS3_GSE149614_QC_annotation.png"),
 p("Supplementary Figure S4. Top candidate CAF–TEC ligand–receptor interactions in CellPhoneDB, shown by dataset and annotated direction. Statistical enrichment is based on transcript co-expression and does not prove protein interaction.",{keepNext:true}),
 img("FigS4_CellPhoneDB_CAF_TEC_interactions.png"),
 p("Supplementary Figure S5. Virtual COL18A1 knockout in CAFs. Single-run differential regulation, recurrence across random seeds, pairwise distance stability and pathway-level rank enrichment are shown. Non-target genes are unstable, and computational repeats are not independent patient replicates.",{keepNext:true}),
 img("FigS5_COL18A1_virtual_knockout.png"),
 p("Supplementary Figure S6. TCGA vascular/immune and Hallmark analyses. (A) COL18A1 correlations using MCP-counter marker-based ssGSEA; stars indicate BH P<0.05. (B) Top absolute NES among 28 Hallmark sets with FDR<0.05. Gene-set permutation count was 1,000.",{keepNext:true}),
 img("FigS6_TCGA_ssGSEA_Hallmark.png"),
 p("Supplementary Figure S7. Clinical-data availability and molecular-context increment in GSE104580. (A) Missingness of clinical fields. (B–D) ΔAUC, continuous NRI and IDI after adding COL18A1 to the endothelial–CAF model. Points show 20 nested-CV repeats; diamonds show mean and patient-bootstrap 95% intervals.",{keepNext:true}),
 img("FigS7_Clinical_availability_and_increment.png"),
 p("Supplementary Figure S8. Public protein-level evaluation. (A) Paired DIA-MS intensities in 38 HCC patients. (B) Paired tumor-minus-adjacent differences. (C) HPA IHC by histology after patient-level deduplication. (D,E) Representative HCC images with official annotations. (F) Interpretation boundaries: no TACE labels, no direct CAF–TEC co-localization and no endostatin measurement.",{keepNext:true}),
 img("FigS8_Public_protein_validation.png"),
 p("Supplementary Figure S9. Ordinary Welch and empirical-Bayes moderated inference in GSE89377 and GSE104580. COL18A1 is highlighted. The analysis used genome-wide variance shrinkage under the two-group fitFDist moment estimator.",{keepNext:true}),
 img("FigS9_Limma_sensitivity.png")
];
fs.writeFileSync(path.join(base,`Supplementary_Material${suffix}.docx`),await Packer.toBuffer(makeDoc("COL18A1 manuscript | Supplementary material",supp)));
console.log("Cover letter and supplementary material created");
