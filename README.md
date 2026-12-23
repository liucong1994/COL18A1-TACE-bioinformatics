# COL18A1 and TACE response in hepatocellular carcinoma

Reproducible public-data analyses supporting the manuscript **“Stromal–vascular localization without incremental discrimination: COL18A1 and transarterial chemoembolization response in hepatocellular carcinoma”** (Journal of Hepatocellular Carcinoma, Original Research).

This repository contains analysis code and provenance documentation only. It does not contain raw high-volume datasets, cached signed URLs, access credentials, temporary files or unpublished institutional specimens.

## Scientific scope

- Collagen-family remodeling in GSE89377.
- COL18A1 association and module-score adjustment in GSE104580.
- Repeated nested cross-validation, ΔAUC, NRI, IDI, calibration and exploratory decision curves.
- Complete patient-level bootstrap with full model refitting and out-of-bootstrap evaluation (500 resamples).
- ANN4, SVM10 and TFS5 fixed-list internal benchmarks and gene-set-by-module overlap audit.
- Patient-aware single-cell localization in GSE125449 and GSE149614, plus CellPhoneDB v5.0.1 candidate interactions.
- TCGA-LIHC, GSE14520 and Ishak negative-control analyses.
- Public HPA IHC, paired DIA-MS and CPTAC-LIHC nRPX protein analyses, including tie and small-sample sensitivity checks.
- Analysis provenance and a prepared response-to-reviewers document.

## Repository layout

- `scripts/`: Python and JavaScript analysis and reporting code.
- `config/`: frozen module definitions and verified reference metadata.
- `environment/`: Python and Node dependency notes.
- `docs/`: analysis timing, provenance and response documentation.

## Data availability

Public data are available from NCBI GEO (GSE89377, GSE104580, GSE125449, GSE149614 and GSE14520), UCSC Xena (TCGA-LIHC legacy HiSeqV2), GTEx v8, the Human Protein Atlas v26, ProteinTalks-DB and PDC000198. Raw data should be obtained from those original repositories. Accession-specific URLs and processed-result verification records are retained in the final submission archive.

## Reproducibility notes

1. Use Python 3.12 with the packages in `environment/requirements.txt`.
2. JavaScript reporting scripts use Node.js and the `docx` package.
3. Scripts expect the processed public-data matrices described in `docs/ANALYSIS_PROVENANCE.md`; they do not synthesize or impute clinical variables.
4. Empirical-Bayes moderated inference is implemented in Python using limma's two-group `fitFDist` moment estimator; the original R limma package was not invoked.
5. Repeat-1 is illustrative only. Formal DeLong inference is not used for pooled cross-validation predictions. Primary internal resampling uses complete patient-level bootstrap with full model refitting, grouped inner tuning and out-of-bootstrap evaluation.
6. Reviewer-driven additions are explicitly post hoc. No prospective protocol registration or initial-commit timestamp is claimed.

## Manuscript and administrative information

The corresponding manuscript is accompanied by editable result workbooks and publication figures. The authors are Hui Zhang, Jianyu Wang and Long Liu (co-first authors), Xiaoyang Xu, Chen Zhao and Lei Yuan (corresponding author; yuanlei83@163.com), all from the Department of Interventional Radiology, Xuzhou Cancer Hospital. Funding: Xuzhou Municipal Health Commission Science and Technology Project (General Project XWKYHT20240066). Repository creation alone does not establish a prospective protocol or DOI.
