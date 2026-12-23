# Analysis provenance

This document records analysis provenance. It is not a prospectively registered protocol and does not establish an initial-commit timestamp. Analysis code and reproducibility files are publicly archived at https://github.com/liucong1994/COL18A1-TACE-bioinformatics. No DOI is claimed.

## Analyst-fixed elements in the current pipeline

- Forty-five-gene collagen-family list and highest-mean-expression probe rule.
- GSE89377 cirrhosis/normal and hepatitis/normal contrasts and ordered normal–hepatitis–cirrhosis analysis.
- GSE104580 nonresponse-minus-response effect direction and response as the positive ROC class.
- COL18A1 exclusion from modules, gene-level Z standardization and module averaging.
- Nested-CV fold structure, random seeds, quality-control rules and analyst-fixed decision-curve threshold grid.

## Explicitly post hoc reviewer-driven additions

- Published ANN4/SVM10/TFS5 gene-list re-evaluation and overlap audit.
- Five hundred complete patient-bootstrap out-of-bootstrap refits.
- CPTAC tie audit and sign-flip permutation sensitivity.
- DIA-MS sign-test, rank-sum and small-difference sensitivity analyses.
- Terminology and reporting changes implemented during revision.

## Interpretation boundaries

Analyses remain restricted to public-data association, internal variability and evidence boundaries. No prospective registration, external TACE-response validation or clinical-utility claim is made.
