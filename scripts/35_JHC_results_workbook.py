#!/usr/bin/env python3
from pathlib import Path
import json
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import PatternFill,Font,Alignment
BASE=Path(__file__).resolve().parents[1]; OLD=BASE.parent/"生信分析_论文级成果包"; T=OLD/"results"/"tables"; OUT=BASE/"results"
path=BASE/"JHC_final"/"COL18A1_JHC_complete_results.xlsx"
sc=json.loads((OUT/"gse149614"/"GSE149614_extension_summary.json").read_text())
gse145=json.loads((OUT/"gse14520"/"GSE14520_qc.json").read_text())
datasets=pd.DataFrame([
 {"Dataset":"GSE89377","Platform":"Illumina HumanHT-12 / GPL6947","Content":"107 liver specimens","Role":"Fibrosis-associated collagen remodeling"},
 {"Dataset":"GSE104580","Platform":"Affymetrix; MyGene.info reporter mapping","Content":"147 pretreatment HCC tumors; 81 responders and 66 nonresponders","Role":"Only direct TACE-response association cohort"},
 {"Dataset":"GSE125449 Set 2","Platform":"Single-cell RNA-seq","Content":"4,729 cells; 3 HCC and 4 iCCA patients","Role":"Cellular localization and communication"},
 {"Dataset":"GSE149614","Platform":"Single-cell RNA-seq","Content":f"{sc['qc_cells_retained']} primary-HCC cells after QC; 10 patients","Role":"Independent patient-level single-cell extension"},
 {"Dataset":"TCGA-LIHC","Platform":"UCSC Xena legacy HiSeqV2","Content":"371 primary tumors and 50 normal tissues","Role":"Biological support and Ishak negative control; not TACE validation"},
 {"Dataset":"GSE14520","Platform":"Affymetrix / GPL3921","Content":f"{gse145['tumor_samples']} expression-matched HCC tumors","Role":"Biological coherence and exploratory survival; not TACE validation"},
 {"Dataset":"HPA v26 / PDC000198","Platform":"CPTAC TMT proteomics / nRPX","Content":"165 tumors and 165 adjacent tissues; 160 complete PDC case pairs","Role":"Independent protein context; no matched transcriptome, usable follow-up or TACE labels"}])
readme=pd.DataFrame({"Item":["Study type","Collagen list","Discovery cohorts","Single-cell cohorts","Robustness cohorts","Negative controls","Virtual knockout","Data integrity"],
 "Description":["Public-data reanalysis only; no institutional clinical or experimental data.","45 prespecified genes; fixed highest-mean-expression probe rule.","GSE89377 and GSE104580.","GSE125449 Set 2 and GSE149614, analyzed independently.","TCGA-LIHC and GSE14520; neither is a TACE-validation cohort.","Ishak fibrosis, MR/spatial feasibility and GSEA non-expected pathways retained.","Exploratory only; low cross-seed stability is preserved.","Source URLs, SHA256 values and verification records are supplied."]})
sheets={"Readme":readme,
 "Datasets":datasets,
 "Collagen_GSE89377":pd.read_csv(T/"Table2_GSE89377_collagen.csv"),
 "Collagen_GSE104580":pd.read_csv(T/"Table3_GSE104580_collagen.csv"),
 "GSE104580_all_genes":pd.read_csv(OLD/"results"/"full_tables"/"GSE104580_genewise_statistics.csv"),
 "GSE89377_all_genes":pd.read_csv(OLD/"results"/"full_tables"/"GSE89377_genewise_statistics.csv"),
 "SingleCell_celltypes":pd.read_csv(T/"Table4_GSE125449_celltype_summary.csv"),
 "SingleCell_patients":pd.read_csv(OUT/"gse149614"/"Combined_GSE125449_GSE149614_patient_level.csv"),
 "GSE149614_QC":pd.read_csv(OUT/"gse149614"/"GSE149614_primary_tumor_cell_qc.csv"),
 "CellPhoneDB_COL18A1":pd.read_csv(T/"Table12_CellPhoneDB_COL18A1_integrin.csv"),
 "Microenvironment_TACE":pd.read_csv(T/"Table5_GSE104580_microenvironment_modules.csv"),
 "Composition_models":pd.read_csv(T/"Table6_GSE104580_composition_adjusted_models.csv"),
 "NestedCV_summary":pd.read_csv(T/"Table7_GSE104580_candidate_models_nestedCV.csv"),
 "TCGA_tumor_normal":pd.read_csv(T/"Table8_TCGA_tumor_normal.csv"),
 "TCGA_modules":pd.read_csv(T/"Table9_TCGA_microenvironment_correlations.csv"),
 "TCGA_Cox":pd.read_csv(T/"Table11_TCGA_overall_survival_Cox.csv"),
 "TCGA_vascular_immune":pd.read_csv(OUT/"tcga_extended"/"TCGA_vascular_immune_correlations.csv"),
 "TCGA_Hallmark_GSEA":pd.read_csv(OUT/"tcga_extended"/"TCGA_COL18A1_Hallmark_GSEA.csv"),
 "GSE14520_modules":pd.read_csv(OUT/"gse14520"/"GSE14520_module_correlations.csv"),
 "GSE14520_Cox":pd.read_csv(OUT/"gse14520"/"GSE14520_Cox_adjusted.csv"),
 "VirtualKO_HCC":pd.read_csv(BASE.parent/"虚拟敲除_COL18A1"/"results"/"integrated"/"HCC_COL18A1_integrated_stability.csv"),
 "VirtualKO_all":pd.read_csv(BASE.parent/"虚拟敲除_COL18A1"/"results"/"integrated"/"all_COL18A1_integrated_stability.csv"),
 "VirtualKO_pathways_HCC":pd.read_csv(BASE.parent/"虚拟敲除_COL18A1"/"results"/"integrated"/"HCC_pathway_rank_test_all_seeds.csv"),
 "VirtualKO_pathways_all":pd.read_csv(BASE.parent/"虚拟敲除_COL18A1"/"results"/"integrated"/"all_pathway_rank_test_all_seeds.csv"),
 "MR_feasibility":pd.read_csv(T/"TableS26_COL18A1_MR_feasibility.csv"),
 "Spatial_feasibility":pd.read_csv(T/"TableS21_spatial_data_feasibility.csv"),
 "ProbeSens_GSE89377":pd.read_csv(T/"TableS4_GSE89377_probe_sensitivity.csv"),
 "ProbeSens_GSE104580":pd.read_csv(T/"TableS5_GSE104580_probe_sensitivity.csv"),
 "NestedCV_repeats":pd.read_csv(T/"TableS11_nested_CV_repeats.csv"),
 "NestedCV_predictions":pd.read_csv(T/"TableS12_nested_CV_predictions.csv"),
 "TCGA_PH_check":pd.read_csv(T/"TableS15_TCGA_PH_assumption_check.csv"),
 "TCGA_Ishak_data":pd.read_csv(T/"TableS14_TCGA_Ishak_patient_data.csv"),
 "TCGA_OS_data":pd.read_csv(T/"TableS16_TCGA_OS_data.csv"),
 "GSE14520_scores":pd.read_csv(OUT/"gse14520"/"GSE14520_module_scores.csv"),
 "GSE14520_PH_check":pd.read_csv(OUT/"gse14520"/"GSE14520_PH_assumption_check.csv"),
 "GSE14520_Cox_data":pd.read_csv(OUT/"gse14520"/"GSE14520_Cox_analysis_data.csv"),
 "GSE149614_markers":pd.read_csv(OUT/"gse149614"/"GSE149614_patient_celltype_marker_summary.csv"),
 "GSE149614_annotations":pd.read_csv(OUT/"gse149614"/"GSE149614_annotation_marker_check.csv"),
 "CPDB_all_CAF_TEC":pd.read_csv(T/"TableS22_CellPhoneDB_CAF_TEC_all_interactions.csv"),
 "CPDB_integrin_support":pd.read_csv(T/"TableS25_COL18A1_integrin_expression_support.csv"),
 "Clinical_availability":pd.read_csv(OUT/"reviewer_extensions"/"GSE104580_clinical_data_availability.csv"),
 "Ishak_missingness":pd.read_csv(OUT/"reviewer_extensions"/"TCGA_Ishak_missingness.csv"),
 "Increment_repeats":pd.read_csv(OUT/"reviewer_extensions"/"Molecular_context_increment_nestedCV_repeats.csv"),
 "Increment_predictions":pd.read_csv(OUT/"reviewer_extensions"/"Molecular_context_increment_nestedCV_predictions.csv"),
 "Increment_bootstrap":pd.read_csv(OUT/"reviewer_extensions"/"Molecular_context_increment_bootstrap_repeat1.csv"),
 "Limma_GSE89377":pd.read_csv(OUT/"reviewer_extensions"/"GSE89377_limma_collagen.csv"),
 "Limma_GSE104580":pd.read_csv(OUT/"reviewer_extensions"/"GSE104580_limma_collagen.csv"),
 "Limma_GSE89377_genome":pd.read_csv(OUT/"reviewer_extensions"/"GSE89377_limma_genomewide.csv"),
 "Limma_GSE104580_genome":pd.read_csv(OUT/"reviewer_extensions"/"GSE104580_limma_genomewide.csv"),
 "Protein_IHC_patients":pd.read_csv(OUT/"protein_validation"/"HPA_IHC_COL18A1_patient_level.csv"),
 "Protein_IHC_summary":pd.read_csv(OUT/"protein_validation"/"HPA_IHC_COL18A1_group_summary.csv"),
 "Protein_DIA_MS":pd.read_csv(OUT/"protein_validation"/"HPA_ProteinTalks_HCC_paired_wide.csv"),
 "OS_apparent_Cox":pd.read_csv(OUT/"v3"/"gse14520_clinical_increment"/"GSE14520_apparent_Cox_coefficients.csv"),
 "OS_increment_repeats":pd.read_csv(OUT/"v3"/"gse14520_clinical_increment"/"GSE14520_clinical_increment_repeatedCV.csv"),
 "OS_OOF_predictions":pd.read_csv(OUT/"v3"/"gse14520_clinical_increment"/"GSE14520_clinical_increment_OOF_predictions.csv"),
 "OS_deltaC_bootstrap":pd.read_csv(OUT/"v3"/"gse14520_clinical_increment"/"GSE14520_delta_C_bootstrap_repeat1.csv"),
 "TACE_evaluation":pd.read_csv(OUT/"v3"/"tace_model_evaluation"/"GSE104580_model_evaluation_repeats.csv"),
 "TACE_calibration_bins":pd.read_csv(OUT/"v3"/"tace_model_evaluation"/"GSE104580_calibration_bins_repeats.csv"),
 "TACE_decision_curves":pd.read_csv(OUT/"v3"/"tace_model_evaluation"/"GSE104580_decision_curve_repeats.csv"),
 "CPTAC_sample_level":pd.read_csv(OUT/"v3"/"cptac_protein"/"CPTAC_COL18A1_nRPX_sample_level.csv"),
 "CPTAC_paired":pd.read_csv(OUT/"v3"/"cptac_protein"/"CPTAC_COL18A1_nRPX_paired.csv"),
 "CPTAC_data_audit":pd.read_csv(OUT/"v3"/"cptac_protein"/"CPTAC_data_availability_audit.csv"),
 "Published_sets_summary":pd.read_csv(OUT/"JHC_final"/"published_signature_reevaluation"/"Published_signature_reevaluation_summary.csv"),
 "Published_sets_repeats":pd.read_csv(OUT/"JHC_final"/"published_signature_reevaluation"/"Published_signature_nestedCV_repeats.csv"),
 "Published_sets_predictions":pd.read_csv(OUT/"JHC_final"/"published_signature_reevaluation"/"Published_signature_nestedCV_predictions.csv"),
 "Published_sets_bootstrap":pd.read_csv(OUT/"JHC_final"/"published_signature_reevaluation"/"Published_signature_deltaAUC_bootstrap_repeat1.csv"),
 "Patient_bootstrap_OOB":pd.read_csv(OUT/"JHC_final"/"resampling_sensitivity"/"COL18A1_patient_bootstrap_OOB_full_pipeline.csv"),
 "Module_gene_lists":pd.read_csv(OUT/"JHC_final"/"resampling_sensitivity"/"Frozen_module_gene_lists.csv"),
 "GeneSet_module_overlap":pd.read_csv(OUT/"JHC_final"/"resampling_sensitivity"/"Published_gene_set_module_overlap_matrix.csv"),
 "Module_correlations":pd.read_csv(OUT/"JHC_final"/"resampling_sensitivity"/"GSE104580_COL18A1_module_correlations.csv"),
 "GSE14520_exclusions":pd.read_csv(OUT/"JHC_final"/"resampling_sensitivity"/"GSE14520_Cox_exclusion_audit.csv"),
 "Bootstrap_OOB_summary":pd.json_normalize(json.loads((OUT/"JHC_final"/"resampling_sensitivity"/"COL18A1_patient_bootstrap_OOB_summary.json").read_text())),
 "Repeat_distribution":pd.json_normalize(json.loads((OUT/"JHC_final"/"resampling_sensitivity"/"Twenty_repeat_distribution_summary.json").read_text())),
 "CPTAC_ties_sensitivity":pd.json_normalize(json.loads((OUT/"JHC_final"/"resampling_sensitivity"/"CPTAC_ties_permutation_sensitivity.json").read_text())),
 "DIA_sign_rank_sensitivity":pd.json_normalize(json.loads((OUT/"JHC_final"/"resampling_sensitivity"/"DIA_MS_sign_rank_sensitivity.json").read_text()))}
with pd.ExcelWriter(path,engine="openpyxl") as w:
    for name,df in sheets.items(): df.to_excel(w,sheet_name=name[:31],index=False)
wb=load_workbook(path)
for ws in wb.worksheets:
    ws.freeze_panes="A2"; ws.auto_filter.ref=ws.dimensions
    for c in ws[1]: c.fill=PatternFill("solid",fgColor="355C66"); c.font=Font(color="FFFFFF",bold=True)
    for col in ws.columns:
        letter=col[0].column_letter; width=min(max(len(str(c.value or "")) for c in col[:100])+2,36); ws.column_dimensions[letter].width=max(10,width)
        for c in col[:100]: c.alignment=Alignment(vertical="top",wrap_text=False)
wb.save(path)
print("Workbook",path.name,"sheets",len(wb.sheetnames))
