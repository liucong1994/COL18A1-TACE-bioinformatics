#!/usr/bin/env python3
from pathlib import Path
import json
import platform
from importlib.metadata import version,PackageNotFoundError
import pandas as pd
BASE=Path(__file__).resolve().parents[1]; OLD=BASE.parent/"生信分析_论文级成果包"; T=OLD/"results"/"tables"
M={}
collagen=(OLD/"data"/"collagen_genes_v1.txt").read_text().split(); M["collagen_gene_n"]=len(collagen)
t2old=pd.read_csv(T/"Table2_GSE89377_collagen.csv")
t2=pd.read_csv(BASE/"results"/"reviewer_extensions"/"GSE89377_limma_collagen.csv")
t2=t2[t2.contrast.eq("CS")].set_index("gene"); r=t2.loc["COL18A1"]
M["fibrosis"]={"qc_genes":int(t2.expression_qc_pass.sum()),"col18_fc":r.log2FC,"col18_ci_low":r.CI_low,"col18_ci_high":r.CI_high,"col18_q":r.limma_padj_collagen,"trend_rho":r.stage_trend_rho,"trend_q":r.trend_padj_collagen}
for g,k in [("COL1A2","col1a2_fc"),("COL4A5","col4a5_fc"),("COL15A1","col15a1_fc")]: M["fibrosis"][k]=t2.loc[g,"log2FC"]
t3old=pd.read_csv(T/"Table3_GSE104580_collagen.csv")
t3=pd.read_csv(BASE/"results"/"reviewer_extensions"/"GSE104580_limma_collagen.csv").set_index("gene"); r=t3.loc["COL18A1"]
M["tace"]={"qc_genes":int(t3.expression_qc_pass.sum()),"col18_fc":r.log2FC,"ci_low":r.CI_low,"ci_high":r.CI_high,"col18_q_sci":f"{r.limma_padj_collagen:.2e}","col18_genome_q_sci":f"{r.limma_padj_genomewide:.2e}","auc":r.AUC_response,"auc_low":r.AUC_CI_low,"auc_high":r.AUC_CI_high}
adj=pd.read_csv(T/"Table6_GSE104580_composition_adjusted_models.csv")
for model,key in [("M1_COL18A1","m1"),("M3_COL18A1_Endothelial","m3"),("M4_COL18A1_Endothelial_CAF","m4")]:
    q=adj[(adj.model==model)&(adj.term=="COL18A1")].iloc[0]; M["tace"].update({f"or_{key}":q.OR_per_SD,f"or_{key}_low":q.OR_CI_low,f"or_{key}_high":q.OR_CI_high,f"p_{key}":q.pvalue})
cv=pd.read_csv(T/"Table7_GSE104580_candidate_models_nestedCV.csv").set_index("model")
M["cv"]={"m1":cv.loc["M1","nested_CV_AUC_mean"],"m2":cv.loc["M2","nested_CV_AUC_mean"],"m3":cv.loc["M3","nested_CV_AUC_mean"],"m4_apparent":cv.loc["M4_extended_collagen","apparent_AUC"],"m4_nested":cv.loc["M4_extended_collagen","nested_CV_AUC_mean"]}
sc=pd.read_csv(T/"Table4_GSE125449_celltype_summary.csv")
M["sc"]={}
for scope,ct,key in [("HCC","CAF","hcc_caf"),("HCC","TEC","hcc_tec"),("iCCA","CAF","icca_caf"),("iCCA","TEC","icca_tec"),("HCC","Malignant cell","hcc_malignant")]:
    q=sc[(sc.scope==scope)&(sc.gene=="COL18A1")&(sc.cell_type==ct)].iloc[0]
    M["sc"][key+"_mean"]=q.mean_log2CPM1; M["sc"][key+"_pct"]=q.pct_expressing
cp=pd.read_csv(T/"Table12_CellPhoneDB_COL18A1_integrin.csv")
M["cpdb"]={"caf_tec":cp[(cp.scope=="HCC")&(cp.direction=="CAF|TEC")&cp.interacting_pair.str.contains("a1b1")].interaction_mean.iloc[0],"tec_caf":cp[(cp.scope=="HCC")&(cp.direction=="TEC|CAF")&cp.interacting_pair.str.contains("a1b1")].interaction_mean.iloc[0]}
gse104=pd.read_csv(T/"Table5_GSE104580_microenvironment_modules.csv").set_index("module"); tcga=pd.read_csv(T/"Table9_TCGA_microenvironment_correlations.csv").set_index("module")
M["modules"]={"gse104_endo_rho":gse104.loc["Endothelial","COL18A1_spearman_rho"],"gse104_endo_q_sci":f"{gse104.loc['Endothelial','correlation_padj_BH']:.1e}","gse104_hypoxia_rho":gse104.loc["Hypoxia_predefined","COL18A1_spearman_rho"],"gse104_hypoxia_q_sci":f"{gse104.loc['Hypoxia_predefined','correlation_padj_BH']:.1e}","tcga_endo_rho":tcga.loc["Endothelial","COL18A1_spearman_rho"]}
tumor=pd.read_csv(T/"Table8_TCGA_tumor_normal.csv").set_index("gene"); cox=pd.read_csv(T/"Table11_TCGA_overall_survival_Cox.csv"); c=cox[(cox.model=="Adjusted_available_clinical")&(cox.term=="COL18A1_z")].iloc[0]; ishak=pd.read_csv(T/"Table10_TCGA_Ishak_negative_control.csv").iloc[0]
ph=pd.read_csv(T/"TableS15_TCGA_PH_assumption_check.csv"); phcol=ph[(ph.model=="Adjusted_available_clinical")&(ph.term=="COL18A1_z")].iloc[0]; phstage=ph[(ph.model=="Adjusted_available_clinical")&(ph.term=="stage_numeric")].iloc[0]
M["tcga"]={"paired_diff":tumor.loc["COL18A1","paired_mean_difference"],"paired_p_sci":f"{tumor.loc['COL18A1','paired_Wilcoxon_p']:.2e}","ishak_rho":ishak.spearman_rho,"ishak_p":ishak.pvalue,"os_hr":c.HR,"os_hr_low":c.HR_CI_low,"os_hr_high":c.HR_CI_high,"os_p":c.pvalue,"ph_col18_p":phcol.PH_check_p,"ph_stage_p":phstage.PH_check_p}
ext=pd.read_csv(BASE/"results"/"tcga_extended"/"TCGA_vascular_immune_correlations.csv").set_index("analysis"); gsea=pd.read_csv(BASE/"results"/"tcga_extended"/"TCGA_COL18A1_Hallmark_GSEA.csv").set_index("Term")
M["tcga_extended"]={"three_gene_rho":ext.loc["ANGPT2–SERPINE1–SPP1 score","rho"],"three_gene_q_sci":f"{ext.loc['ANGPT2–SERPINE1–SPP1 score','padj_BH']:.1e}","endothelial_rho":ext.loc["ssGSEA: Endothelial cells","rho"],"endothelial_q_sci":f"{ext.loc['ssGSEA: Endothelial cells','padj_BH']:.1e}","neutrophil_rho":ext.loc["ssGSEA: Neutrophils","rho"],"gsea_fdr_n":int((gsea["FDR q-val"]<.05).sum()),"angiogenesis_fdr":gsea.loc["Angiogenesis","FDR q-val"],"hypoxia_fdr":gsea.loc["Hypoxia","FDR q-val"]}
gse=pd.read_csv(BASE/"results"/"gse14520"/"GSE14520_module_correlations.csv").set_index("module"); qc=json.loads((BASE/"results"/"gse14520"/"GSE14520_qc.json").read_text())
endo=gse.loc["Endothelial"]; hypo=gse.loc["Hypoxia_predefined"]
if endo.replication_decision=="not_replicated" or hypo.replication_decision=="not_replicated":
    interpretation="context-dependent associations that were not uniformly replicated"; sentence="The non-replicated direction is retained and indicates biological or platform heterogeneity rather than selective reporting."
elif "consistent" in [endo.replication_decision,hypo.replication_decision]:
    interpretation="the prespecified endothelial-positive and hypoxia-negative directions"; sentence="The same directional relationships support biological coherence, without constituting TACE-response validation."
else:
    interpretation="directional consistency with incomplete statistical support"; sentence="The directionally consistent but non-significant findings should be interpreted as limited evidence."
cox=pd.read_csv(BASE/"results"/"gse14520"/"GSE14520_Cox_adjusted.csv").set_index("term"); cr=cox.loc["COL18A1_z"]
ph145=pd.read_csv(BASE/"results"/"gse14520"/"GSE14520_PH_assumption_check.csv").set_index("term")
M["gse14520"]={"n":qc["tumor_samples"],"endo_rho":endo.rho,"endo_p":endo.pvalue,"endo_decision":endo.replication_decision,"hypoxia_rho":hypo.rho,"hypoxia_p":hypo.pvalue,"hypoxia_decision":hypo.replication_decision,"interpretation":interpretation,"interpretation_sentence":sentence,"cox_n":int(cr.n),"cox_events":int(cr.events),"cox_hr":cr.HR,"cox_hr_low":cr.CI_low,"cox_hr_high":cr.CI_high,"cox_p":cr.pvalue,"ph_col18_p":ph145.loc["COL18A1_z","PH_check_p"]}
se=json.loads((BASE/"results"/"gse149614"/"GSE149614_extension_summary.json").read_text())
M["sc_extension"]={"qc_cells_retained":se["qc_cells_retained"],"qc_patients_retained":se["qc_patients_retained"]}
for ct,key in [("CAF","caf"),("TEC","tec")]:
    q=se["patient_compartment_summary"]["GSE149614"][ct]; M["sc_extension"].update({f"{key}_patients":q["patients"],f"{key}_median_pct":q["median_pct"],f"{key}_min_pct":q["range_pct"][0],f"{key}_max_pct":q["range_pct"][1]})
inc=json.loads((BASE/"results"/"reviewer_extensions"/"Molecular_context_increment_summary.json").read_text())
M["increment"]={"delta_auc":inc["delta_AUC"]["mean"],"delta_auc_low":inc["delta_AUC"]["repeat1_bootstrap_2_5"],"delta_auc_high":inc["delta_AUC"]["repeat1_bootstrap_97_5"],"delta_auc_p":inc["paired_wilcoxon_delta_AUC_p"],"nri":inc["continuous_NRI"]["mean"],"nri_low":inc["continuous_NRI"]["repeat1_bootstrap_2_5"],"nri_high":inc["continuous_NRI"]["repeat1_bootstrap_97_5"],"idi":inc["IDI"]["mean"],"idi_low":inc["IDI"]["repeat1_bootstrap_2_5"],"idi_high":inc["IDI"]["repeat1_bootstrap_97_5"]}
ishmiss=pd.read_csv(BASE/"results"/"reviewer_extensions"/"TCGA_Ishak_missingness.csv").iloc[0]
M["tcga"]["ishak_n"]=int(ishmiss.Ishak_available_n); M["tcga"]["ishak_missing_n"]=int(ishmiss.Ishak_missing_n); M["tcga"]["ishak_missing_pct"]=ishmiss.Ishak_missing_percent
pro=json.loads((BASE/"results"/"protein_validation"/"protein_validation_summary.json").read_text())
ms=pro["DIA_MS"]; ihc=next(x for x in pro["IHC"]["groups"] if x["group"]=="HCC")
M["protein"]={"ihc_n":ihc["n_patients"],"ihc_high":ihc["high"],"ihc_medium":ihc["medium"],"ihc_high_medium_n":ihc["high_or_medium_n"],"ihc_high_medium_pct":ihc["high_or_medium_percent"],"ms_n":ms["n_pairs"],"ms_tumor_median":ms["tumor_median"],"ms_nontumor_median":ms["nontumor_median"],"ms_median_diff":ms["paired_median_difference"],"ms_ci_low":ms["median_bootstrap_CI95_low"],"ms_ci_high":ms["median_bootstrap_CI95_high"],"ms_p":ms["wilcoxon_p"],"ms_tumor_higher_n":ms["n_tumor_higher"]}
(BASE/"results"/"manuscript_metrics.json").write_text(json.dumps(M,ensure_ascii=False,indent=2),encoding="utf-8")
packages=["numpy","pandas","scipy","scikit-learn","statsmodels","matplotlib","seaborn","openpyxl","requests","Pillow","anndata","cellphonedb","scTenifoldpy","gseapy","lxml"]
versions={}
for pkg in packages:
    try: versions[pkg]=version(pkg)
    except PackageNotFoundError: versions[pkg]="not installed in current environment"
env={"python":platform.python_version(),"platform":platform.platform(),"packages":versions,"seed_policy":"Analysis-specific seeds are recorded in the scripts and supplementary methods."}
(BASE/"results"/"software_versions.json").write_text(json.dumps(env,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps(M,ensure_ascii=False,indent=2))
