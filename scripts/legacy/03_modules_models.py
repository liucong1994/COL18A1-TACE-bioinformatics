#!/usr/bin/env python3
"""GSE104580微环境模块、组成调整模型与固定候选组合的嵌套交叉验证。"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, GridSearchCV
from sklearn.metrics import roc_auc_score, confusion_matrix

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results" / "tables"
PROC = BASE / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)
X = pd.read_pickle(PROC / "GSE104580_gene_expression.pkl").T
meta = pd.read_pickle(PROC / "GSE104580_metadata.pkl").set_index("sample").loc[X.index]
y = meta.group.eq("Response").astype(int)

MODULES = {
    "Endothelial": ["VWF", "PECAM1", "CD34", "KDR", "ESAM", "EMCN"],
    "CAF_myofibroblast": ["ACTA2", "COL1A1", "COL1A2", "COL3A1", "TAGLN", "PDGFRB"],
    "Basement_membrane_ECM": ["LAMA4", "NID1", "COL4A1", "COL4A2"],
    "Hypoxia_predefined": ["VEGFA", "SLC2A1", "CA9", "PGK1", "LDHA", "BNIP3", "ENO1", "ALDOA"],
    "Neutrophil": ["CSF3R", "CXCR1", "CXCR2", "FCGR3B", "MPO", "ELANE"],
}

def z(s):
    return (s - s.mean()) / s.std(ddof=0)

def bh(p):
    return multipletests(np.asarray(p, float), method="fdr_bh")[1]

scores, used = {}, {}
for module, genes in MODULES.items():
    avail = [g for g in genes if g in X.columns and X[g].std(ddof=0) > 0]
    used[module] = avail
    scores[module] = pd.concat([z(X[g]) for g in avail], axis=1).mean(axis=1)
S = pd.DataFrame(scores)
S.insert(0, "sample", S.index)
S["response_group"] = meta.group.values
S.to_csv(OUT / "TableS8_GSE104580_module_scores.csv", index=False)

# COL18A1 correlations and module response differences.
rows = []
for module in MODULES:
    rho, p = stats.spearmanr(X.COL18A1, S[module])
    r = S.loc[y.eq(1), module].values
    nr = S.loc[y.eq(0), module].values
    t, pt = stats.ttest_ind(r, nr, equal_var=False)
    effect = r.mean() - nr.mean()
    se = np.sqrt(r.var(ddof=1)/len(r) + nr.var(ddof=1)/len(nr))
    df = (r.var(ddof=1)/len(r)+nr.var(ddof=1)/len(nr))**2 / ((r.var(ddof=1)/len(r))**2/(len(r)-1)+(nr.var(ddof=1)/len(nr))**2/(len(nr)-1))
    ci = stats.t.ppf(.975, df)*se
    rows.append({"module": module, "n_markers_used": len(used[module]), "markers_used": ";".join(used[module]),
                 "COL18A1_spearman_rho": rho, "correlation_pvalue": p,
                 "mean_Response": r.mean(), "mean_Nonresponse": nr.mean(), "Response_minus_NR": effect,
                 "difference_CI_low": effect-ci, "difference_CI_high": effect+ci, "group_pvalue": pt})
modres = pd.DataFrame(rows)
modres["correlation_padj_BH"] = bh(modres.correlation_pvalue)
modres["group_padj_BH"] = bh(modres.group_pvalue)
modres.to_csv(OUT / "Table5_GSE104580_microenvironment_modules.csv", index=False)

# Hierarchical response models; response=1 and every predictor is per 1 SD.
model_specs = {
    "M1_COL18A1": ["COL18A1"],
    "M2_Endothelial": ["Endothelial"],
    "M3_COL18A1_Endothelial": ["COL18A1", "Endothelial"],
    "M4_COL18A1_Endothelial_CAF": ["COL18A1", "Endothelial", "CAF_myofibroblast"],
}
Z = pd.concat([z(X.COL18A1).rename("COL18A1"), S.drop(columns=["sample", "response_group"])], axis=1)
coef_rows, fit_rows, vif_rows = [], [], []
for model, predictors in model_specs.items():
    xx = sm.add_constant(Z[predictors])
    fit = sm.Logit(y, xx).fit(disp=False)
    ci = fit.conf_int()
    for term in predictors:
        coef_rows.append({"model": model, "term": term, "beta": fit.params[term], "SE": fit.bse[term],
                          "OR_per_SD": np.exp(fit.params[term]), "OR_CI_low": np.exp(ci.loc[term, 0]),
                          "OR_CI_high": np.exp(ci.loc[term, 1]), "pvalue": fit.pvalues[term]})
    fit_rows.append({"model": model, "n": int(fit.nobs), "log_likelihood": fit.llf, "AIC": fit.aic,
                     "pseudo_R2": fit.prsquared, "apparent_AUC_response": roc_auc_score(y, fit.predict(xx))})
    if len(predictors) > 1:
        v = sm.add_constant(Z[predictors])
        for i, term in enumerate(predictors, start=1):
            vif_rows.append({"model": model, "term": term, "VIF": variance_inflation_factor(v.values, i)})
pd.DataFrame(coef_rows).to_csv(OUT / "Table6_GSE104580_composition_adjusted_models.csv", index=False)
pd.DataFrame(fit_rows).to_csv(OUT / "TableS9_GSE104580_model_fit.csv", index=False)
pd.DataFrame(vif_rows).to_csv(OUT / "TableS10_GSE104580_VIF.csv", index=False)

# GSE89377: the same frozen modules across Normal -> chronic hepatitis -> cirrhosis.
X893 = pd.read_pickle(PROC / "GSE89377_gene_expression.pkl").T
meta893 = pd.read_pickle(PROC / "GSE89377_metadata.pkl").set_index("sample").loc[X893.index]
S893, used893 = {}, {}
for module, genes in MODULES.items():
    avail = [g for g in genes if g in X893.columns and X893[g].std(ddof=0) > 0]
    used893[module] = avail
    S893[module] = pd.concat([z(X893[g]) for g in avail], axis=1).mean(axis=1)
S893 = pd.DataFrame(S893)
S893.insert(0, "sample", S893.index)
S893["disease_group"] = meta893.group.values
S893.to_csv(OUT / "TableS17_GSE89377_module_scores.csv", index=False)
keep893 = meta893.group.isin(["Normal", "Chronic_hepatitis", "Cirrhosis"])
stage893 = meta893.loc[keep893, "group"].map({"Normal": 0, "Chronic_hepatitis": 1, "Cirrhosis": 2})
rows893 = []
for module in MODULES:
    rho, p = stats.spearmanr(X893.loc[keep893, "COL18A1"], S893.loc[keep893, module])
    tr, pt = stats.spearmanr(stage893, S893.loc[keep893, module])
    rows893.append({"module": module, "n_markers_used": len(used893[module]), "markers_used": ";".join(used893[module]),
                    "COL18A1_spearman_rho": rho, "correlation_pvalue": p,
                    "stage_trend_rho": tr, "stage_trend_pvalue": pt, "n": int(keep893.sum())})
mod893 = pd.DataFrame(rows893)
mod893["correlation_padj_BH"] = bh(mod893.correlation_pvalue)
mod893["stage_trend_padj_BH"] = bh(mod893.stage_trend_pvalue)
mod893.to_csv(OUT / "TableS18_GSE89377_microenvironment_modules.csv", index=False)

# Nested CV: fixed feature sets, inner tuning only, no outcome-based probe/feature selection.
reliable = pd.read_csv(OUT / "Table3_GSE104580_collagen.csv")
extended = reliable.loc[reliable.expression_qc_pass.eq(True), "gene"].tolist()
extended = [g for g in extended if g in X.columns]
model_genes = {"M1": ["COL18A1"], "M2": ["COL18A1", "COL4A5"],
               "M3": ["COL18A1", "COL1A1", "COL4A5"], "M4_extended_collagen": extended}
cv_rows, pred_rows = [], []
for model, genes in model_genes.items():
    xx = X[genes].values
    apparent = Pipeline([("scale", StandardScaler()), ("lr", LogisticRegression(C=1, max_iter=3000))])
    apparent.fit(xx, y)
    apparent_auc = roc_auc_score(y, apparent.predict_proba(xx)[:, 1])
    for rep in range(20):
        outer = StratifiedKFold(n_splits=10, shuffle=True, random_state=20261217 + rep)
        oof = np.full(len(y), np.nan)
        inner_cs, fold_aucs = [], []
        for tr, te in outer.split(xx, y):
            inner = StratifiedKFold(n_splits=5, shuffle=True, random_state=91000 + rep)
            pipe = Pipeline([("scale", StandardScaler()), ("lr", LogisticRegression(max_iter=3000))])
            grid = GridSearchCV(pipe, {"lr__C": [0.01, 0.1, 1, 10]}, scoring="roc_auc", cv=inner, n_jobs=1)
            grid.fit(xx[tr], y.values[tr])
            prob = grid.predict_proba(xx[te])[:, 1]
            oof[te] = prob
            fold_aucs.append(roc_auc_score(y.values[te], prob))
            inner_cs.append(grid.best_params_["lr__C"])
        auc = roc_auc_score(y, oof)
        pred = (oof >= .5).astype(int)
        tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
        cv_rows.append({"model": model, "n_genes": len(genes), "genes": ";".join(genes), "repeat": rep+1,
                        "apparent_AUC": apparent_auc, "nested_CV_OOF_AUC": auc, "mean_outer_fold_AUC": np.mean(fold_aucs),
                        "sensitivity_at_0.5": tp/(tp+fn), "specificity_at_0.5": tn/(tn+fp), "median_inner_C": np.median(inner_cs)})
        for sample, truth, prob in zip(X.index, y, oof):
            pred_rows.append({"model": model, "repeat": rep+1, "sample": sample, "response": truth, "OOF_probability": prob})
    print(model, "completed", flush=True)
cv = pd.DataFrame(cv_rows)
cv.to_csv(OUT / "TableS11_nested_CV_repeats.csv", index=False)
pd.DataFrame(pred_rows).to_csv(OUT / "TableS12_nested_CV_predictions.csv", index=False)
summary = cv.groupby("model", sort=False).agg(n_genes=("n_genes", "first"), genes=("genes", "first"),
    apparent_AUC=("apparent_AUC", "first"), nested_CV_AUC_mean=("nested_CV_OOF_AUC", "mean"),
    nested_CV_AUC_SD=("nested_CV_OOF_AUC", "std"), nested_CV_AUC_2_5=("nested_CV_OOF_AUC", lambda v: np.percentile(v, 2.5)),
    nested_CV_AUC_97_5=("nested_CV_OOF_AUC", lambda v: np.percentile(v, 97.5)),
    sensitivity_mean=("sensitivity_at_0.5", "mean"), specificity_mean=("specificity_at_0.5", "mean")).reset_index()
for model in summary.model:
    if model == "M1": continue
    a = cv.loc[cv.model.eq(model)].sort_values("repeat").nested_CV_OOF_AUC.values
    b = cv.loc[cv.model.eq("M1")].sort_values("repeat").nested_CV_OOF_AUC.values
    summary.loc[summary.model.eq(model), "paired_AUC_difference_vs_M1"] = np.mean(a-b)
    summary.loc[summary.model.eq(model), "Wilcoxon_p_vs_M1_exploratory"] = stats.wilcoxon(a, b).pvalue
summary.to_csv(OUT / "Table7_GSE104580_candidate_models_nestedCV.csv", index=False)
(BASE / "results" / "module_definitions.json").write_text(json.dumps(MODULES, ensure_ascii=False, indent=2), encoding="utf-8")
print(summary.to_string(index=False), flush=True)
