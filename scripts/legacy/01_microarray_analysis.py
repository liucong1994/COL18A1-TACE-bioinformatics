#!/usr/bin/env python3
"""GSE89377/GSE104580可复现分析：样本质控、预设探针规则、胶原筛选与AUC。"""
from pathlib import Path
import csv, gzip, json, time
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import requests

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
OUT = BASE / "results"
TABLES = OUT / "tables"
FULL = OUT / "full_tables"
for p in [OUT, TABLES, FULL, BASE / "data" / "processed"]:
    p.mkdir(parents=True, exist_ok=True)

COLS = ["COL1A1","COL1A2","COL2A1","COL3A1","COL4A1","COL4A2","COL4A3","COL4A4",
        "COL4A5","COL4A6","COL5A1","COL5A2","COL5A3","COL6A1","COL6A2","COL6A3",
        "COL6A5","COL6A6","COL7A1","COL8A1","COL8A2","COL9A1","COL9A2","COL9A3",
        "COL10A1","COL11A1","COL11A2","COL12A1","COL13A1","COL14A1","COL15A1",
        "COL16A1","COL17A1","COL18A1","COL19A1","COL20A1","COL21A1","COL22A1",
        "COL23A1","COL24A1","COL25A1","COL26A1","COL27A1","COL27A2","COL28A1"]
(BASE / "data" / "collagen_genes_v1.txt").write_text("\n".join(COLS) + "\n", encoding="utf-8")


def load_series(path):
    samples, titles, rows, meta = [], [], [], []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title"):
                titles = next(csv.reader([line], delimiter="\t", quotechar='"'))[1:]
            elif line.startswith("!Sample_platform_id"):
                meta.append(line)
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = next(csv.reader([next(f)], delimiter="\t", quotechar='"'))
                samples = header[1:]
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table and line and not line.startswith("!"):
                vals = next(csv.reader([line], delimiter="\t", quotechar='"'))
                if len(vals) == len(samples) + 1:
                    rows.append(vals)
    expr = pd.DataFrame(rows, columns=["probe"] + samples).set_index("probe").apply(pd.to_numeric, errors="coerce")
    return expr, samples, titles, meta


def load_illumina_annotation(path):
    rows, header, in_table = [], None, False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and line:
                vals = next(csv.reader([line], delimiter="\t", quotechar='"'))
                if len(vals) < len(header):
                    vals += [""] * (len(header) - len(vals))
                rows.append(vals[:len(header)])
    ann = pd.DataFrame(rows, columns=header).set_index(header[0])
    sym_col = next((c for c in ann.columns if c.lower() in ["symbol", "gene symbol", "gene_symbol"]), ann.columns[2])
    symbols = ann[sym_col].fillna("").astype(str).str.split(" /// ").str[0].str.strip()
    return symbols[symbols.ne("") & symbols.ne("---")]


def mygene_map(ids, scope):
    cache = BASE / "data" / f"mygene_{scope.replace('.', '_')}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    mapping = {}
    ids = list(ids)
    for i in range(0, len(ids), 1000):
        chunk = ids[i:i+1000]
        for attempt in range(4):
            try:
                r = requests.post("https://mygene.info/v3/query", data={
                    "q": ",".join(chunk), "scopes": scope, "fields": "symbol", "species": "human"}, timeout=(30, 120))
                r.raise_for_status()
                for rec in r.json():
                    q = rec.get("query")
                    if not rec.get("notfound") and rec.get("symbol") and q not in mapping:
                        mapping[q] = rec["symbol"]
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(3 * (attempt + 1))
        print(f"MyGene {scope}: {min(i+1000,len(ids))}/{len(ids)}", flush=True)
        time.sleep(0.12)
    cache.write_text(json.dumps(mapping, ensure_ascii=False), encoding="utf-8")
    return mapping


def maybe_log2(expr, name):
    q = np.nanquantile(expr.values, [0, .25, .5, .75, .99, 1])
    decision = "already_log2_like"
    if q[-1] > 100:
        expr = np.log2(expr.clip(lower=0) + 1)
        decision = "log2(x+1)_applied"
    qc = {"dataset": name, "transform": decision, "quantiles_before": q.tolist(),
          "n_probes": int(expr.shape[0]), "n_samples": int(expr.shape[1]),
          "missing_fraction": float(expr.isna().mean().mean())}
    return expr, qc


def welch_stats(a, b):
    """case a minus control b; effect, CI, Welch p."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b) if a.shape == b.shape else None
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    ma, mb = np.mean(a), np.mean(b)
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    na, nb = len(a), len(b)
    se = np.sqrt(va / na + vb / nb)
    effect = ma - mb
    if se == 0:
        return effect, np.nan, np.nan, np.nan
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    crit = stats.t.ppf(.975, df)
    p = 2 * stats.t.sf(abs(effect / se), df)
    return effect, effect - crit * se, effect + crit * se, p


def bh(p):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.sum():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def auc_response(score, response):
    score = np.asarray(score, float); response = np.asarray(response, int)
    ok = np.isfinite(score) & np.isfinite(response)
    score, response = score[ok], response[ok]
    n1 = int(response.sum()); n0 = len(response) - n1
    ranks = stats.rankdata(score)
    return float((ranks[response == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def bootstrap_auc(score, response, seed, nboot=2000):
    rng = np.random.default_rng(seed)
    score = np.asarray(score, float); response = np.asarray(response, int)
    i1 = np.flatnonzero(response == 1); i0 = np.flatnonzero(response == 0)
    vals = []
    for _ in range(nboot):
        idx = np.r_[rng.choice(i1, len(i1), replace=True), rng.choice(i0, len(i0), replace=True)]
        vals.append(auc_response(score[idx], response[idx]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def collapse_highest_mean(expr, symbols):
    mapped = symbols.reindex(expr.index).fillna("")
    mean = expr.mean(axis=1, skipna=True)
    work = pd.DataFrame({"symbol": mapped, "mean": mean})
    chosen = work[work.symbol.ne("")].sort_values(["symbol", "mean"], ascending=[True, False])
    chosen = chosen.drop_duplicates("symbol")
    return chosen.index.to_series(index=chosen.symbol).to_dict()


def process_89377():
    name = "GSE89377"
    expr, samples, titles, platform = load_series(RAW / f"{name}_series_matrix.txt.gz")
    expr, qc = maybe_log2(expr, name)
    symbols = load_illumina_annotation(RAW / "GPL6947.annot.gz")
    def group(t):
        if t.startswith("N"): return "Normal"
        if t.startswith(("FH", "FL", "CH")): return "Chronic_hepatitis"
        if t.startswith("CS"): return "Cirrhosis"
        if t.startswith(("DL", "DH")): return "Dysplastic_nodule"
        return "Early_HCC"
    meta = pd.DataFrame({"sample": samples, "title": titles, "group": [group(t) for t in titles]})
    meta.to_csv(TABLES / "TableS1_GSE89377_samples.csv", index=False)
    qc.update({"platform": platform, "groups": meta.group.value_counts().to_dict(),
               "probe_selection": "highest_mean_expression_across_all_samples", "qc_expression_threshold": 6.0})
    chosen = collapse_highest_mean(expr, symbols)
    genes = [g for g in chosen if g in COLS]
    N = meta.loc[meta.group.eq("Normal"), "sample"].tolist()
    CH = meta.loc[meta.group.eq("Chronic_hepatitis"), "sample"].tolist()
    CS = meta.loc[meta.group.eq("Cirrhosis"), "sample"].tolist()
    stage_samples = N + CH + CS
    stage = np.r_[np.zeros(len(N)), np.ones(len(CH)), np.full(len(CS), 2)]
    rows, all_probe_rows = [], []
    for g in COLS:
        probes = symbols[symbols.eq(g)].index.intersection(expr.index).tolist()
        for p in probes:
            v = expr.loc[p]
            e, lo, hi, pv = welch_stats(v[CS].values, v[N].values)
            all_probe_rows.append({"gene": g, "probe": p, "mean_expression": v.mean(),
                                   "CS_vs_N_log2FC": e, "CS_vs_N_p": pv})
        if g not in chosen:
            rows.append({"gene": g, "status": "not_mapped"}); continue
        p = chosen[g]; v = expr.loc[p]
        cs = welch_stats(v[CS].values, v[N].values)
        ch = welch_stats(v[CH].values, v[N].values)
        rho, ptr = stats.spearmanr(stage, v[stage_samples].values)
        rows.append({"gene": g, "probe": p, "status": "tested", "n_Normal": len(N), "n_CH": len(CH), "n_Cirrhosis": len(CS),
                     "mean_expression": v.mean(), "detection_rate": (v >= 6).mean(),
                     "mean_Normal": v[N].mean(), "mean_CH": v[CH].mean(), "mean_Cirrhosis": v[CS].mean(),
                     "CH_vs_Normal_log2FC": ch[0], "CH_log2FC_CI_low": ch[1], "CH_log2FC_CI_high": ch[2], "CH_pvalue": ch[3],
                     "Cirrhosis_vs_Normal_log2FC": cs[0], "CS_log2FC_CI_low": cs[1], "CS_log2FC_CI_high": cs[2], "CS_pvalue": cs[3],
                     "stage_trend_rho": rho, "trend_pvalue": ptr})
    col = pd.DataFrame(rows)
    tested = col.status.eq("tested")
    col.loc[tested, "CH_padj_collagen"] = bh(col.loc[tested, "CH_pvalue"])
    col.loc[tested, "CS_padj_collagen"] = bh(col.loc[tested, "CS_pvalue"])
    col.loc[tested, "trend_padj_collagen"] = bh(col.loc[tested, "trend_pvalue"])
    col["expression_qc_pass"] = tested & (col.mean_expression >= 6) & (col.detection_rate >= .5)
    col.to_csv(TABLES / "Table2_GSE89377_collagen.csv", index=False)
    pd.DataFrame(all_probe_rows).to_csv(TABLES / "TableS4_GSE89377_probe_sensitivity.csv", index=False)
    expr.loc[[chosen[g] for g in genes]].rename(index={chosen[g]: g for g in genes}).to_csv(BASE / "data" / "processed" / "GSE89377_collagen_expression.csv")
    # Genome-wide collapsed-gene inference for context and BH adjustment.
    all_rows = []
    for g, p in chosen.items():
        v = expr.loc[p]
        cs = welch_stats(v[CS].values, v[N].values)
        ch = welch_stats(v[CH].values, v[N].values)
        rho, ptr = stats.spearmanr(stage, v[stage_samples].values)
        all_rows.append({"gene": g, "probe": p, "mean_expression": v.mean(), "CH_log2FC": ch[0], "CH_pvalue": ch[3],
                         "CS_log2FC": cs[0], "CS_pvalue": cs[3], "trend_rho": rho, "trend_pvalue": ptr})
    full = pd.DataFrame(all_rows)
    full["QC_pass"] = full.mean_expression >= 6
    for prefix, pcol in [("CH", "CH_pvalue"), ("CS", "CS_pvalue"), ("trend", "trend_pvalue")]:
        full[prefix + "_padj"] = np.nan
        ok = full.QC_pass & full[pcol].notna()
        full.loc[ok, prefix + "_padj"] = bh(full.loc[ok, pcol])
    full.to_csv(FULL / "GSE89377_genewise_statistics.csv", index=False)
    matrix = expr.loc[[chosen[g] for g in chosen]].copy()
    matrix.index = list(chosen.keys())
    matrix.to_pickle(BASE / "data" / "processed" / "GSE89377_gene_expression.pkl")
    meta.to_pickle(BASE / "data" / "processed" / "GSE89377_metadata.pkl")
    pd.Series(chosen, name="probe").to_csv(BASE / "data" / "processed" / "GSE89377_selected_probes.csv")
    lookup = full.set_index("gene")
    for c in ["CS_padj", "CH_padj", "trend_padj"]:
        col[c + "_genomewide"] = col.gene.map(lookup[c])
    col.to_csv(TABLES / "Table2_GSE89377_collagen.csv", index=False)
    qc["n_genome_wide_qc_genes"] = int(full.QC_pass.sum())
    qc["n_CS_DEG_padj05_absFC05"] = int(((full.CS_padj < .05) & (full.CS_log2FC.abs() > .5)).sum())
    return qc


def process_104580():
    name = "GSE104580"
    expr, samples, titles, platform = load_series(RAW / f"{name}_series_matrix.txt.gz")
    expr, qc = maybe_log2(expr, name)
    mapping = mygene_map(expr.index.tolist(), "reporter")
    symbols = pd.Series(mapping).reindex(expr.index).fillna("")
    meta = pd.DataFrame({"sample": samples, "title": titles,
                         "group": ["Nonresponse" if "Non" in t else "Response" for t in titles]})
    meta.to_csv(TABLES / "TableS2_GSE104580_samples.csv", index=False)
    qc.update({"platform": platform, "groups": meta.group.value_counts().to_dict(),
               "probe_selection": "highest_mean_expression_across_all_samples", "qc_expression_threshold": 4.0})
    chosen = collapse_highest_mean(expr, symbols)
    R = meta.loc[meta.group.eq("Response"), "sample"].tolist()
    NR = meta.loc[meta.group.eq("Nonresponse"), "sample"].tolist()
    y = meta.set_index("sample").loc[R + NR, "group"].eq("Response").astype(int).values
    rows, all_probe_rows = [], []
    for gi, g in enumerate(COLS):
        probes = symbols[symbols.eq(g)].index.intersection(expr.index).tolist()
        for p in probes:
            v = expr.loc[p]
            e, lo, hi, pv = welch_stats(v[NR].values, v[R].values)
            all_probe_rows.append({"gene": g, "probe": p, "mean_expression": v.mean(), "NR_vs_R_log2FC": e, "pvalue": pv})
        if g not in chosen:
            rows.append({"gene": g, "status": "not_mapped"}); continue
        p = chosen[g]; v = expr.loc[p]
        nr = welch_stats(v[NR].values, v[R].values)
        auc = auc_response(v[R + NR].values, y)
        lo, hi = bootstrap_auc(v[R + NR].values, y, 20261217 + gi)
        rows.append({"gene": g, "probe": p, "status": "tested", "n_Response": len(R), "n_Nonresponse": len(NR),
                     "mean_expression": v.mean(), "detection_rate": (v >= 4).mean(), "mean_Response": v[R].mean(), "mean_Nonresponse": v[NR].mean(),
                     "NR_vs_Response_log2FC": nr[0], "log2FC_CI_low": nr[1], "log2FC_CI_high": nr[2], "pvalue": nr[3],
                     "AUC_response": auc, "AUC_CI_low": lo, "AUC_CI_high": hi})
    col = pd.DataFrame(rows)
    tested = col.status.eq("tested")
    col.loc[tested, "padj_collagen"] = bh(col.loc[tested, "pvalue"])
    col["expression_qc_pass"] = tested & (col.mean_expression >= 4) & (col.detection_rate >= .5)
    pd.DataFrame(all_probe_rows).to_csv(TABLES / "TableS5_GSE104580_probe_sensitivity.csv", index=False)
    all_rows = []
    for g, p in chosen.items():
        v = expr.loc[p]
        e, lo, hi, pv = welch_stats(v[NR].values, v[R].values)
        all_rows.append({"gene": g, "probe": p, "mean_expression": v.mean(), "NR_vs_R_log2FC": e,
                         "CI_low": lo, "CI_high": hi, "pvalue": pv})
    full = pd.DataFrame(all_rows)
    full["QC_pass"] = full.mean_expression >= 4
    full["padj"] = np.nan
    ok = full.QC_pass & full.pvalue.notna()
    full.loc[ok, "padj"] = bh(full.loc[ok, "pvalue"])
    full.to_csv(FULL / "GSE104580_genewise_statistics.csv", index=False)
    col["padj_genomewide"] = col.gene.map(full.set_index("gene").padj)
    col.to_csv(TABLES / "Table3_GSE104580_collagen.csv", index=False)
    # Save complete gene-level expression for modules/models.
    matrix = expr.loc[[chosen[g] for g in chosen]].copy()
    matrix.index = list(chosen.keys())
    matrix.to_pickle(BASE / "data" / "processed" / "GSE104580_gene_expression.pkl")
    meta.to_pickle(BASE / "data" / "processed" / "GSE104580_metadata.pkl")
    pd.Series(chosen, name="probe").to_csv(BASE / "data" / "processed" / "GSE104580_selected_probes.csv")
    qc["n_genome_wide_qc_genes"] = int(full.QC_pass.sum())
    qc["n_NR_vs_R_DEG_padj05_absFC05"] = int(((full.padj < .05) & (full.NR_vs_R_log2FC.abs() > .5)).sum())
    return qc


def main():
    qcs = [process_89377(), process_104580()]
    (OUT / "qc_summary.json").write_text(json.dumps(qcs, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(qcs, ensure_ascii=False, indent=2), flush=True)

if __name__ == "__main__":
    main()
