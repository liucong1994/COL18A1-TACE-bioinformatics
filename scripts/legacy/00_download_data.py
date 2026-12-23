#!/usr/bin/env python3
"""下载本研究公共数据并记录来源、日期与SHA256。仅下载，不修改原始文件。"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, time
import requests

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE89377_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89377/matrix/GSE89377_series_matrix.txt.gz",
    "GPL6947.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz",
    "GSE104580_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104580/matrix/GSE104580_series_matrix.txt.gz",
    "GSE125449_Set2_barcodes.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125449/suppl/GSE125449_Set2_barcodes.tsv.gz",
    "GSE125449_Set2_genes.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125449/suppl/GSE125449_Set2_genes.tsv.gz",
    "GSE125449_Set2_matrix.mtx.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125449/suppl/GSE125449_Set2_matrix.mtx.gz",
    "GSE125449_Set2_samples.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125449/suppl/GSE125449_Set2_samples.txt.gz",
    "TCGA.LIHC.sampleMap_HiSeqV2.gz": "https://tcga.xenahubs.net/download/TCGA.LIHC.sampleMap/HiSeqV2.gz",
    "TCGA.LIHC.sampleMap_LIHC_clinicalMatrix": "https://tcga.xenahubs.net/download/TCGA.LIHC.sampleMap/LIHC_clinicalMatrix",
    "GSE156626_nanostring_comb_SNR_wFetal.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156626/suppl/GSE156626_nanostring_comb_SNR_wFetal.csv.gz",
    "GSE156626_nanostring_sampleinfo_wFetal.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156626/suppl/GSE156626_nanostring_sampleinfo_wFetal.csv.gz",
}

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def download(name, url):
    dest = RAW / name
    if dest.exists() and dest.stat().st_size > 100:
        print(f"EXISTS {name} {dest.stat().st_size/1e6:.1f} MB", flush=True)
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, 4):
        try:
            print(f"GET {name} attempt={attempt}", flush=True)
            with requests.get(url, stream=True, timeout=(30, 180)) as r:
                r.raise_for_status()
                with part.open("wb") as f:
                    for chunk in r.iter_content(1024 * 1024):
                        if chunk:
                            f.write(chunk)
            if part.stat().st_size < 100:
                raise RuntimeError("downloaded file is unexpectedly small")
            part.replace(dest)
            print(f"DONE {name} {dest.stat().st_size/1e6:.1f} MB", flush=True)
            return dest
        except Exception as exc:
            print(f"ERROR {name}: {exc}", flush=True)
            if attempt == 3:
                raise
            time.sleep(5 * attempt)
    return dest

manifest = []
for name, url in URLS.items():
    try:
        p = download(name, url)
        manifest.append({"file": name, "url": url, "bytes": p.stat().st_size,
                         "sha256": sha256(p), "status": "downloaded"})
    except Exception as exc:
        manifest.append({"file": name, "url": url, "status": "failed", "error": str(exc)})
        print(f"SKIP_FAILED {name}: {exc}", flush=True)

record = {"downloaded_at_utc": datetime.now(timezone.utc).isoformat(), "files": manifest}
(BASE / "data" / "download_manifest.json").write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps({m["file"]: m["status"] for m in manifest}, ensure_ascii=False, indent=2), flush=True)
