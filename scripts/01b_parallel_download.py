#!/usr/bin/env python3
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,math,subprocess,time
import requests
BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"
url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149614/suppl/GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
dest=RAW/"GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
total=165349783  # 先前由官方HEAD和206 Content-Range共同确认；HEAD暂时超时不妨碍断点续传。
try:
    r=requests.head(url,allow_redirects=True,timeout=60); r.raise_for_status()
    assert int(r.headers["content-length"])==total, "Official file size changed"
except Exception as exc:
    print("HEAD unavailable; using previously verified byte size",total,"error",str(exc),flush=True)
workers=8; step=math.ceil(total/workers); old=RAW/(dest.name+".part")
if old.exists() and not (RAW/(dest.name+".seg00.part")).exists():
    # 保留已有首段，但不得超过首段范围。
    if old.stat().st_size<=step: (RAW/(dest.name+".seg00.part")).write_bytes(old.read_bytes())
def fetch_range(label,start,end):
    expected=end-start+1; part=RAW/(dest.name+f".{label}.part")
    attempts=0
    while not part.exists() or part.stat().st_size<expected:
        current=part.stat().st_size if part.exists() else 0
        print("DOWNLOADING",label,"current",current,"target",expected,flush=True)
        try:
            with requests.get(url,headers={"Range":f"bytes={start+current}-{end}"},stream=True,timeout=(20,120)) as r:
                if r.status_code!=206 or not (r.headers.get("Content-Range") or "").startswith(f"bytes {start+current}-"):
                    raise IOError(f"{label} invalid range response: {r.status_code} {r.headers.get('Content-Range')}")
                with open(part,"ab" if current else "wb") as out:
                    for chunk in r.iter_content(64*1024):
                        if chunk: out.write(chunk)
            attempts=0
        except Exception as exc:
            attempts+=1
            if attempts>100: raise
            print("RETRY",label,"attempt",attempts,"error",str(exc),flush=True)
            # 对官方服务器的503限流采用长退避，不进行紧密重试。
            time.sleep(min(300,30*attempts) if "503" in str(exc) else min(60,5*attempts))
    if part.stat().st_size!=expected: raise IOError(f"{label} wrong size")
    print("RANGE OK",label,expected,flush=True); return part
# 固定保留每个原始分段已完成的字节，仅把其剩余范围再分成两个并行任务。
jobs=[]; original_parts=[]
for i in range(workers):
    start=i*step; end=min(total-1,(i+1)*step-1); base=RAW/(dest.name+f".seg{i:02d}.part")
    current=base.stat().st_size if base.exists() else 0; expected=end-start+1
    if current>expected: raise IOError(f"original segment {i} exceeds expected size")
    original_parts.append((base,current,expected))
    if current<expected:
        remaining_start=start+current; split=remaining_start+(end-remaining_start+1)//2
        jobs.append((f"seg{i:02d}.remA",remaining_start,split-1))
        jobs.append((f"seg{i:02d}.remB",split,end))
with ThreadPoolExecutor(max_workers=4) as ex: list(ex.map(lambda j:fetch_range(*j),jobs))
tmp=dest.with_suffix(".gz.combine")
with open(tmp,"wb") as out:
    for i,(base,current,expected) in enumerate(original_parts):
        with open(base,"rb") as f: out.write(f.read(current))
        if current<expected:
            for suffix in ["remA","remB"]:
                p=RAW/(dest.name+f".seg{i:02d}.{suffix}.part")
                with open(p,"rb") as f:
                    for chunk in iter(lambda:f.read(1024*1024),b""): out.write(chunk)
if tmp.stat().st_size!=total: raise IOError("combined size mismatch")
tmp.replace(dest)
h=hashlib.sha256()
with open(dest,"rb") as f:
    for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
rec={"dataset":"GSE149614","file":dest.name,"url":url,"bytes":total,"sha256":h.hexdigest(),"parallel_segments":workers,"completed_at":time.strftime("%Y-%m-%dT%H:%M:%S")}
(RAW/(dest.name+".download.json")).write_text(json.dumps(rec,indent=2),encoding="utf-8")
print(json.dumps(rec,indent=2),flush=True)
