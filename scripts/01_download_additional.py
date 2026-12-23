#!/usr/bin/env python3
from pathlib import Path
import argparse,hashlib,json,time
import requests
BASE=Path(__file__).resolve().parents[1]; RAW=BASE/"data"/"raw"; RAW.mkdir(parents=True,exist_ok=True)
URLS={
 "scmeta":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149614/suppl/GSE149614_HCC.metadata.updated.txt.gz",
 "sccounts":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149614/suppl/GSE149614_HCC.scRNAseq.S71915.count.txt.gz",
 "gse14520":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL3921_series_matrix.txt.gz",
 "gse14520clinical":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/suppl/GSE14520_Extra_Supplement.txt.gz",
 "gse14520gpl571":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL571_series_matrix.txt.gz",
 "GPL571":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL5nnn/GPL571/annot/GPL571.annot.gz",
 "GPL3921":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL3nnn/GPL3921/annot/GPL3921.annot.gz"
}
def download(url,dest):
    if dest.exists() and dest.stat().st_size>1000:
        print("EXISTS",dest.name,dest.stat().st_size,flush=True); return
    tmp=dest.with_suffix(dest.suffix+".part")
    for attempt in range(30):
        start=tmp.stat().st_size if tmp.exists() else 0
        try:
            headers={"Range":f"bytes={start}-"} if start else {}
            with requests.get(url,headers=headers,stream=True,timeout=(30,180)) as r:
                r.raise_for_status(); total=int(r.headers.get("content-length",0))+start; start_time=time.time(); done=start
                # 只有206响应可追加；若服务器忽略Range，则从完整响应重新写入。
                mode="ab" if start and r.status_code==206 else "wb"
                if mode=="wb": done=0; total=int(r.headers.get("content-length",0))
                with open(tmp,mode) as f:
                    for chunk in r.iter_content(1024*1024):
                        if chunk: f.write(chunk); done+=len(chunk)
                        if done and (done//(20*1024*1024))!=((done-len(chunk))//(20*1024*1024)):
                            print(dest.name,f"{done/1e6:.1f} MB",f"{done/max(1,total):.1%}",f"{(done-start)/max(1,time.time()-start_time)/1e6:.2f} MB/s",flush=True)
            if total and done!=total: raise IOError(f"size mismatch {done}/{total}")
            tmp.replace(dest); return
        except Exception as e:
            print("RESUME RETRY",attempt+1,"saved_MB",round(tmp.stat().st_size/1e6,1) if tmp.exists() else 0,str(e),flush=True); time.sleep(3)
    raise RuntimeError(f"download failed after resumable attempts: {url}")
def main():
    p=argparse.ArgumentParser(); p.add_argument("target",choices=list(URLS)); args=p.parse_args()
    dest=RAW/URLS[args.target].rsplit("/",1)[-1]; download(URLS[args.target],dest)
    h=hashlib.sha256()
    with open(dest,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    rec={"dataset":args.target,"file":dest.name,"url":URLS[args.target],"bytes":dest.stat().st_size,"sha256":h.hexdigest(),"downloaded_at":time.strftime("%Y-%m-%dT%H:%M:%S")}
    (RAW/f"{dest.name}.download.json").write_text(json.dumps(rec,indent=2),encoding="utf-8"); print(json.dumps(rec,indent=2),flush=True)
if __name__=="__main__": main()
