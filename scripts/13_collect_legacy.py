#!/usr/bin/env python3
from pathlib import Path
import shutil
BASE=Path(__file__).resolve().parents[1]; ROOT=BASE.parent; OLD=ROOT/"生信分析_论文级成果包"
# 保留真实公共数据分析代码与结果，不复制运行环境或原始大文件。
shutil.copytree(OLD/"scripts",BASE/"scripts"/"legacy",dirs_exist_ok=True)
for folder in ["tables","full_tables"]:
    shutil.copytree(OLD/"results"/folder,BASE/"results"/("legacy_"+folder),dirs_exist_ok=True)
for p in (OLD/"results").glob("*.json"): shutil.copyfile(p,BASE/"results"/p.name)
for p in [OLD/"data"/"collagen_genes_v1.txt",OLD/"data"/"download_manifest.json"]:
    shutil.copyfile(p,BASE/"data"/p.name)
shutil.copytree(ROOT/"虚拟敲除_COL18A1"/"results",BASE/"results"/"virtual_knockout",dirs_exist_ok=True)
# 图件重命名但不改变内容。
for ext in ["png","pdf","svg","tiff"]:
    shutil.copyfile(OLD/"figures"/f"FigS2_probe_sensitivity.{ext}",BASE/"figures"/f"FigS1_Probe_sensitivity.{ext}")
    shutil.copyfile(ROOT/"虚拟敲除_COL18A1"/"figures"/f"Fig8_COL18A1_virtual_knockout.{ext}",BASE/"figures"/f"FigS5_COL18A1_virtual_knockout.{ext}")
print("Legacy scripts, complete real results and supplementary figures collected")
