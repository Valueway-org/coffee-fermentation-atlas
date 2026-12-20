#!/usr/bin/env python3
"""環境の直し（2026-12-19）。conda の bioconductor-genomeinfodbdata は入れた後の手順（post-link）で
Bioconductor から R のデータの包みを取って入れるが、置き場の名前（# と日本語）で yq の shebang が動かず
（bad interpreter）、包みが入らなかった＝library(dada2) が GenomeInfoDbData が無いと言って止まる。
ここで同じ手順（取得→md5 の照合→R CMD INSTALL）を shebang を通さずに行う。
conda の包みの一覧（env/amplicon_explicit.txt）は変えない。brew は使わない。外への送信なし（公開の GET だけ）。
"""
import hashlib
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ENV = ROOT / "env" / "amplicon"
KEY = "genomeinfodbdata-1.2.13"
d = json.loads((ENV / "share/bioconductor-data-packages/dataURLs.json").read_text())[KEY]
mirrors = {"BIOCONDUCTOR": "https://bioconductor.org", "GALAXY_BIOARCHIVE": "https://bioarchive.galaxyproject.org",
           "GALAXY_DEPOT": "https://depot.galaxyproject.org"}
stage = ROOT / "env" / "biocdata_staging"
stage.mkdir(exist_ok=True)
tar = stage / d["fn"]
ok = tar.exists() and hashlib.md5(tar.read_bytes()).hexdigest() == d["md5"]
for u in d["urls"]:
    if ok:
        break
    head, rest = u.split("/", 1)
    url = mirrors[head] + "/" + rest
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "reanalysis-client/1.0"})
        tar.write_bytes(urllib.request.urlopen(req, timeout=300).read())
        ok = hashlib.md5(tar.read_bytes()).hexdigest() == d["md5"]
        print("取得", url, "md5 一致" if ok else "md5 不一致")
    except Exception as e:
        print("取れない", url, e)
if not ok:
    sys.exit("GenomeInfoDbData を取れなかった")
r = subprocess.run([str(ENV / "bin" / "R"), "CMD", "INSTALL", f"--library={ENV}/lib/R/library", str(tar)],
                   capture_output=True, text=True)
print(r.stdout[-2000:], r.stderr[-2000:])
if r.returncode != 0:
    sys.exit("R CMD INSTALL が失敗")
# 点検：dada2 を読み込めるか（読み込みだけ。データは使わない）
r = subprocess.run([str(ENV / "bin" / "Rscript"), "-e",
                    'suppressPackageStartupMessages(library(dada2)); library(jsonlite); cat("dada2", as.character(packageVersion("dada2")), "GenomeInfoDbData", as.character(packageVersion("GenomeInfoDbData")), "\\n")'],
                   capture_output=True, text=True)
print(r.stdout, r.stderr[-1000:])
sys.exit(r.returncode)
