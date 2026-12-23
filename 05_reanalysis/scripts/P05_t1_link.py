#!/usr/bin/env python3
"""S3 の技術の点検 (t1)＝run と試料の記号の結び付きが、目録と ENA の記録で一致するか。

ENA の read_run の表（公開の read-only）から run・BioSample・試料の記号・ライブラリの名を引き、
目録（03_catalog/public_data_catalog_v1.tsv）の run_accession・biosample・sample_alias と run ごとに照らす。
配列は読まない。名前付けもしない。
判定：全部の run で BioSample と試料の記号が一致＝合格。1 つでも違う＝その研究×領域を止める（手順書 §4）。
出力：out/<bioproject>/t1_link.tsv と画面の 1 行
使い方：python3 -I P05_t1_link.py <bioproject>
"""
import csv
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CATALOG = ROOT.parent / "03_catalog" / "public_data_catalog_v1.tsv"
proj = sys.argv[1]
url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + proj +
       "&result=read_run&fields=run_accession,sample_accession,secondary_sample_accession,sample_alias,"
       "sample_title,library_name,experiment_alias&format=tsv")
req = urllib.request.Request(url, headers={"User-Agent": "reanalysis-client/1.0"})
txt = urllib.request.urlopen(req, timeout=120).read().decode()
ena = {r["run_accession"]: r for r in csv.DictReader(txt.splitlines(), delimiter="\t")}
with open(CATALOG) as f:
    cat = [r for r in csv.DictReader(f, delimiter="\t") if r["bioproject"] == proj]
out = ROOT / "out" / proj
out.mkdir(parents=True, exist_ok=True)
bad = 0
with open(out / "t1_link.tsv", "w") as w:
    w.write("run\tregion\tcat_biosample\tena_biosample\tcat_alias\tena_alias\tena_title\tena_library\tbiosample_ok\talias_ok\n")
    for r in sorted(cat, key=lambda x: x["run_accession"]):
        e = ena.get(r["run_accession"])
        if e is None:
            w.write(f"{r['run_accession']}\t{r['region_std']}\t{r['biosample']}\t-\t{r['sample_alias']}\t-\t-\t-\tENAに無い\tENAに無い\n")
            bad += 1
            continue
        bs_ok = r["biosample"] in (e["sample_accession"], e["secondary_sample_accession"])
        # 試料の記号は ENA の sample_alias・sample_title・library_name・experiment_alias のどれかに含まれれば一致（提出者の書き方が欄で違うため）
        al = r["sample_alias"]
        al_ok = bool(al) and any(al == v or al in v for v in (e["sample_alias"], e["sample_title"], e["library_name"], e["experiment_alias"]))
        bad += (not bs_ok) + (not al_ok)
        w.write("\t".join([r["run_accession"], r["region_std"], r["biosample"], e["sample_accession"], al, e["sample_alias"],
                           e["sample_title"], e["library_name"], str(bs_ok), str(al_ok)]) + "\n")
extra = sorted(set(ena) - {r["run_accession"] for r in cat})
print(f"t1 {proj}: 目録 {len(cat)} run・ENA {len(ena)} run・食い違い {bad}・目録に無い ENA の run {len(extra)} → {'合格' if bad == 0 else '止める'}")
