#!/usr/bin/env python3
"""DL_01: 目録のコア×amplicon の run と、設定決め用の周辺の run（下の extra）を ENA filereport で引き、取得の一覧を作る（read-only）。
出力: 05_reanalysis/00_download_list_v1.tsv（run ごと・ENA のファイル URL・md5・bytes）
      05_reanalysis/03_non_ena_deferred_v1.tsv（ENA に run が無いか、fastq が無い run。この表の run を取る台本は公開に無い）
"""
import csv, json, sys, time, urllib.request, urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CAT = ROOT / "03_catalog" / "public_data_catalog_v1.tsv"
OUT = ROOT / "05_reanalysis"
FIELDS = "run_accession,study_accession,secondary_study_accession,fastq_ftp,fastq_md5,fastq_bytes,base_count,read_count,library_layout,instrument_platform"


def ena_runs(acc):
    q = urllib.parse.urlencode({"accession": acc, "result": "read_run", "fields": FIELDS, "format": "json", "limit": 0})
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + q
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                t = r.read().decode()
                return json.loads(t) if t.strip() else []
        except urllib.error.HTTPError as e:
            if e.code in (204, 400, 404):
                return []
            time.sleep(5 * (i + 1))
        except Exception:
            time.sleep(5 * (i + 1))
    raise RuntimeError("ENA filereport failed: " + acc)


def main():
    rows = list(csv.DictReader(open(CAT, encoding="utf-8"), delimiter="\t"))
    core = [r for r in rows if r["class"] == "コア" and r["assay"] == "amplicon"]
    for r in core:
        r["set"] = "コア"
    # 作成者の決め 2026-12-19 の追加（計画 v5 §3 S2＝internal record, not included・設定決め用の周辺 112 run）
    extra = [r for r in rows if r["class"] == "周辺" and r["assay"] == "amplicon" and (
        r["bioproject"] in ("PRJNA626678", "PRJNA1379250") or (r["bioproject"] == "PRJNA640149" and r["region_std"] == "ITS2"))]
    for r in extra:
        r["set"] = "周辺:設定決め"
    print("extra (周辺:設定決め):", len(extra))
    core = core + extra
    print("core amplicon runs:", len(core), "bases:", sum(int(r["bases"] or 0) for r in core) / 1e9)
    projects = sorted({r["bioproject"] for r in core})
    ena = {}
    for p in projects:
        if not p.startswith("PRJ") or p.startswith("PRJC"):
            print("skip (not INSDC):", p)
            continue
        recs = ena_runs(p)
        print(p, len(recs))
        for x in recs:
            ena[x["run_accession"]] = x
        time.sleep(0.5)
    man, miss = [], []
    for r in core:
        x = ena.get(r["run_accession"])
        if x is None and r["run_accession"][:3] in ("SRR", "ERR", "DRR"):
            got = ena_runs(r["run_accession"])
            x = got[0] if got else None
        if not x or not x.get("fastq_ftp"):
            miss.append({"run_accession": r["run_accession"], "bioproject": r["bioproject"], "set": r["set"], "part": r["part"],
                         "region_std": r["region_std"], "bases": r["bases"],
                         "reason": "ENAにfastqが無い" if x else "ENAにrunが無い"})
            continue
        urls = x["fastq_ftp"].split(";")
        md5s = x["fastq_md5"].split(";")
        byts = x["fastq_bytes"].split(";")
        man.append({"run_accession": r["run_accession"], "bioproject": r["bioproject"], "set": r["set"], "region_std": r["region_std"],
                    "platform": x.get("instrument_platform", ""), "layout": x.get("library_layout", ""),
                    "base_count": x.get("base_count", ""), "read_count": x.get("read_count", ""),
                    "n_files": len(urls), "urls": ";".join("https://" + u for u in urls),
                    "md5": ";".join(md5s), "bytes": ";".join(byts)})
    cols = list(man[0].keys())
    with open(OUT / "00_download_list_v1.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(man)
    with open(OUT / "03_non_ena_deferred_v1.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ["run_accession", "bioproject", "set", "part", "region_std", "bases", "reason"], delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(miss)
    tot = sum(int(b) for m in man for b in m["bytes"].split(";") if b)
    print("ENA OK runs:", len(man), "files bytes total GB:", round(tot / 1e9, 2), "missing:", len(miss))


if __name__ == "__main__":
    main()
