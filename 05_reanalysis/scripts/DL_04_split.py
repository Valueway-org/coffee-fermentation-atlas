#!/usr/bin/env python3
"""DL_04: 混在の研究のリードを、先頭のプライマーで 16S と ITS に分ける。既定は PRJEB14106・PRJNA940080・PRJNA1530974 の 3 つ。
公開の 04_mixed_run_split_v1.tsv は、引数で足した物を含む 7 つ（うち 23 run は混在でないと決まった）。
入力の 01_download_log_v1.tsv は DL_03 と同じ（use などの列が要る）。
- 対のリードは R1・R2 のどちらかで当たったプライマーのマーカーで決める。両方が当たって食い違う物と、どちらも当たらない物は other。
- 対でないファイル（ERRxxx.fastq.gz）は 1 本ずつ同じ様に分ける。
出力: split_fastq/<bioproject>/<run>_{16S,ITS,other}[_1|_2].fastq.gz
記録: 04_mixed_run_split_v1.tsv
元のファイルは変えない。
"""
import csv, gzip, sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from DL_primer import hit, read_fastq, BY  # noqa: E402

BASE = Path(__file__).resolve().parents[1]
MIXED = ["PRJEB14106", "PRJNA940080", "PRJNA1530974"]
OUT = BASE / "split_fastq"


def mk(name):
    if not name:
        return None
    m = BY[name]["marker"]
    return m if m in ("16S", "ITS") else "other"


def opener(path):
    return gzip.open(path, "wt", compresslevel=4)


def split_pair(run, bp, f1, f2):
    d = OUT / bp; d.mkdir(parents=True, exist_ok=True)
    outs = {(k, e): opener(d / f"{run}_{k}_{e}.fastq.gz") for k in ("16S", "ITS", "other") for e in (1, 2)}
    cnt, prim = Counter(), Counter()
    for (h1, s1, q1), (h2, s2, q2) in zip(read_fastq(f1), read_fastq(f2)):
        a, b = hit(s1), hit(s2)
        ma, mb = mk(a), mk(b)
        ks = {x for x in (ma, mb) if x}
        k = ks.pop() if len(ks) == 1 else "other"
        cnt[k] += 1
        prim[(a or "-") + "/" + (b or "-")] += 1
        if a is None and b is None:
            cnt["_nohit"] += 1  # 対の両方がどのプライマー（直後の保存配列を含む）にも当たらない
        outs[(k, 1)].write(f"{h1}\n{s1}\n+\n{q1}\n")
        outs[(k, 2)].write(f"{h2}\n{s2}\n+\n{q2}\n")
    for o in outs.values():
        o.close()
    return cnt, prim


def split_single(run, bp, f, tag):
    d = OUT / bp; d.mkdir(parents=True, exist_ok=True)
    outs = {k: opener(d / f"{run}_{k}{tag}.fastq.gz") for k in ("16S", "ITS", "other")}
    cnt, prim = Counter(), Counter()
    for h, s, q in read_fastq(f):
        a = hit(s)
        k = mk(a) or "other"
        cnt[k] += 1
        prim[a or "-"] += 1
        if a is None:
            cnt["_nohit"] += 1
        outs[k].write(f"{h}\n{s}\n+\n{q}\n")
    for o in outs.values():
        o.close()
    return cnt, prim


def main(projects=None, region=None):
    """projects・region を渡すとその BioProject（とその region_std）だけ分ける（例: PRJEB29145 16S-V4・作成者の決め 2026-12-19）。"""
    projects = projects or MIXED
    # 01_download_log_v1.tsv（DL_09 が束ねた物）の use=yes・check_ok=True のファイル
    runs = {}
    for r in csv.DictReader(open(BASE / "01_download_log_v1.tsv", encoding="utf-8"), delimiter="\t"):
        if r["use"] == "yes" and r["bioproject"] in projects and (region is None or r["region_std"] == region):
            g = runs.setdefault(r["run_accession"], {"run_accession": r["run_accession"], "bioproject": r["bioproject"], "files": [], "ok": True})
            g["files"].append(BASE / r["file"]); g["ok"] = g["ok"] and r["check_ok"] == "True"
    rows = []
    done = set()
    logp = BASE / "04_mixed_run_split_v1.tsv"
    if logp.exists():
        for r in csv.DictReader(open(logp, encoding="utf-8"), delimiter="\t"):
            rows.append(r); done.add(r["run_accession"] + "|" + r["file"])
    for m in runs.values():
        files = m["files"]
        if not m["ok"]:
            print("check NG:", m["run_accession"]); continue
        run, bp = m["run_accession"], m["bioproject"]
        f1 = [f for f in files if f.name.endswith("_1.fastq.gz")]
        f2 = [f for f in files if f.name.endswith("_2.fastq.gz")]
        single = [f for f in files if f not in f1 + f2]
        jobs = []
        if f1 and f2:
            jobs.append(("pair", f1[0].name + "+" + f2[0].name, lambda: split_pair(run, bp, f1[0], f2[0])))
        for s in single:
            jobs.append(("single", s.name, lambda s=s: split_single(run, bp, s, "_single" if f1 else "")))
        for kind, fname, fn in jobs:
            if run + "|" + fname in done:
                continue
            cnt, prim = fn()
            tot = sum(v for k_, v in cnt.items() if not k_.startswith("_"))
            rows.append({"run_accession": run, "bioproject": bp, "file": fname, "kind": kind, "reads": tot,
                         "n_16S": cnt["16S"], "n_ITS": cnt["ITS"], "n_other": cnt["other"],
                         "frac_16S": f"{cnt['16S']/max(1,tot):.3f}", "frac_ITS": f"{cnt['ITS']/max(1,tot):.3f}",
                         "top_primers": ",".join(f"{a}={b}" for a, b in prim.most_common(5)),
                         "n_nohit": cnt["_nohit"], "frac_nohit": f"{cnt['_nohit']/max(1,tot):.3f}"})
            print(run, fname, dict(cnt), flush=True)
            with open(logp, "w", encoding="utf-8", newline="") as fo:
                w = csv.DictWriter(fo, list(dict.fromkeys(k for r_ in rows for k in r_)), delimiter="\t", lineterminator="\n", restval=""); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1:2] or None, sys.argv[2] if len(sys.argv) > 2 else None)
