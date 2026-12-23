#!/usr/bin/env python3
"""試し通しの fastq を ENA から取る（公開の read-only・HTTPS）。

置き場の約束（DL_* の台本と共通）：05_reanalysis/raw_fastq/<bioproject>/<run>_1.fastq.gz（対なら _2 も）。
単のリードは ENA の名前のまま <run>.fastq.gz に置く（DL_02_fetch.py の置き方と同じ。P10 が _1 と両方を読む）。
md5 は ENA の filereport の値と照らす。既に有って md5 が合うファイルは取り直さない。
使い方：python3 -I P03_fetch_fastq.py PRJEB67468 [並列数]
出力：raw_fastq/<bioproject>/00_filereport.tsv（ENA の表）・00_download_log.tsv
"""
import hashlib
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIELDS = "run_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,instrument_model"


def get(url, dest=None):
    req = urllib.request.Request(url, headers={"User-Agent": "reanalysis-client/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                if dest is None:
                    return r.read()
                tmp = dest.with_name(dest.name + ".part")
                with open(tmp, "wb") as f:
                    while True:
                        b = r.read(1 << 20)
                        if not b:
                            break
                        f.write(b)
                tmp.replace(dest)
                return None
        except Exception as e:  # 回線の一時の切れは取り直す
            print("再試行", url, e, file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"取れない：{url}")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    proj = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    out = ROOT / "raw_fastq" / proj
    out.mkdir(parents=True, exist_ok=True)
    rep = get(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={proj}&result=read_run&fields={FIELDS}&format=tsv").decode()
    (out / "00_filereport.tsv").write_text(rep)
    lines = rep.strip().split("\n")
    head = lines[0].split("\t")
    jobs = []
    # 3 つ目の引数 --list：取得の一覧（00_download_list_v1.tsv）に載る run だけを取る
    only = None
    if len(sys.argv) > 3 and sys.argv[3] == "--list":
        import csv
        with open(ROOT / "00_download_list_v1.tsv") as f:
            only = {r["run_accession"] for r in csv.DictReader(f, delimiter="\t") if r["bioproject"] == proj}
    for ln in lines[1:]:
        r = dict(zip(head, ln.split("\t")))
        if only is not None and r["run_accession"] not in only:
            continue
        urls = [u for u in r["fastq_ftp"].split(";") if u]
        sums = r["fastq_md5"].split(";")
        run = r["run_accession"]
        for u, s in zip(urls, sums):
            base = u.rsplit("/", 1)[1]
            # 単のリードも ENA の名のまま（<run>.fastq.gz）に置く＝DL_02_fetch.py と同じ。P10 が両方を読む
            jobs.append((run, "https://" + u, out / base, s))

    def one(job):
        run, url, dest, want = job
        t0 = time.time()
        if dest.exists() and md5(dest) == want:
            return (run, dest.name, "既に有る", want, dest.stat().st_size, 0.0)
        get(url, dest)
        got = md5(dest)
        status = "md5一致" if got == want else f"md5不一致:{got}"
        return (run, dest.name, status, want, dest.stat().st_size, round(time.time() - t0, 1))

    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(one, jobs))
    with open(out / "00_download_log.tsv", "w") as f:
        f.write("run\tfile\tstatus\tmd5_ena\tbytes\tsec\n")
        for r in res:
            f.write("\t".join(map(str, r)) + "\n")
    bad = [r for r in res if not r[2].startswith(("md5一致", "既に有る"))]
    print(f"{proj}: files={len(res)} bad={len(bad)} bytes={sum(r[4] for r in res)} sec={round(time.time()-t0,1)}")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
