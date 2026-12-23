#!/usr/bin/env python3
"""DL_02: 00_download_list_v1.tsv の fastq を ENA (HTTPS) から取り、md5 を照らす。
- 並列は最大 4 本。取れた物は raw_fastq/<bioproject>/ に置く。
- 既にある物は取り直さない（再実行で続きから）。md5 は数え直し、合わなければ記録の md5_ok が False になる。
- 途中のファイルは .part に書き、md5 が合ってから名前を変える。消さない。
- ディスクの空きが 100 GB を切ったら新しい取得を止める。
記録: 01_download_log_v1.tsv（ファイルごと）
"""
import csv, hashlib, shutil, sys, threading, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
MAN = BASE / "00_download_list_v1.tsv"
RAW = BASE / "raw_fastq"
REC = BASE / "01_download_log_v1.tsv"
PROG = BASE / "01_download_progress.txt"
MIN_FREE = 100e9
WORKERS = 4
lock = threading.Lock()
stop = threading.Event()


def md5sum(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fetch(job):
    url, md5, size, dest = job["url"], job["md5"], int(job["bytes"] or 0), Path(job["dest"])
    if dest.exists():
        got = md5sum(dest)
        return dict(job, status="既にあり", md5_got=got, md5_ok=str(got == md5), tries=0, error="")
    if stop.is_set() or shutil.disk_usage(BASE).free < MIN_FREE:
        stop.set()
        return dict(job, status="止めた(空き不足)", md5_got="", md5_ok="", tries=0, error="")
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    err = ""
    for t in range(1, 5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib (read-only fetch)"})
            with urllib.request.urlopen(req, timeout=180) as r, open(part, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
            got = md5sum(part)
            if got == md5:
                part.replace(dest)
                return dict(job, status="取れた", md5_got=got, md5_ok="True", tries=t, error="")
            err = "md5不一致 got=" + got
        except Exception as e:
            err = repr(e)[:200]
        time.sleep(10 * t)
    return dict(job, status="取れない", md5_got="", md5_ok="False", tries=4, error=err)


def main():
    rows = list(csv.DictReader(open(MAN, encoding="utf-8"), delimiter="\t"))
    jobs = []
    for r in rows:
        for u, m, b in zip(r["urls"].split(";"), r["md5"].split(";"), r["bytes"].split(";")):
            jobs.append({"run_accession": r["run_accession"], "bioproject": r["bioproject"], "set": r["set"], "url": u, "md5": m,
                         "bytes": b, "dest": str(RAW / r["bioproject"] / u.rsplit("/", 1)[1])})
    # 混在の 3 研究を先に取る（③を早く始めるため）。他は一覧の順。
    first = {"PRJEB14106", "PRJNA940080", "PRJNA1530974"}
    jobs.sort(key=lambda j: 0 if j["bioproject"] in first else 1)
    total = sum(int(j["bytes"] or 0) for j in jobs)
    print("files", len(jobs), "GB", round(total / 1e9, 2), "free GB", round(shutil.disk_usage(BASE).free / 1e9, 1), flush=True)
    cols = ["run_accession", "bioproject", "set", "url", "dest", "bytes", "md5", "md5_got", "md5_ok", "status", "tries", "error", "time"]
    done_b = 0
    n = 0
    with open(REC, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore"); w.writeheader()
        with ThreadPoolExecutor(WORKERS) as ex:
            futs = [ex.submit(fetch, j) for j in jobs]
            for fu in as_completed(futs):
                res = fu.result()
                res["time"] = time.strftime("%Y-%m-%dT%H:%M:%S")
                res["dest"] = str(Path(res["dest"]).relative_to(BASE))
                with lock:
                    w.writerow(res); f.flush()
                    n += 1
                    if res["md5_ok"] == "True":
                        done_b += int(res["bytes"] or 0)
                    if n % 50 == 0 or n == len(jobs):
                        msg = f"{time.strftime('%H:%M:%S')} files {n}/{len(jobs)} ok_bytes {done_b/1e9:.2f}/{total/1e9:.2f} GB ({100*done_b/total:.1f}%) free {shutil.disk_usage(BASE).free/1e9:.0f} GB"
                        print(msg, flush=True)
                        PROG.write_text(msg + "\n", encoding="utf-8")
    print("stopped_for_disk" if stop.is_set() else "finished", flush=True)


if __name__ == "__main__":
    main()
