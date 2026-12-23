#!/usr/bin/env python3
"""DL_08: NCBI の公開の S3（sra-pub-run-odp・品質の値が残る normalized .sra）から run を取り、fastq.gz にする。
作成者の 2026-12-19 の指示（速さの比べで一番速い道に切り替えてよい）による。比べの結果＝06_取得の道の速さ_v1.tsv（internal record, not included）。
- 順番：10_unit_table_v1.3.tsv（置き場にある単位の表）の run（Q1・Q3）と set=周辺:設定決め を先に、残りを後に。
- 既に ENA から取れて md5 が合った run（scripts/DL_02_第*回の記録.tsv＝internal record, not included）は取り直さない。
- 照らし：①S3 の ETag（8 MiB 区切りの multipart md5）と手元の .sra の一致、②vdb-validate、
  ③fastq-dump の出力のリード数・塩基数が ENA の read_count・base_count と一致。
- .sra は raw_sra/<bioproject>/ に残す（消さない）。fastq は raw_fastq/<bioproject>/<run>(_1|_2).fastq.gz（ENA と同じ名前の形）。
- 並列 4 本。空きが 100 GB を切ったら止める。
記録: logs/DL_08_sra_runs.tsv（run ごと・追記）
"""
import csv, gzip, hashlib, os, shutil, subprocess, sys, threading, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ENV = BASE / "env" / "sra" / "bin"
RAW = BASE / "raw_fastq"
SRA = BASE / "raw_sra"
LOG = BASE / "logs" / "DL_08_sra_runs.tsv"
PROG = BASE / "01_download_progress.txt"
MIN_FREE = 100e9
PART = 8 * 1024 * 1024
WORKERS = int(os.environ.get("DL_WORKERS", "4"))  # 取得の並列（作成者の指示で後半は 2）
CV_WORKERS = int(os.environ.get("CV_WORKERS", "4"))  # 照らしと変換の並列（後半は 1）
NICE = ["nice", "-n", "10"]  # 変換を軽く流す
lock = threading.Lock()
stop = threading.Event()
COLS = ["run_accession", "bioproject", "set", "priority", "source", "url", "sra_path", "sra_bytes", "etag", "etag_got", "etag_ok",
        "vdb_validate", "fastq_files", "reads_got", "bases_got", "reads_ena", "bases_ena", "count_ok", "status", "error", "time"]


def etag_md5(p):
    parts = []
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(PART), b""):
            parts.append(hashlib.md5(b).digest())
    if len(parts) == 1:
        return parts[0].hex()
    return hashlib.md5(b"".join(parts)).hexdigest() + f"-{len(parts)}"


def count_fastq(paths):
    reads = bases = 0
    for p in paths:
        with gzip.open(p, "rt") as f:
            for i, line in enumerate(f):
                if i % 4 == 1:
                    reads += 1; bases += len(line.rstrip("\n"))
    return reads, bases


def do_run(m):
    run, bp = m["run_accession"], m["bioproject"]
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    row = {"run_accession": run, "bioproject": bp, "set": m["set"], "priority": m["priority"], "source": "NCBI-S3-sra",
           "url": url, "reads_ena": m["read_count"], "bases_ena": m["base_count"], "error": ""}
    if stop.is_set() or shutil.disk_usage(BASE).free < MIN_FREE:
        stop.set(); row["status"] = "止めた(空き不足)"; return row
    d = SRA / bp; d.mkdir(parents=True, exist_ok=True)
    sra = d / f"{run}.sra"
    row["sra_path"] = str(sra.relative_to(BASE))
    try:
        head = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60)
        etag = head.headers.get("ETag", "").strip('"'); row["etag"] = etag
        if not sra.exists():
            part = d / f"{run}.sra.part"
            total = int(head.headers.get("Content-Length", "0") or 0)
            for t in range(1, 5):
                try:
                    have = part.stat().st_size if part.exists() else 0
                    if have and total and have > total:
                        # 壊れた途中の物は _置き換え前/ に移す（消さない）
                        dst = SRA / "_置き換え前" / bp / (part.name + "." + time.strftime("%H%M%S"))
                        dst.parent.mkdir(parents=True, exist_ok=True); part.replace(dst); have = 0
                    if have < total or not total:
                        # 途中の物は続きから取る（HTTP Range）。続きが効かなければ頭から
                        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
                        with urllib.request.urlopen(req, timeout=180) as r:
                            mode = "ab" if (have and r.status == 206) else "wb"
                            with open(part, mode) as f:
                                shutil.copyfileobj(r, f, 1 << 20)
                    if etag_md5(part) == etag:
                        part.replace(sra); break
                    # 照らしに外れた途中の物は _置き換え前/ に移して、次は頭から取る
                    dst = SRA / "_置き換え前" / bp / (part.name + "." + time.strftime("%H%M%S"))
                    dst.parent.mkdir(parents=True, exist_ok=True); part.replace(dst)
                    row["error"] = "ETag 不一致の途中の物を _置き換え前 へ"
                except Exception as e:
                    row["error"] = repr(e)[:150]
                time.sleep(10 * t)
        if not sra.exists():
            row["status"] = "取れない"; return row
    except Exception as e:
        row["status"] = "取れない"; row["error"] = repr(e)[:150]; return row
    row["status"] = "_dl"
    return row


def finish(m, row):
    """取れた .sra を照らして fastq.gz にする（取得とは別の並列で流す）。"""
    run, bp = m["run_accession"], m["bioproject"]
    sra = BASE / row["sra_path"]
    etag = row["etag"]
    try:
        row["sra_bytes"] = sra.stat().st_size
        row["etag_got"] = etag_md5(sra); row["etag_ok"] = str(row["etag_got"] == etag)
        v = subprocess.run(NICE + [str(ENV / "vdb-validate"), str(sra)], capture_output=True, text=True)
        row["vdb_validate"] = "ok" if v.returncode == 0 else "NG:" + v.stderr.strip().splitlines()[-1][:100]
        out = RAW / bp; out.mkdir(parents=True, exist_ok=True)
        tmp = BASE / "logs" / "DL_08_tmp" / run; tmp.mkdir(parents=True, exist_ok=True)
        r = subprocess.run(NICE + [str(ENV / "fastq-dump"), "--split-3", "--gzip", "-O", str(tmp), str(sra)], capture_output=True, text=True)
        if r.returncode != 0:
            row["status"] = "変換の失敗"; row["error"] = r.stderr.strip()[-150:]; return row
        files = sorted(tmp.glob("*.fastq.gz"))
        reads, bases = count_fastq(files)
        row["reads_got"], row["bases_got"] = reads, bases
        # ENA の read_count は spot 数（対なら 1 対で 1）。塩基数で照らし、リード数は spot 数か 2 倍のどちらかで合えばよい
        rc = int(m["read_count"] or 0); bc = int(m["base_count"] or 0)
        ok = (bases == bc) and (reads in (rc, 2 * rc) or bc == 0)
        row["count_ok"] = str(ok)
        names = []
        for f in files:
            dest = out / f.name
            if dest.exists():
                dest = out / (f.name.replace(".fastq.gz", "") + ".ncbi.fastq.gz")
            f.replace(dest); names.append(dest.name)
        row["fastq_files"] = ";".join(names)
        row["status"] = "取れた" if (ok and row["etag_ok"] == "True" and row["vdb_validate"] == "ok") else "取れた(照らしに外れ)"
    except Exception as e:
        row["status"] = "取れない"; row["error"] = repr(e)[:150]
    return row


def run_all(jobs):
    """取得は WORKERS 本、照らしと変換は別の CV_WORKERS 本で流し、終わった行を順に返す。"""
    with ThreadPoolExecutor(WORKERS) as dl, ThreadPoolExecutor(CV_WORKERS) as cv:
        dfuts = {dl.submit(do_run, j): j for j in jobs}
        cfuts = []
        for fu in as_completed(dfuts):
            row = fu.result()
            if row.get("status") == "_dl":
                cfuts.append(cv.submit(finish, dfuts[fu], row))
            else:
                yield row
            done = [c for c in cfuts if c.done()]
            for c in done:
                cfuts.remove(c); yield c.result()
        for c in as_completed(cfuts):
            yield c.result()


def main():
    man = list(csv.DictReader(open(BASE / "00_download_list_v1.tsv", encoding="utf-8"), delimiter="\t"))
    unit = {r["run"] for r in csv.DictReader(open(BASE / "10_unit_table_v1.3.tsv", encoding="utf-8"), delimiter="\t")}
    have = set()
    # ENA で取れて md5 が合った物（run の全ファイル）
    okfiles = {}
    for p in sorted((BASE / "scripts").glob("DL_02_第*回の記録.tsv")) + [BASE / "01_download_log_v1.tsv"]:
        if p.exists():
            for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
                if r.get("md5_ok") == "True" and r.get("source", "ENA-HTTPS") == "ENA-HTTPS":
                    okfiles.setdefault(r["run_accession"], set()).add(r["url"])
    for m in man:
        if set(m["urls"].split(";")) <= okfiles.get(m["run_accession"], set()):
            have.add(m["run_accession"])
    done = set()
    if LOG.exists():
        for r in csv.DictReader(open(LOG, encoding="utf-8"), delimiter="\t"):
            if r["status"].startswith("取れた"):
                done.add(r["run_accession"])
    jobs = []
    for m in man:
        if m["run_accession"] in have or m["run_accession"] in done:
            continue
        m["priority"] = "1" if (m["run_accession"] in unit or m["set"] == "周辺:設定決め") else "2"
        jobs.append(m)
    jobs.sort(key=lambda m: m["priority"])
    n1 = sum(1 for j in jobs if j["priority"] == "1")
    print(f"ENA で取れ済み {len(have)} run・既に NCBI で取れ済み {len(done)} run・これから {len(jobs)} run（先 {n1}）", flush=True)
    LOG.parent.mkdir(exist_ok=True)
    new = not LOG.exists()
    t0 = time.time(); n = 0; b = 0
    with open(LOG, "a", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        if new:
            w.writeheader()
        for row in run_all(jobs):
            if True:
                row["time"] = time.strftime("%Y-%m-%dT%H:%M:%S")
                with lock:
                    w.writerow(row); f.flush(); n += 1
                    b += int(row.get("sra_bytes") or 0)
                    if n % 20 == 0 or n == len(jobs):
                        el = time.time() - t0
                        msg = (f"{time.strftime('%H:%M:%S')} NCBI 道 {n}/{len(jobs)} run・{b/1e9:.2f} GB・{b/el/1e6:.2f} MB/s・"
                               f"空き {shutil.disk_usage(BASE).free/1e9:.0f} GB")
                        print(msg, flush=True); PROG.write_text(msg + "\n", encoding="utf-8")
    print("stopped_for_disk" if stop.is_set() else "finished", flush=True)


if __name__ == "__main__":
    main()
