#!/usr/bin/env python3
"""S4 の入力の照合（流す前）。単位の表（10_unit_table_v1.3.tsv）の run ごとに、raw_fastq の fastq が
  ①最後まで解凍できる ②読みの数が 塩基数（全ファイルの和）が ENA の base_count と一致するを確かめる。
  ENA の fastq_md5 と一致すれば「md5一致」、NCBI の道で作られた fastq（md5 は違う）は「読み数一致」と書く。
ENA の filereport は公開の read-only（out/<BP>/00_ENA_filereport.tsv に残す）。名前は使わない。
出力：out/<BP>/00_input_check.tsv と画面の 1 行。使い方：python3 -I P08_verify_inputs.py <BioProject> [...]
"""
import csv
import hashlib
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PIGZ = str(ROOT / "env" / "amplicon2" / "bin" / "pigz")
FIELDS = "run_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5"


def count_bases(p):
    """解凍して配列の行の長さを足す（解凍できなければ None）"""
    r = subprocess.run([PIGZ, "-dc", str(p)], capture_output=True)
    if r.returncode != 0:
        return None
    lines = r.stdout.split(b"\n")
    return sum(len(lines[i]) for i in range(1, len(lines), 4))


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


for bp in sys.argv[1:]:
    with open(ROOT / "10_unit_table_v1.3.tsv") as f:
        runs = sorted({r["run"] for r in csv.DictReader(f, delimiter="\t") if r["bioproject"] == bp})
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bp}&result=read_run&fields={FIELDS}&format=tsv"
    txt = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "reanalysis-client/1.0"}), timeout=120).read().decode()
    out = ROOT / "out" / bp
    out.mkdir(parents=True, exist_ok=True)
    (out / "00_ENA_filereport.tsv").write_text(txt)
    ena = {r["run_accession"]: r for r in csv.DictReader(txt.splitlines(), delimiter="\t")}
    raw = ROOT / "raw_fastq" / bp
    rows, ok = [], 0
    for run in runs:
        e = ena.get(run)
        if e is None:
            rows.append([run, "-", "-", "-", "ENA に無い"])
            continue
        # 塩基数で照らす（ENA の read_count は研究によって対の両方を数え、読みの数では照らせない）
        want = int(e["base_count"])
        paired = e["library_layout"] == "PAIRED"
        files = [raw / f"{run}_1.fastq.gz", raw / f"{run}_2.fastq.gz"] if paired else [raw / f"{run}.fastq.gz"]
        if not paired and not files[0].exists():
            files = [raw / f"{run}_1.fastq.gz"]
        sums = {u.rsplit("/", 1)[1]: m for u, m in zip(e["fastq_ftp"].split(";"), e["fastq_md5"].split(";")) if u}
        if len(sums) >= len(files):  # ENA が並べるファイルを全部数える（対の外の読み <run>.fastq.gz を含む研究がある）
            files = [raw / n for n in sums]
        status, total = "合格", 0
        for p in files:
            if not p.exists():
                status = "無い"
                break
            n = count_bases(p)
            if n is None:
                status = "解凍できない"
                break
            total += n
        if status == "合格" and total != want:
            status = "塩基数が違う"
        how = ""
        if status == "合格":
            ok += 1
            how = "md5一致" if all(sums.get(p.name) == md5(p) for p in files) else "塩基数一致"
        rows.append([run, e["library_layout"], str(want), str(total), status + ("・" + how if how else "")])
    with open(out / "00_input_check.tsv", "w") as w:
        w.write("run\tlayout\tena_base_count\tbase_count\tstatus\n")
        for r in rows:
            w.write("\t".join(r) + "\n")
    print(f"{bp}：単位の表 {len(runs)} run・合格 {ok}・不合格 {len(runs) - ok}")
