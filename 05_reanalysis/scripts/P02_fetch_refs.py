#!/usr/bin/env python3
"""分類の参照 DB を公開元から取り、版と sha256 を記録する。

- 16S：SILVA 138.2 の DADA2 用（Zenodo 14169026・DADA2 の作者 B. Callahan の公開。DADA2 の
  training ページが指す物）。toGenus の学習の集まり＋種の当て用。
- ITS：UNITE general FASTA release for Fungi 10.2（2026-11-20・DOI 10.15156/BIO/3671841・
  singletons を RefS にした dynamic を含む・UNITE が DADA2 向けに勧める物）。
外への送信なし（公開の GET だけ）。既に有るファイルは取り直さず、sha256 だけ数え直す。
取るのは SILVA と UNITE（菌）だけ。GTDB r220 と UNITE の全真核の版は手で取る。
出力：ref/00_reference_db_versions.tsv（公開の表を上書きする。照らしはしないので、先に控えて比べる）
"""
import hashlib
import json
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT / "ref"
REF.mkdir(exist_ok=True)

ZENODO_RECORD = "14169026"
SILVA_FILES = ["silva_nr99_v138.2_toGenus_trainset.fa.gz", "silva_v138.2_assignSpecies.fa.gz"]
UNITE_DOI = "10.15156/BIO/3671841"
UNITE_API = ("https://api.plutof.ut.ee/v1/public/dois/?format=vnd.api%2Bjson&identifier=" + UNITE_DOI)


def get(url, dest=None):
    req = urllib.request.Request(url, headers={"User-Agent": "reanalysis-client/1.0"})
    with urllib.request.urlopen(req, timeout=600) as r:
        if dest is None:
            return r.read()
        tmp = dest.with_suffix(dest.suffix + ".part")
        with open(tmp, "wb") as f:
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                f.write(b)
        tmp.rename(dest)
    return None


def digest(p, algo):
    h = hashlib.new(algo)
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


rows = []
today = time.strftime("%Y-%m-%d")

# --- SILVA 138.2（Zenodo）
meta = json.loads(get(f"https://zenodo.org/api/records/{ZENODO_RECORD}"))
files = {f["key"]: f for f in meta["files"]}
d16 = REF / "silva_138.2"
d16.mkdir(exist_ok=True)
for name in SILVA_FILES:
    f = files[name]
    dest = d16 / name
    if not dest.exists():
        print("取得", name, file=sys.stderr)
        get(f["links"]["self"], dest)
    md5 = digest(dest, "md5")
    want = f["checksum"].split(":", 1)[1]
    if md5 != want:
        sys.exit(f"md5 が合わない：{name} {md5} != {want}")
    rows.append(["16S", "SILVA", "138.2", name, str(dest.relative_to(ROOT)), str(dest.stat().st_size),
                 digest(dest, "sha256"), "md5一致(Zenodo)",
                 f"https://zenodo.org/records/{ZENODO_RECORD}", meta["metadata"]["publication_date"], today])

# --- UNITE 10.2（PlutoF）
dits = REF / "unite_10.2_fungi"
dits.mkdir(exist_ok=True)
api = json.loads(get(UNITE_API))
s = json.dumps(api)
import re
urls = sorted(set(re.findall(r'https?://[^"]*\.tgz', s)))
if len(urls) != 1:
    sys.exit(f"UNITE の取り先が 1 つに決まらない：{urls}")
tgz = dits / "unite_general_release_fungi_10.2_2026-11-20.tgz"
if not tgz.exists():
    print("取得 UNITE", urls[0], file=sys.stderr)
    get(urls[0], tgz)
rows.append(["ITS", "UNITE general FASTA (Fungi)", "10.2 (2026-11-20)", tgz.name, str(tgz.relative_to(ROOT)),
             str(tgz.stat().st_size), digest(tgz, "sha256"), "公開元に md5 の掲示なし",
             f"https://doi.org/{UNITE_DOI} ({urls[0]})", "2026-11-20", today])
# 解凍（中身は外から来た物＝パスを data フィルターで縛る）
xdir = dits / "extracted"
if not xdir.exists():
    xdir.mkdir()
    with tarfile.open(tgz) as t:
        t.extractall(xdir, filter="data")
for p in sorted(xdir.rglob("*")):
    if p.is_file():
        rows.append(["ITS", "UNITE general FASTA (Fungi)", "10.2 (2026-11-20)", p.name, str(p.relative_to(ROOT)),
                     str(p.stat().st_size), digest(p, "sha256"), "tgz の中身", "", "2026-11-20", today])

out = REF / "00_reference_db_versions.tsv"
with open(out, "w") as f:
    f.write("\t".join(["marker", "db", "version", "file", "path", "bytes", "sha256", "check", "source", "released", "fetched"]) + "\n")
    for r in rows:
        f.write("\t".join(r) + "\n")
print(out.read_text())
