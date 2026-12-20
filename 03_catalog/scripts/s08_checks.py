"""確かめ：ENA に無い PRJNA1578607/13 を NCBI runinfo で見る。run の重複（複数プロジェクトに出る run）を調べる。"""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import BASE

runs = json.load(open(os.path.join(BASE, "raw", "s06_runs.json")))
c = collections.defaultdict(set)
for r in runs:
    c[r["run_accession"]].add(r["review_project"])
dups = {k: v for k, v in c.items() if len(v) > 1}
print("重複 run:", len(dups), collections.Counter(tuple(sorted(v)) for v in dups.values()))
nc = json.load(open(os.path.join(BASE, "raw", "s02_ncbi_runinfo.json")))["ncbi_runs"]
for p in ["PRJNA1578607", "PRJNA1578613"]:
    rs = [r for r in nc if r["BioProject"] == p]
    print(p, len(rs), sum(int(r["bases"] or 0) for r in rs) / 1e9, {k: rs[0][k] for k in ["SampleName", "LibraryStrategy", "ScientificName", "BioSample", "ReleaseDate", "SRAStudy", "Platform", "LibraryName"]} if rs else "")
    for r in rs[:4]:
        print("   ", r["Run"], r["SampleName"], r["LibraryName"], r["BioSample"])
# ENA の study ごとの run 数と NCBI runinfo の差
ncp = collections.Counter(r["BioProject"] for r in nc)
enp = collections.Counter(r["review_project"] for r in runs)
for p in sorted(enp):
    if ncp.get(p) and ncp[p] != enp[p]:
        print("差", p, "NCBI検索で拾えたrun", ncp[p], "ENAの全run", enp[p])
