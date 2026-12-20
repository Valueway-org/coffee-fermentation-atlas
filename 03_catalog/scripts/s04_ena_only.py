"""手順1-4：ENA の検索で拾えたが NCBI の検索で拾えなかった研究を、PRJ 番号で並べる。"""
import collections, csv, glob, io, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import BASE

ncbi = {r["BioProject"] for r in json.load(open(os.path.join(BASE, "raw", "s02_ncbi_runinfo.json")))["ncbi_runs"]}
g = collections.defaultdict(lambda: {"runs": set(), "title": "", "sec": "", "strat": collections.Counter(), "bases": 0})
for fn in glob.glob(os.path.join(BASE, "raw", "ena_search", "*.txt")):
    for r in csv.DictReader(io.StringIO(open(fn).read()), delimiter="\t"):
        k = r["study_accession"]
        d = g[k]
        if r["run_accession"] in d["runs"]:
            continue
        d["runs"].add(r["run_accession"]); d["title"] = r["study_title"]; d["sec"] = r["secondary_study_accession"]
        d["strat"][r["library_strategy"]] += 1; d["bases"] += int(r["base_count"] or 0)
with open(os.path.join(BASE, "raw", "s04_ena_only.tsv"), "w") as f:
    for k, d in sorted(g.items(), key=lambda x: -len(x[1]["runs"])):
        line = f"{k}\t{d['sec']}\t{'NCBIにも有' if k in ncbi else 'ENAのみで拾えた'}\t{len(d['runs'])}\t{d['bases']/1e9:.2f}\t{dict(d['strat'])}\t{d['title']}"
        f.write(line + "\n")
        if k not in ncbi:
            print(line[:230])
