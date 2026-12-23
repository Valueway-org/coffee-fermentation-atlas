"""手順1-2：候補の run を広く集め、BioProject ごとに束ねる。
NCBI SRA の複数クエリ（和集合）→ runinfo、ENA の study_title／sample_title／sample_description の *coffee* と、
分類番号 13443（Coffea arabica）のメタゲノム → read_run。"""
import csv, io, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import get, EUTILS, BASE

SRA_Q = ['coffee fermentation', '"coffee mucilage"', '"coffee bean"', '"coffee beans"', '"coffee cherry"',
         '"coffee cherries"', '"coffee pulp"', '"coffee processing"', '"coffee fruit"', '"green coffee"',
         '"fermented coffee"', '"coffee microbiota"', '"coffee microbiome"', '"semi-dry" AND coffee',
         '"coffee fermentation"', 'coffee AND (metagenome[Organism] OR metagenomic[Source]) ']
runs = {}
qlog = []
for q in SRA_Q:
    j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "sra", "term": q, "retmode": "json", "usehistory": "y", "retmax": 0}, sub="esearch", ext="json"))
    r = j["esearchresult"]
    n = int(r["count"])
    qlog.append((q, n, r.get("querytranslation")))
    for start in range(0, n, 500):
        txt = get(EUTILS + "efetch.fcgi", {"db": "sra", "query_key": r["querykey"], "WebEnv": r["webenv"], "rettype": "runinfo",
                                            "retmode": "text", "retstart": start, "retmax": 500}, sub="runinfo", ext="csv", cache=False)
        for row in csv.DictReader(io.StringIO(txt)):
            if row.get("Run") and row["Run"] != "Run":
                row["_q"] = q
                runs.setdefault(row["Run"], row)
    print(q, n, len(runs), r.get("querytranslation"))

# ENA
F = "run_accession,study_accession,secondary_study_accession,study_title,sample_accession,secondary_sample_accession,sample_title,scientific_name,library_strategy,library_source,base_count,country"
ena = {}
for q in ['study_title="*coffee*"', 'sample_title="*coffee*"', 'sample_description="*coffee*"', 'tax_eq(13443) AND library_source="METAGENOMIC"']:
    try:
        txt = get("https://www.ebi.ac.uk/ena/portal/api/search", {"result": "read_run", "query": q, "fields": F, "limit": 0, "format": "tsv"}, sub="ena_search")
    except Exception as e:
        print("ENA err", q, e); continue
    rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
    for r_ in rows:
        r_["_q"] = q
        ena.setdefault(r_["run_accession"], r_)
    qlog.append(("ENA:" + q, len(rows), "-"))
    print("ENA", q, len(rows))

# 束ねる
proj = {}
for r in runs.values():
    p = proj.setdefault(r["BioProject"], {"src": set(), "runs": set(), "titles": set()})
    p["src"].add("NCBI"); p["runs"].add(r["Run"])
for r in ena.values():
    p = proj.setdefault(r["secondary_study_accession"] or r["study_accession"], {"src": set(), "runs": set(), "titles": set()})
    p["src"].add("ENA"); p["runs"].add(r["run_accession"]); p["titles"].add(r["study_title"])
with open(os.path.join(BASE, "raw", "s02_candidates.tsv"), "w") as f:
    f.write("project\tsrc\tn_runs_hit\tstudy_title\n")
    for k, v in sorted(proj.items(), key=lambda x: -len(x[1]["runs"])):
        f.write(f"{k}\t{','.join(sorted(v['src']))}\t{len(v['runs'])}\t{' | '.join(v['titles'])[:200]}\n")
json.dump(qlog, open(os.path.join(BASE, "raw", "s02_querylog.json"), "w"), ensure_ascii=False, indent=1)
json.dump({"ncbi_runs": list(runs.values())}, open(os.path.join(BASE, "raw", "s02_ncbi_runinfo.json"), "w"))
print("projects", len(proj))
