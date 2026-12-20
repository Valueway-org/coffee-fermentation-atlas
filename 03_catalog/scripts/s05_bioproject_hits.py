"""手順1-5：bioproject の検索で拾えた物（run の検索で漏れる物を拾う）。題と、SRA に run があるかを調べる。"""
import json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import get, EUTILS, BASE

Q = ['coffee fermentation', '"coffee mucilage"', '"coffee bean"', '"coffee cherry"', '"coffee processing"',
     '"fermented coffee"', '"coffee microbiota"', '"green coffee"', '"coffee pulp"', '"coffee microbiome"']
ids = {}
for q in Q:
    j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "bioproject", "term": q, "retmode": "json", "retmax": 500}, sub="esearch", ext="json"))
    for i in j["esearchresult"]["idlist"]:
        ids.setdefault(i, q)
idl = list(ids)
out = []
for k in range(0, len(idl), 150):
    s = json.loads(get(EUTILS + "esummary.fcgi", {"db": "bioproject", "id": ",".join(idl[k:k + 150]), "retmode": "json"}, sub="bp_esummary", ext="json"))
    for uid in s["result"]["uids"]:
        d = s["result"][uid]
        out.append((d["project_acc"], ids[uid], d.get("project_data_type", ""), d.get("project_title", "")))
known = {l.split("\t")[0] for l in open(os.path.join(BASE, "raw", "s03_candidate_projects.tsv"))} | {l.split("\t")[0] for l in open(os.path.join(BASE, "raw", "s04_ena_only.tsv"))}
res = []
for acc, q, dt, t in out:
    if acc in known:
        continue
    try:
        txt = get("https://www.ebi.ac.uk/ena/portal/api/filereport", {"accession": acc, "result": "read_run", "fields": "run_accession,library_strategy", "format": "tsv"}, sub="ena_filereport_probe")
        n = max(0, len(txt.strip().splitlines()) - 1)
    except Exception as e:
        n = f"ERR:{str(e)[:40]}"
    res.append((acc, q, dt, n, t))
    print(acc, "|", q, "|", dt, "| runs=", n, "|", t[:120])
json.dump(res, open(os.path.join(BASE, "raw", "s05_bioproject_only.json"), "w"), ensure_ascii=False, indent=1)
