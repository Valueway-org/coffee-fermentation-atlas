"""DDBJ（DRA）・MG-RAST を read-only の GET で引く。
DDBJ：DRA は INSDC で ENA・NCBI と写し合うので、ENA の read_run を DRA 由来（study_accession が PRJDB）に絞って数える。あわせて DDBJ Search（ddbj.nig.ac.jp/search の API）も試す。
MG-RAST：api.mg-rast.org の search と project。"""
import csv, io, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import get, BASE

out = {}
F = "run_accession,study_accession,secondary_study_accession,study_title,sample_title,scientific_name,library_strategy,base_count"
for q in ['study_title="*coffee*" AND study_accession="PRJDB*"', 'sample_title="*coffee*" AND study_accession="PRJDB*"',
          'tax_tree(13443) AND study_accession="PRJDB*"', 'study_title="*Coffea*" AND study_accession="PRJDB*"']:
    try:
        txt = get("https://www.ebi.ac.uk/ena/portal/api/search", {"result": "read_run", "query": q, "fields": F, "limit": 0, "format": "tsv"}, sub="ddbj_ena")
        rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
    except Exception as e:
        rows = []; print("ERR", q, e)
    studies = {}
    for r in rows:
        studies.setdefault(r["study_accession"], [r["study_title"], 0, r["library_strategy"]])[1] += 1
    out["ENA_DRA|" + q] = studies
    print("ENA(DRA)", q, len(rows), studies)

for url, p in [("https://ddbj.nig.ac.jp/search/entries/bioproject/", {"keywords": "coffee", "perPage": 100}),
               ("https://ddbj.nig.ac.jp/search/entries/sra-study/", {"keywords": "coffee", "perPage": 100}),
               ("https://ddbj.nig.ac.jp/search/entries/biosample/", {"keywords": "coffee fermentation", "perPage": 100})]:
    try:
        txt = get(url, p, sub="ddbj_search", ext="txt")
        out["DDBJSearch|" + url] = txt[:3000]
        print("DDBJ Search", url, txt[:300].replace("\n", " "))
    except Exception as e:
        print("DDBJ Search ERR", url, e)

for url, p in [("https://api.mg-rast.org/search", {"all": "coffee", "limit": 100}),
               ("https://api.mg-rast.org/search", {"all": "coffee fermentation", "limit": 100}),
               ("https://api.mg-rast.org/project", {"name": "coffee", "limit": 100, "verbosity": "minimal"})]:
    try:
        txt = get(url, p, sub="mgrast", ext="json")
        j = json.loads(txt)
        data = j.get("data", [])
        brief = [{k: d.get(k) for k in ("id", "project_id", "project_name", "name", "metagenome_id", "sequence_type", "biome", "material", "env_package_type", "country", "public") if k in d} for d in data]
        out["MGRAST|" + url + json.dumps(p)] = {"total": j.get("total_count"), "items": brief}
        print("MG-RAST", url, p, "total", j.get("total_count"), "got", len(data))
        for b in brief[:60]:
            print("   ", b)
    except Exception as e:
        print("MG-RAST ERR", url, p, e)
json.dump(out, open(os.path.join(BASE, "raw", "s15_other_dbs.json"), "w"), ensure_ascii=False, indent=1)
