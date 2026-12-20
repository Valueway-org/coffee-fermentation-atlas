"""手順1：検索の件数と querytranslation を全部記録する（NCBI・ENA・MGnify）。"""
import json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import esearch, get, BASE

Q = {
    "sra": ['"coffee fermentation"', '"coffee mucilage"', '"coffee bean"', '"coffee cherry"',
            '"coffee cherries"', '"coffee beans"', '"coffee pulp"', '"coffee processing"',
            '"coffee fruit"', '"green coffee"', '"Coffea arabica"', '"Coffea canephora"',
            'coffee fermentation', 'coffee AND fermentation', '"coffee"', 'coffee',
            '"fermented coffee"', '"coffee fermentation"[All Fields] AND "metagenomic"[Source]',
            '"anaerobic fermentation" AND coffee', '"wet fermentation" AND coffee',
            '"semi-dry" AND coffee', '"coffee pulping"', '"self-induced anaerobic"',
            '"coffee metagenome"', '"coffee microbiome"', '"coffee microbiota"'],
    "bioproject": ['coffee+fermentation', '"coffee fermentation"', 'coffee fermentation',
                   '"coffee mucilage"', '"coffee bean"', '"coffee cherry"', '"coffee processing"',
                   '"fermented coffee"', '"coffee"', 'coffee', '"coffee microbiome"',
                   '"coffee microbiota"', '"green coffee"', '"coffee pulp"'],
    "biosample": ['"washed process"', '"honey process"', '"pulped natural"', '"semi-washed"',
                  '"self-induced anaerobic"', '"coffee fermentation"', '"coffee mucilage"',
                  '"coffee bean"', '"coffee cherry"', '"fermented coffee"', '"coffee"', 'coffee',
                  'coffee fermentation', '"Coffea"', '"Coffea arabica"[Organism]',
                  '"wet process"', '"dry process"', '"natural process"', '"anaerobic fermentation"',
                  '"carbonic maceration"', '"coffee processing"', '"fermented coffee beverage"',
                  '"coffee metagenome"', '"washed"', '"natural"', '"honey"'],
    "gds": [], "pubmed": ['coffee fermentation metatranscriptome', '"coffee fermentation"',
                          '"coffee fermentation" AND (16S OR ITS OR metagenom* OR amplicon)'],
}
out = []
for db, terms in Q.items():
    for t in terms:
        r = esearch(db, t.replace("+", " ") if db != "bioproject" or t != "coffee+fermentation" else "coffee fermentation")
        r.pop("ids")
        out.append(r)
        print(db, "|", t, "|", r["count"], "|", r["querytranslation"], "|", r["warnings"] or "")

# ENA portal API
ENA = "https://www.ebi.ac.uk/ena/portal/api/count"
ena_q = [
    ("study", 'study_title="*coffee*"'), ("study", 'study_title="*coffee ferment*"'),
    ("study", 'study_title="coffee fermentation"'), ("read_run", 'study_title="*coffee*"'),
    ("read_run", 'study_title="*coffee ferment*"'), ("read_run", 'study_title="coffee fermentation"'),
    ("read_run", 'sample_title="*coffee*"'), ("sample", 'description="*coffee*"'),
    ("read_run", 'tax_eq(13443)'), ("read_run", 'tax_tree(13443)'),
    ("read_run", 'scientific_name="coffee metagenome"'), ("read_run", 'tax_eq(1325972)'),
    ("read_run", 'tax_eq(410658)'), ("read_run", 'tax_eq(1904007)'),
]
for res, q in ena_q:
    try:
        c = get(ENA, {"result": res, "query": q}, sub="ena_count").strip()
    except Exception as e:
        c = f"ERR {e}"
    out.append({"db": f"ENA:{res}", "term": q, "count": c, "querytranslation": "(ENA はクエリをそのまま評価)"})
    print("ENA", res, "|", q, "|", c)

# MGnify
for q in ["coffee", "coffee fermentation", "coffee bean"]:
    j = json.loads(get("https://www.ebi.ac.uk/metagenomics/api/v1/studies", {"search": q, "page_size": 100}, sub="mgnify", ext="json"))
    n = j["meta"]["pagination"]["count"]
    names = [(s["id"], s["attributes"].get("study-name")) for s in j["data"]]
    out.append({"db": "MGnify:studies", "term": f"search={q}", "count": n, "querytranslation": "-", "hits": names})
    print("MGnify", q, n, names)

json.dump(out, open(os.path.join(BASE, "raw", "s01_counts.json"), "w"), ensure_ascii=False, indent=1)
