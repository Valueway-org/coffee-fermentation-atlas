"""手順1-3：候補プロジェクトの題と説明を NCBI BioProject esummary で取り、
加えて SRA runinfo から run 数・塩基数・手法を集計する。"""
import collections, csv, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import get, EUTILS, BASE

cand = list(csv.DictReader(open(os.path.join(BASE, "raw", "s02_candidates.tsv")), delimiter="\t"))
accs = [c["project"] for c in cand if c["project"].startswith("PRJ")]
summ = {}
for i in range(0, len(accs), 100):
    chunk = accs[i:i + 100]
    term = " OR ".join(f"{a}[Project Accession]" for a in chunk)
    j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "bioproject", "term": term, "retmode": "json", "retmax": 200}, sub="esearch", ext="json"))
    ids = j["esearchresult"]["idlist"]
    if not ids:
        continue
    s = json.loads(get(EUTILS + "esummary.fcgi", {"db": "bioproject", "id": ",".join(ids), "retmode": "json"}, sub="bp_esummary", ext="json"))
    for uid in s["result"].get("uids", []):
        d = s["result"][uid]
        summ[d["project_acc"]] = {"uid": uid, "title": d.get("project_title", ""), "desc": d.get("project_description", "")[:600],
                                  "org": d.get("organism_name", ""), "date": d.get("registration_date", "")}
runs = json.load(open(os.path.join(BASE, "raw", "s02_ncbi_runinfo.json")))["ncbi_runs"]
agg = collections.defaultdict(lambda: {"runs": 0, "bases": 0, "strat": collections.Counter(), "sci": collections.Counter(), "q": set()})
for r in runs:
    a = agg[r["BioProject"]]
    a["runs"] += 1
    a["bases"] += int(r["bases"] or 0)
    a["strat"][r["LibraryStrategy"]] += 1
    a["sci"][r["ScientificName"]] += 1
    a["q"].add(r["_q"])
with open(os.path.join(BASE, "raw", "s03_candidate_projects.tsv"), "w") as f:
    f.write("project\tsrc\tn_runs_hit\tncbi_runs\tGbases\tstrategy\tsci_name\tqueries\ttitle\tdesc\n")
    for c in cand:
        p = c["project"]
        s = summ.get(p, {})
        a = agg.get(p, {"runs": 0, "bases": 0, "strat": {}, "sci": {}, "q": set()})
        f.write("\t".join([p, c["src"], c["n_runs_hit"], str(a["runs"]), f"{a['bases']/1e9:.2f}",
                           ";".join(f"{k}:{v}" for k, v in dict(a["strat"]).items()),
                           ";".join(f"{k}:{v}" for k, v in dict(a["sci"]).items()),
                           ";".join(sorted(a["q"]))[:150], (s.get("title") or c["study_title"]).replace("\t", " "),
                           s.get("desc", "").replace("\t", " ").replace("\n", " ")]) + "\n")
print(len(summ), "summaries")
