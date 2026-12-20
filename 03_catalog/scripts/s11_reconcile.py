"""調べ（35/939/1,137・国別 run 数）との差を、プロジェクトごとの国別 run 数から説明する材料を出す。
国は ENA filereport の country 欄（調べの数え方に近いと推測）と BioSample の geo_loc_name の両方で数える。"""
import collections, csv, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import BASE

PRIOR = {"Colombia": 334, "China": 306, "Brazil": 209, "不明": 155, "Mexico": 50, "Honduras": 36, "Ecuador": 22, "Peru": 13, "Mozambique": 12}
rows = [r for r in csv.DictReader(open(os.path.join(BASE, "raw", "A_runs_all.tsv")), delimiter="\t") if r["class"] == "コア"]
ena = {r["run_accession"]: r for r in json.load(open(os.path.join(BASE, "raw", "s06_runs.json")))}
nc = {r["Run"]: r for r in json.load(open(os.path.join(BASE, "raw", "s02_ncbi_runinfo.json")))["ncbi_runs"]}


def norm(c):
    c = (c or "").split(":")[0].strip()
    return {"Viet Nam": "Vietnam", "": "不明"}.get(c, c)


tab = collections.defaultdict(lambda: collections.Counter())
hit = collections.Counter()
for r in rows:
    e = ena.get(r["run_accession"], {})
    tab[r["bioproject"]][(norm(e.get("country")), norm(r["country"]))] += 1
    if r["run_accession"] in nc:
        hit[r["bioproject"]] += 1
tot_ena = collections.Counter(); tot_bs = collections.Counter(); tot_hit = collections.Counter()
print("project\truns\tNCBI検索で拾えたrun\tENAのcountry→BioSampleの国")
for p, c in sorted(tab.items()):
    n = sum(c.values())
    print(p, n, hit[p], dict(c), sep="\t")
    for (a, b), v in c.items():
        tot_ena[a] += v; tot_bs[b] += v
    for (a, b), v in c.items():
        pass
print("\n国\t調べ\tENAのcountry\tBioSampleの国")
for k in sorted(set(PRIOR) | set(tot_ena) | set(tot_bs)):
    print(k, PRIOR.get(k, 0), tot_ena.get(k, 0), tot_bs.get(k, 0), sep="\t")
print("NCBI検索で拾えたコアの run 計", sum(hit.values()))
