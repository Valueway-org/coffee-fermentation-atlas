"""採否を決めるため、プロジェクトごとに試料の中身を短く並べる（読む用）。"""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import BASE

runs = json.load(open(os.path.join(BASE, "raw", "s06_runs.json")))
bs = json.load(open(os.path.join(BASE, "raw", "s06_biosamples.json")))
bp = json.load(open(os.path.join(BASE, "raw", "s06_bioprojects.json")))
sel = sys.argv[1:] or None
by = collections.defaultdict(list)
for r in runs:
    by[r["review_project"]].append(r)
for p, rs in by.items():
    if sel and p not in sel:
        continue
    b = bp.get(p, {})
    print("=" * 100)
    print(p, "|", b.get("title"), "| runs", len(rs), "| Gb", round(sum(int(r["base_count"] or 0) for r in rs) / 1e9, 2))
    print("  desc:", b.get("description", "")[:500])
    print("  pubs:", b.get("publications"))
    c = collections.Counter
    print("  strategy:", dict(c(r["library_strategy"] for r in rs)), "country:", dict(c(r["country"] for r in rs)))
    print("  sci:", dict(c(r["scientific_name"] for r in rs)))
    print("  lcp:", list(c(r["library_construction_protocol"][:150] for r in rs).items())[:3])
    print("  target_gene:", dict(c(r["target_gene"] for r in rs)), "exp_title:", list(c(r["experiment_title"][:80] for r in rs))[:3])
    attrs = c()
    for s in {r["sample_accession"] for r in rs}:
        for k in bs.get(s, {}):
            attrs[k] += 1
    print("  attrs:", ", ".join(f"{k}:{v}" for k, v in attrs.items() if not k.startswith("_")))
    iso = c(bs.get(r["sample_accession"], {}).get("isolation_source", "") for r in rs)
    print("  isolation_source:", list(iso.items())[:6])
    ex = [(r["sample_alias"], bs.get(r["sample_accession"], {}).get("_title", "")[:60]) for r in rs[:6]]
    print("  examples:", ex)
