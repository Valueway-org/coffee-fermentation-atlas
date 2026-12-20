"""CNGBdb（db.genomics.cn）の検索 API を read-only の GET で引く（ページが使う /search/ajax/<type>/）。
CNSA（CNGB 独自の登録＝CNP/CNS/CNX/CNR）の物だけを拾い出す。NCBI の写しは既に見ているため。"""
import json, os, sys, urllib.parse
sys.path.insert(0, os.path.dirname(__file__))
from common import get, BASE

TERMS = ["coffee fermentation", "coffee", "Coffea", "coffee bean", "coffee cherry", "fermented coffee", "coffee mucilage", "咖啡", "咖啡发酵"]
out = {}
for typ in ["project", "sample", "experiment"]:
    for term in TERMS:
        rows, start, total = [], 0, None
        while True:
            txt = get(f"https://db.genomics.cn/search/ajax/{typ}/", {"q": term, "start": start, "size": 100, "filter": "{}",
                                                                   "correction": "False", "translation": "False"}, sub="cngb", ext="json")
            try:
                j = json.loads(txt)
            except Exception:
                print(typ, term, "JSON でない", txt[:120]); break
            d = j.get("data") or {}
            total = d.get("total", 0)
            res = d.get("result") or []
            rows += res
            start += 100
            if not res or start >= total or start >= 2000:
                break
        own = [r for r in rows if "CNSA" in json.dumps(r, ensure_ascii=False) or any(str(v).startswith(("CNP", "CNS0", "CNX", "CNR")) for v in r.values() if isinstance(v, str))]
        out[f"{typ}|{term}"] = {"total": total, "fetched": len(rows), "cnsa": own}
        print(typ, "|", term, "| total", total, "| 取得", len(rows), "| CNSA", len(own))
json.dump(out, open(os.path.join(BASE, "raw", "s13_cngb.json"), "w"), ensure_ascii=False, indent=1)
