"""第1段 共通：read-only GET だけ。NCBI は 1 秒 3 回まで（API キーなし）。
生の応答は 03_catalog/raw/ に控える。"""
import hashlib, json, os, time, urllib.parse, urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(BASE, "raw")
os.makedirs(RAW, exist_ok=True)
UA = "coffee-fermentation-atlas/1.0 (read-only GET)"
_last = {"ncbi": 0.0}


def get(url, params=None, cache=True, sub="misc", ext="txt", retries=4):
    if params:
        url = url + ("&" if "?" in url else "?") + urllib.parse.urlencode(params)
    key = hashlib.sha1(url.encode()).hexdigest()[:16]
    d = os.path.join(RAW, sub)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{key}.{ext}")
    if cache and os.path.exists(path):
        return open(path, encoding="utf-8").read()
    for i in range(retries):
        if "ncbi.nlm.nih.gov" in url:
            wait = 0.4 - (time.time() - _last["ncbi"])
            if wait > 0:
                time.sleep(wait)
            _last["ncbi"] = time.time()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=90) as r:
                txt = r.read().decode("utf-8", "replace")
            with open(path, "w", encoding="utf-8") as f:
                f.write(txt)
            with open(os.path.join(RAW, "url_index.tsv"), "a", encoding="utf-8") as f:
                f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')}\t{sub}/{key}.{ext}\t{url}\n")
            return txt
        except Exception as e:  # noqa
            if i == retries - 1:
                raise
            time.sleep(2 * (i + 1))


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def esearch(db, term, retmax=0, usehistory=False):
    p = {"db": db, "term": term, "retmode": "json", "retmax": retmax}
    j = json.loads(get(EUTILS + "esearch.fcgi", p, sub="esearch", ext="json"))
    r = j["esearchresult"]
    return {
        "db": db, "term": term, "count": int(r.get("count", 0)),
        "querytranslation": r.get("querytranslation", ""),
        "warnings": r.get("warninglist", {}), "errors": r.get("errorlist", {}),
        "ids": r.get("idlist", []),
    }
