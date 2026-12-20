"""中国 NGDC の GSA を read-only の GET で検索する（Center=NGDC に絞る＝INSDC からの写しを除く）。
出力：raw/s10_gsa_<語>.txt（題・アクセッションの一覧）"""
import html, os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import get, BASE

TERMS = sys.argv[1:] or ["coffee", "coffee fermentation", "Coffea", "coffee bean", "fermented coffee", "咖啡"]


def text(s):
    s = re.sub(r"<script.*?</script>", "", s, flags=re.S)
    s = re.sub(r"<[^>]+>", " ", s)
    return html.unescape(re.sub(r"\s+", " ", s))


for term in TERMS:
    out = []
    page = 1
    total = None
    while True:
        s = get("https://ngdc.cncb.ac.cn/gsa/search", {"searchTerm": term, "centerSelectedItem": "NGDC", "centerSelected": "true",
                                                        "pageSize": 100, "from": page}, sub="gsa", ext="html")
        t = text(s)
        m = re.search(r"Total Items:\s*([\d,]+)", t)
        total = int(m.group(1).replace(",", "")) if m else 0
        items = re.findall(r"\d+\. Title: (.*?) Accession: (\S+) Platform name: (\S+) Source name: (\S+) Strategy name: (\S+)", t)
        cra = dict((x, c) for c, x in re.findall(r"gsa/browse/(CRA\d+)/(CRX\d+)", s))
        out += [it + (cra.get(it[1], ""),) for it in items]
        if not items or len(out) >= total or page > 30:
            break
        page += 1
    fn = os.path.join(BASE, "raw", f"s10_gsa_{re.sub(r'[^A-Za-z0-9]+', '_', term) or 'zh'}.txt")
    with open(fn, "w") as f:
        f.write(f"# GSA search term={term} center=NGDC total={total}\n")
        for it in out:
            f.write("\t".join(it) + "\n")
    import collections
    print(term, "total", total, "got", len(out), dict(collections.Counter(i[5] for i in out)))
