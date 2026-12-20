"""GSA の CRA ごとのページ（公開ページ・GET）から題・説明・BioProject・試料数を抜く。"""
import html, os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from common import get, BASE

cras = sys.argv[1:]


def text(s):
    s = re.sub(r"<script.*?</script>|<style.*?</style>", "", s, flags=re.S)
    s = re.sub(r"<[^>]+>", " ", s)
    return html.unescape(re.sub(r"\s+", " ", s))


with open(os.path.join(BASE, "raw", "s12_gsa_cra.txt"), "a") as f:
    for c in cras:
        try:
            s = get(f"https://ngdc.cncb.ac.cn/gsa/browse/{c}", sub="gsa_cra", ext="html")
        except Exception as e:
            print(c, "ERR", e); continue
        t = text(s)
        i = t.find("Title")
        seg = t[i:i + 1500] if i >= 0 else t[:1500]
        prj = sorted(set(re.findall(r"PRJCA\d+", s)))
        line = f"{c}\t{prj}\t{seg}"
        f.write(line + "\n")
        print(line[:900]); print("-" * 60)
