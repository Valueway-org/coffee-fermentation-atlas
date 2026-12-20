# D5: PRJNA913882（10.3390/foods12010037）の本文の表 3（生豆）・表 4（焙煎豆）の GC-MS を、風味の表に足す。
# 元＝PMC の本文 XML（parts/D5_work/papers/PRJNA913882.xml・NCBI efetch db=pmc で取得・internal record, not included）の <table-wrap>。手で写していない（スクリプトで読んだ）。
# 何度流しても同じになるよう、風味の表の PRJNA913882 の GC-MS 行を消してから足す。
import re, csv, html
D="10.3390/foods12010037"
x=open("parts/D5_work/papers/PRJNA913882.xml",encoding="utf-8").read()
def cell(c): return re.sub(r"\s+"," ",html.unescape(re.sub(r"<[^>]+>","",c))).strip()
# run の対応：豆を採った槽＝論文の 72 h の SIAF の槽（DNA の試料は 0〜72 h の同じ槽・推測）。豆の試料の時点の発酵液の run を挙げる
A=[r for r in csv.DictReader(open("raw/A_runs_all.tsv",encoding="utf-8"),delimiter="\t") if r["bioproject"]=="PRJNA913882"]
def runs_at(h):
    out=[]
    for r in A:
        m=re.search(r"([TMB])\s*(\d+)$",r["library_name"].replace("fermantion","fermentation"))
        if m and int(m.group(2))==h: out.append(f"{r['run_accession']}({r['library_name'].split('-')[0]}・{m.group(1)})")
    return "; ".join(sorted(out))
new=[]
for tid,kind,src in [("foods-12-00037-t003","生豆","Table 3"),("foods-12-00037-t004","焙煎豆","Table 4")]:
    t=re.search(rf'<table-wrap[^>]*id="{tid}".*?</table-wrap>',x,re.S).group(0)
    cls=""; n=0
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>",t,re.S):
        cs=[cell(c) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>",tr,re.S)]
        if not cs or cs[0] in ("Compounds","24 h",""): continue
        if len(cs)>=4 and all(c=="" for c in cs[1:]): cls=cs[0]; continue
        if len(cs)==1: cls=cs[0]; continue
        if len(cs)<4: continue
        n+=1
        for h,v in zip((24,48,72),cs[1:4]):
            m=re.match(r"^([\d.]+)\s*±\s*([\d.]+)\s*([A-C]*)$",v)
            val=m.group(1) if m else v
            note=f"{kind}の HS-SPME/GC-MS（3 反復の平均）。{h} h で止めた発酵の豆。" + (f"±{m.group(2)}" if m else "") + (f"・Tukey の群={m.group(3)}" if m and m.group(3) else "") + \
                 "。run は同じ SIAF の槽の発酵液の同じ時点（物は液で別・豆を採った槽と DNA の槽が同じかは本文で決まらない＝推測）。ND＝検出されず"
            new.append(["PRJNA913882",f"{kind}_{h}h",runs_at(h),"GC-MS",f"{cs[0]}（{cls}）",("n.d" if v=="ND" else val),"ピーク面積×10^5",f"{D}|{src}（本文の表・XML から読んだ）","本文",note])
    print(src,"化合物",n)
p="20_flavor_tables/D5_flavor_v1.tsv"
rows=list(csv.reader(open(p,encoding="utf-8"),delimiter="\t"))
head,body=rows[0],[r for r in rows[1:] if not (r[0]=="PRJNA913882" and r[3]=="GC-MS")]
w=csv.writer(open(p,"w",encoding="utf-8"),delimiter="\t",lineterminator="\n"); w.writerow(head)
for r in body+new: w.writerow(r)
print("足した行",len(new),"全行",len(body)+len(new))
