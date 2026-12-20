# D5: 風味の表（SCA・官能・GC-MS）を、目録とは別の表に書く。第 3 段の種。
# 元（internal record, not included）：parts/D5_work/supp/foods13060839_supp.pdf.txt（PRJNA977712 の論文の補足 Table S10）・ferm9040343_supp.pdf.txt（PRJNA940080 の論文の補足 Table S1・S2）
# Table S10 の記述語は PDF の文字で行が崩れているため、並びを見て手で写した（写した元＝Table S10）。Table S2 はスクリプトで読む。
#
# Third-party text in this file (added 2026-12-20, re-review 4, point 7):
#   The dictionary S10 below holds the cup descriptors (sensory descriptions) of 20 farms x 3 time points, transcribed by hand
#   from Supplementary Table S10 of Gongora CE, et al. Foods 2024; 13(6): 839. doi:10.3390/foods13060839,
#   published under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Those strings are the authors' text, not ours,
#   and are not covered by this repository's Apache-2.0 licence; reuse them under CC BY 4.0 with credit to that paper.
#   The released flavor_measurements.tsv does not include these descriptors (it holds 730 numeric values, 662 not-detected entries and 20 defect categories, 16 of them "None").
# Running this file as released: it stops at the import of D5_07_supp (an internal module, not included, that holds values
#   read from the supplementary tables) and it also needs the papers' supplementary files (not included). It is kept to show
#   how the values were transcribed; it is not part of the reproduction steps in REPRODUCE.md.
import csv, re, json
csv.field_size_limit(10**9)
D977="10.3390/foods13060839"; D940="10.3390/fermentation9040343"
HEAD=["bioproject","論文の試料の記号","対応するrun","種類","項目名","値","単位","出どころ","確かさ","notes"]
rows=[]
A={r["run_accession"]:r for r in csv.DictReader(open("raw/A_runs_all.tsv",encoding="utf-8"),delimiter="\t") if r["bioproject"] in("PRJNA977712","PRJNA940080")}
alias977={r["sample_alias"]:k for k,r in A.items() if r["bioproject"]=="PRJNA977712"}
lib940={re.search(r"_(C[DF]\d\d)$",r["library_name"]).group(1):k for k,r in A.items() if r["bioproject"]=="PRJNA940080"}
# --- PRJNA977712 Table S10: farm -> [(time_h, moisture%, clean_cup, total_SCA, descriptors)] ---
S10={
1:[(0,12.0,10.0,81.74,"Herbal, chocolat, brown sugar"),(18,12.3,0.0,53.00,"Ferment"),(36,9.9,0.0,53.63,"Mold")],
2:[(0,8.6,10.0,82.38,"Brown sugar, nuts, cereal"),(18,8.7,10.0,83.13,"Chocolat, brown sugar, citrus floral, herbal"),(36,8.8,10.0,84.25,"Apple, fruity, honey.")],
3:[(0,9.1,10.0,82.74,"Nuts, cereal, citrus, vanilla. Fine acidity light body"),(10,9.0,10.0,84.00,"Positive herbal, black Tea, blackberries, brown sugar. Fine acidity. Juicy body"),(20,10.2,10.0,81.78,"Cinnamon, caramel. Medium acidity. Low body. Dry residual.")],
4:[(0,11.8,10.0,80.50,"Brown sugar, cereal. Dry residual. Light body"),(9,11.3,10.0,83.00,"Cereal, pea, citrus, honey, caramel. Skinny body. Medium fine acidity"),(18,12.1,10.0,83.25,"Fruity, herbal, citrus, brown sugar, honey. Delicate acidity. Juicy body. Balanced")],
5:[(0,9.1,10.0,83.00,"Brown sugar, caramel, citrus, chocolate"),(9,10.1,10.0,82.74,"Nuts, cereal, citrus, vanilla. Fine acidity. Light body"),(18,10.1,10.0,82.49,"Brown sugar, caramel.")],
6:[(0,9.5,10.0,85.27,"Floral, fruity, red fruits, cherry. Bright acidity. Smooth body"),(21,10.5,10.0,84.64,"Fruity flavor, red fruits, apple. Bright acidity. Creamy body"),(42,9.5,10.0,83.74,"Caramel, blackberries, cherry. Clean residual. Low acidity. Light body")],
7:[(0,11.2,10.0,81.50,"Herbal, brown sugar, citrus"),(18,11.3,10.0,81.50,"Citrus, red fruits, honey, acidity, astringent, flat cup"),(36,11.1,10.0,84.00,"Red fruits, blackberries, fruity, caramel, citrus, brown sugar. Dry residual. Balanced and clean body")],
8:[(0,9.8,10.0,81.75,"Sweet, straw, citrus"),(9,10.6,10.0,83.13,"Citrus, floral, jasmine, chocolat, caramel, walnut. Acidity and medium body"),(18,10.4,10.0,83.63,"Caramel, citrus, brown sugar, honey. Balanced body")],
9:[(0,11.3,10.0,80.88,"Herbal, nuts"),(9,11.4,10.0,81.50,"Brown sugar, chocolat, cereal, flat cup"),(18,11.5,10.0,81.50,"Herbal, brown sugar, dry. Low acidity, cereal")],
10:[(0,11.2,10.0,82.50,"Chocolate, brown sugar, caramel, citrus"),(9,11.5,10.0,82.25,"Brown sugar, chocolat"),(18,11.3,10.0,82.13,"Citrus, caramel, brown sugar, honey")],
11:[(0,11.4,10.0,81.50,"Herbal, brown sugar, citrus"),(18,11.2,10.0,81.50,"Citrus, brown sugar, caramel"),(36,10.7,10.0,83.00,"Vanilla, citrus, herbal, cane. Fine acidity. Residual straw")],
12:[(0,10.3,10.0,81.50,"Herbal, honey"),(7,10.4,10.0,82.75,"Caramel, citrus, brown sugar, species. Residual cereal"),(14,11.4,10.0,81.63,"Herbal, cereal. Low acidity. Medium and light body")],
13:[(0,9.8,10.0,83.00,"Caramel, brown sugar, citric, fruity, blackberries"),(8,10.2,10.0,82.75,"Brown sugar, red fruits, citrus"),(16,11.0,10.0,83.63,"Brown sugar, citric, chocolate, spicy")],
14:[(0,9.8,10.0,81.88,"Citrus, herbal, caramel, cereal"),(5,10.2,10.0,82.00,"Herbal, brown sugar, citrus"),(10,10.0,10.0,81.75,"Herbal, citrus, brown sugar. Dry and rough residual")],
15:[(0,9.0,10.0,82.75,"Citrus, caramel, fruit, brown sugar"),(8,10.6,10.0,83.25,"Caramel, floral, citrus, floral"),(16,10.6,10.0,83.50,"Citrus, floral, caramel")],
16:[(0,10.6,10.0,83.50,"Caramel, chocolat, brown sugar, honey, floral, rose, tea. Consistent balance"),(7,10.2,10.0,82.50,"Citrus, brown sugar, herbal, nuts, honey. Low acidity."),(14,10.1,10.0,82.50,"Nuts, herbal, cereal fragrance, citrus, medium herbal background. Light body")],
17:[(0,10.7,10.0,83.63,"Brown sugar, citrus, honey"),(8,9.7,10.0,83.00,"Chocolat, caramel, brown sugar, nuts. Clean residual. Medium acidity"),(16,10.1,10.0,82.13,"Yellow fruits, citrus, caramel, fruit flavor. Dry residual")],
18:[(0,11.2,10.0,81.13,"Caramel, chocolat, nuts"),(9,11.0,10.0,82.38,"Nuts, herbal, brown sugar, citric. Acidity and medium body"),(18,10.7,10.0,82.13,"Citrus, caramel, herbal, flat cup, cereal. Dry residual")],
19:[(0,11.6,10.0,85.13,"Caramel, citrus, spicy, balanced, clean residual, fruity, grapes, cane. Juicy body"),(9,11.6,10.0,83.13,"Citrus, orange, brown sugar, yellow fruits, residual straw-cereal. Fine acidity. Juicy body"),(18,11.8,10.0,83.13,"Citrus, caramel, brown sugar. Medium acidity. Dry and cereals residual.")],
20:[(0,11.2,10.0,83.13,"Citrus, brown sugar, caramel"),(9,12.1,0.00,52.00,"Contaminated"),(18,10.7,10.0,82.75,"Red fruits, citrus, orange, chocolate. Dry residual. Acidity and body medium.")],
}
MULTI={(3,10),(3,20),(4,9),(4,18),(6,0),(6,21),(6,42),(7,36),(8,9),(16,0),(16,7),(16,14),(17,8),(18,9),(19,0),(19,9),(19,18),(20,18)}
src="%s|Table S10（補足・手で写した）"%D977
for f,lst in S10.items():
    for t,(h,moist,cc,sca,desc) in enumerate(lst,1):
        code=f"F{f}T{t}"; run=alias977.get(f"{code}_ITS","")
        n=f"試料＝その時点で槽から取り出し乾かした豆のカップ（論文の ST{t}）。run は同じ農園・同じ時点のムシラージの ITS（物は別）"
        n2=n+("。記述語は PDF の文字で行が崩れていたので並びから割り当てた。E が表の絵と照合（parts/E_work/flavor_check_v1.md・2026-12-19・一致）" if (f,h) in MULTI else "")
        if f==16:
            fx="。F16 の時点は原典の中で食い違う：Table S10＝0/7/14 h・Table S1＝全体 16 h・Table S3＝0/8/16 h（論文の誤記と推測）。T1–T3 への当て方は並びのとおり"
            n+=fx; n2+=fx
        rows+= [["PRJNA977712",code,run,"SCA","Total SCA score",f"{sca:.2f}","点",src,"本文",n],
                ["PRJNA977712",code,run,"SCA","Clean cup",f"{cc:g}","点",src,"本文",n],
                ["PRJNA977712",code,run,"その他","Humidity（豆の水分）",f"{moist:g}","%",src,"本文",n],
                ["PRJNA977712",code,run,"官能","Sensory description",desc,"",src,"本文",n2]]
        rows[-4][9]+=f"。fermentation time={h} h"
# --- PRJNA940080 Table S1：SCA と欠点・pH ---
import importlib, sys, os
sys.path.insert(0,"scripts"); S=importlib.import_module("D5_07_supp")
txt=open("parts/D5_work/supp/ferm9040343_supp.pdf.txt",encoding="utf-8").read()
pH={}
for m in re.finditer(r"^(F\d\d)\b.*?\n?.*?(\d+(?:\.\d+)?)\s+(\d\.\d+) ± [\d.]+ ([\d.]+) ± [\d.]+ (\d\.\d+) ± [\d.]+ ([\d.]+) ± [\d.]+ ([\d.]+) ± ([\d.]+) (\w+)",txt[txt.index("Table S1."):txt.index("Table S2.")],re.M|re.S):
    pH[int(m.group(1)[1:])]=(m.group(3),m.group(5),m.group(7),m.group(8),m.group(9))
srcS1="%s|Table S1（補足・PDF の文字から読んだ）"%D940
for f in range(1,21):
    typ,tot,tb,te,sca,dfc=S.S1_940[f]
    runs=f"{lib940.get('CD%02d'%f,'')}(CD); {lib940.get('CF%02d'%f,'')}(CF)"
    n="run は library_name の記号で対応（読み数の一致・照合の台本は内部・公開に含まない）。記号→F 番号は推測。SCA は発酵を終えた豆のカップ（Q グレーダー 3 人・3 反復の平均）。同じ発酵のバッチは PRJNA1305218 にもある（推測）"
    rows.append(["PRJNA940080",f"F{f:02d}",runs,"SCA","SCA score",f"{sca:g}","点",srcS1,"本文",n+(f"。±{pH[f][3]}" if f in pH else "")])
    rows.append(["PRJNA940080",f"F{f:02d}",runs,"官能","Defects",dfc,"",srcS1,"本文",n])
    if f in pH:
        rows.append(["PRJNA940080",f"CD{f:02d}",lib940.get('CD%02d'%f,''),"その他","pH（発酵の始め・豆の塊）",pH[f][0],"",srcS1,"本文",n])
        rows.append(["PRJNA940080",f"CF{f:02d}",lib940.get('CF%02d'%f,''),"その他","pH（発酵の終わり・豆の塊）",pH[f][1],"",srcS1,"本文",n])
# --- PRJNA940080 Table S2：生豆の GC-MS（ピーク面積×10^4・19 農園・F05 なし） ---
seg=txt[txt.index("Table S2."):txt.index("Table S3.")]
farms=[1,2,3,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]
CLASSES={"Alcohols","Amides & Amines","Esters & Ketones","Furans & Pyrazines","Aldehydes","Pyridines & Pyrrolidines","Lactones"}
cls="";buf=[];ncmp=0
V=r"(?:n\.d|\d+(?:\.\d+)?)"
for line in seg.splitlines():
    s=line.strip()
    if not s or s.startswith("=====") or s.startswith("Table S2") or s.startswith("Compounds") or s.startswith("Ret.") or s.startswith("Time") or s.startswith("(min)") or s.startswith("GC-MS peak") or s.startswith("F01 F02") or s.startswith("Abbreviations"): continue
    if s in CLASSES: cls=s; buf=[]; continue
    m=re.match(rf"^(.*?)\s*(\d+\.\d+)\s+((?:{V}\s+){{18}}{V})$",s)
    if m:
        name=(" ".join(buf+[m.group(1)])).replace("- ","-").strip(); buf=[]
        vals=m.group(3).split(); ncmp+=1
        for f,v in zip(farms,vals):
            runs=f"{lib940.get('CD%02d'%f,'')}(CD); {lib940.get('CF%02d'%f,'')}(CF)"
            rows.append(["PRJNA940080",f"F{f:02d}",runs,"GC-MS",f"{name}（{cls}・RT {m.group(2)} min）",("n.d" if v=="n.d" else v),"ピーク面積×10^4",
                         "%s|Table S2（補足・PDF の文字から読んだ）"%D940,"本文","生豆の HS-SPME/GC-MS。n.d＝検出されず。名前が 2 行以上に割れた物は行をつないだ"])
    else:
        buf.append(s)
w=csv.writer(open("20_flavor_tables/D5_flavor_v1.tsv","w",encoding="utf-8"),delimiter="\t",lineterminator="\n"); w.writerow(HEAD)
for r in rows: w.writerow([str(x).replace("\t"," ").replace("\n"," ") for x in r])
print("rows",len(rows),"GC-MS 化合物",ncmp,"pH 読めた農園",len(pH))
