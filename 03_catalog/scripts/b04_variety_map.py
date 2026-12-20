# 品種の書き方の揺れ → 正の名前・WCR の URL の対応表を書く（02_plan/01_variety_map_v1.tsv）
# 正の名前＝WCR 品種目録の見出し（h1）。WCR に無い品種は、育成元の名前を正とし wcr_url を空にする。
import csv,collections
# raw/wcr/*.tsv＝WCR の品種のページから取った控え（internal record, not included）。WCR の説明文は再配布しない＝対応表には URL だけ書く。
W={r["slug"]:r for r in csv.DictReader(open("raw/wcr/wcr_varieties.tsv"),delimiter="\t")}
raw={r["term_raw"]:r for r in csv.DictReader(open("raw/wcr/variety_raw_terms.tsv"),delimiter="\t")}
# (原文, 種, WCR slug または "", WCR に無い時の正の名前, 合い方, 注記, 確かさ)
M=[
("Typica","Coffea arabica","typica","","exact","","本文"),
("var. Typica","Coffea arabica","typica","","exact","","本文"),
("Coffea arabica L. var. Typica","Coffea arabica","typica","","exact","","メタデータ"),
("Coffea arabica var. Typica","Coffea arabica","typica","","exact","","メタデータ"),
("Typica skin mature group A","Coffea arabica","typica","","exact","品種名の後は試料の部位と熟度","メタデータ"),
("Caturra","Coffea arabica","caturra","","exact","","本文"),
("var. Caturra","Coffea arabica","caturra","","exact","","本文"),
("variety Caturra","Coffea arabica","caturra","","exact","","本文"),
("Coffea arabica L. var. Red Caturra","Coffea arabica","caturra","","narrow","実の色（赤）を残す＝品種は Caturra・色は WCR の区分に無い","メタデータ"),
("Coffea arabica L. var. Yellow Caturra","Coffea arabica","caturra","","narrow","実の色（黄）を残す","メタデータ"),
("Bourbon","Coffea arabica","bourbon","","exact","","本文"),
("var. Bourbon","Coffea arabica","bourbon","","exact","","本文"),
("variety Bourbon","Coffea arabica","bourbon","","exact","","本文"),
("Red Bourbon","Coffea arabica","bourbon","","narrow","実の色（赤）","本文"),
("variety Bourbon Tekisic","Coffea arabica","tekisic","","close","本文 §2.1 の写真の説明『Red Bourbon Tekisic (BT)』。WCR の Tekisic は Bourbon からの選抜","本文"),
("variety BT","Coffea arabica","tekisic","","close","10.3390/foods11121672 本文 §2.1 が BT を果皮の赤い Red Bourbon Tekisic の品種として書く＝BT は Red Bourbon Tekisic の略（確かめた）。区画の標高 1,600 m","本文"),
("Catuaí","Coffea arabica","catuai","","exact","","本文"),
("Catuai","Coffea arabica","catuai","","exact","アクセント記号なし","本文"),
("var. Catua","Coffea arabica","catuai","","exact","抽出時に í が切れた（原文は Catuaí と推測）","推測"),
("variety Catua","Coffea arabica","catuai","","exact","同上","推測"),
("cv Catua","Coffea arabica","catuai","","exact","同上","推測"),
("cv. Catuai Vermelho","Coffea arabica","catuai","","narrow","Vermelho＝赤。WCR は Catuai を 1 項目にまとめている","本文"),
("Coffea arabica|Catuaí Vermelho IAC 44","Coffea arabica","catuai","","narrow","IAC 44＝系統番号","本文"),
("Coffea arabica|Catuaí Amarelo IAC 86","Coffea arabica","catuai","","narrow","Amarelo＝黄","本文"),
("Coffea arabica|Red Catuaí 81","Coffea arabica","catuai","","narrow","81＝系統番号と推測","推測"),
("Coffea arabica var. Catuai-Garnica","Coffea arabica","catuai","","related","WCR の Catuai のページに『Garnica＝INMECAFÉ が Mundo Novo×Caturra Amarillo で作った』とある（Catuai と同じ親の組み合わせ）。Garnica 単独の項目は WCR に無い。Catuai と Garnica の混植か 1 つの名かは未確認","メタデータ"),
("Mundo Novo","Coffea arabica","mundo-novo","","exact","","本文"),
("var. Mundo Novo","Coffea arabica","mundo-novo","","exact","","本文"),
("cv. Mundo Novo","Coffea arabica","mundo-novo","","exact","","本文"),
("variety Mundo Novo","Coffea arabica","mundo-novo","","exact","","本文"),
("Pacamara","Coffea arabica","pacamara","","exact","","本文"),
("Catimor","Coffea arabica","","Catimor（品種群・WCR は群の説明を T8667 等に置く）","broad","Catimor は品種群の名前。WCR の個別項目は Catimor 129・Costa Rica 95・Lempira・IHCAFE 90 など","本文"),
("var. Catimor","Coffea arabica","","Catimor（品種群）","broad","同上","本文"),
("Coffea arabica|Catimor","Coffea arabica","","Catimor（品種群）","broad","雲南の Catimor は P 系統（P3・P4 等）が多いとされる（未確認）","本文"),
("Coffea arabica|Cartim","Coffea arabica","","Catimor（品種群）と推測","related","10.3389/fnut.2026.1817512 §2.1 は『Coffea Arabica cv. Cartim』（雲南・保山）とだけ書き、説明は無い（確かめた）。同じ保山の Fu 2026（10.48130/bpr-0026-0010）は Catimor と書く。Cartim＝Catimor の音訳・綴り違いと見るのは推測。値は原文の Cartim のまま残す","推測"),
("cv. Cartim","Coffea arabica","","Catimor（品種群）と推測","related","同上","推測"),
("Costa Rica","—","","品種ではない（国名）","none","本文を確かめた 3 本のうち 10.1128/msystems.01364-25 と 10.3389/fmicb.2021.671395 は国名として使っている。品種として出るのは 10.3390/foods11121672 の引用文献 [27] の説明だけ","本文"),
("variety Costa Rica","Coffea arabica","costa-rica-95","","close","10.3390/foods11121672 §3 の『the variety Costa Rica (C. arabica) … [27]』＝引用した他の研究の試料で、この論文の試料ではない。Costa Rica 95 を指すかは引用元を見ないと分からない","推測"),
("Coffea arabica var. Costa Rica","Coffea arabica","costa-rica-95","","close","PRJNA1284953 の host だけ（論文は未特定）。Costa Rica 95 と見るのは推測","推測"),
("Coffea arabica var. Marsellesa","Coffea arabica","marsellesa","","exact","","メタデータ"),
("Coffee plant_ var.Sarchimor-Marsellesa_ sick_Coffee Brown eye","Coffea arabica","marsellesa","","exact","Sarchimor は群の名前、Marsellesa は個別の品種","メタデータ"),
("Coffea arabica var. Geisha","Coffea arabica","geisha-panama","","close","WCR の項目は Geisha (Panama)。Gesha と綴る産地もある。どの系統かは未確認","メタデータ"),
("Catiguá","Coffea arabica","catigua-mg2","","close","WCR の項目は Catigua MG2（Timor Hybrid UFV 440-10 × Catuaí Amarelo IAC 86・EPAMIG）。MG1・MG3 の有無は未確認","本文"),
("cv. Catigu","Coffea arabica","catigua-mg2","","close","同上・á が切れた","推測"),
("Icatu","Coffea arabica","","Icatu（WCR に無い）","none","WCR の一覧に無い（確かめた）。IAC の品種","本文"),
("Coffea arabica|Arara","Coffea arabica","","Arara（WCR に無い）","none","WCR の一覧に無い（確かめた）。ブラジル Fundação Procafé の品種（未確認）","メタデータ"),
("Anacafe 14","Coffea arabica","anacafe-14","","exact","PRJNA1479464 の題名","メタデータ"),
("Castillo","Coffea arabica","","Castillo（WCR に無い・Cenicafé の品種）","none","WCR の一覧に無い（確かめた）。Caturra のページの歴史の文に『Castillo variety』として出る","本文"),
("var. Castillo","Coffea arabica","","Castillo（WCR に無い）","none","同上","本文"),
("Coffea arabica L. var Castillo","Coffea arabica","","Castillo（WCR に無い）","none","同上","メタデータ"),
("Coffea arabica|Castillo General","Coffea arabica","","Castillo General（WCR に無い）","narrow","Castillo の地域系統をまとめた名（Cenicafé）と推測","推測"),
("Colombia","Coffea arabica","","Colombia（WCR に無い・Cenicafé の品種）","none","国名と同じ綴り。品種の文脈の時だけ品種とする","推測"),
("varieties Colombia","Coffea arabica","","Colombia（WCR に無い）","none","同上","本文"),
("Coffea arabica L. var. Colombia","Coffea arabica","","Colombia（WCR に無い）","none","PRJEB94051 の host","メタデータ"),
("varieties Yellow Colombia","Coffea arabica","","Colombia（WCR に無い）","narrow","実の色（黄）","本文"),
("varieties YC","Coffea arabica","","Colombia（WCR に無い・Cenicafé の品種）","narrow","10.3390/foods11121672 本文 §2.1『Yellow Colombia (YC)』＝確かめた。黄色の果皮。標高 1,450 m","本文"),
("variety YI","Coffea arabica","","Icatu（WCR に無い）","narrow","10.3390/foods11121672 本文 §2.1『Yellow Icatú (YI)』＝確かめた。黄色の果皮。標高 1,450 m","本文"),
("Coffea arabica|Cenicafé 1","Coffea arabica","","Cenicafé 1（WCR に無い）","none","WCR の一覧に無い（確かめた）","本文"),
("Jackson","—","","品種ではない（著者名）","none","10.1007/s00253-014-5991-1 と 10.3390/microorganisms10091855 の Jackson は、どちらも引用文献の著者名（Jackson JS・Jackson C）だった＝拾い出しの誤り。目録の品種には使わない","本文"),
("Yunnan coffee","Coffea arabica","","不明（地名）","none","PRJNA1194492 の ecotype。品種ではなく産地","メタデータ"),
("Robusta","Coffea canephora","","—（種の通称）","broad","品種名ではなく種の通称。variety は `Coffea canephora|不明`","本文"),
("Conilon","Coffea canephora","","—（Conilon 群）","broad","Conilon は C. canephora の中の群（ブラジル）。個別のクローン名ではない","本文"),
("var. Conilon Promoted","Coffea canephora","","不明","related","10.3390/foods12010037 の言い方。意味は本文で","推測"),
("Vitoria","—","","品種ではない（著者名）","none","10.1016/j.fochms.2025.100344 の Vitoria は著者 Vitoria de Mello Sampaio の名前だった＝拾い出しの誤り","本文"),
("Vitória","Coffea canephora","","Vitória（WCR に無い）","none","10.1038/s41598-023-45465-w 表 1 の Genotype 欄（C. canephora・エスピリトサント州など 4 農場）。Incaper の Vitória Incaper 8142 を指すかは論文に書かれていない＝未確認","本文"),
("Catuai 81","Coffea arabica","catuai","","narrow","10.1038/s41598-023-45465-w 表 1 の Genotype 欄","本文"),
("Catuaí vermelho—44","Coffea arabica","catuai","","narrow","同上。Catuaí Vermelho IAC 44 と同じと見るのは推測","本文"),
("Conilon clone A1","Coffea canephora","","Conilon clone A1（WCR に無い）","none","WCR のロブスタの一覧に無い（確かめた）","メタデータ"),
("Coffea canephora clone A1","Coffea canephora","","Conilon clone A1","none","","メタデータ"),
("Coofea canephora clone A1","Coffea canephora","","Conilon clone A1","none","属名の綴り違い（原文のまま）","メタデータ"),
("Conilon clone LB1","Coffea canephora","","Conilon clone LB1（WCR に無い）","none","","メタデータ"),
("Conilon clone Verdim","Coffea canephora","","Conilon clone Verdim（WCR に無い）","none","","メタデータ"),
("Conilon clone 02","Coffea canephora","","Conilon clone 02（WCR に無い）","none","","メタデータ"),
("Conilon clone 153","Coffea canephora","","Conilon clone 153（WCR に無い）","none","","メタデータ"),
("Conilon clone 4 Baiano","Coffea canephora","","Conilon clone 4 Baiano（WCR に無い）","none","D1 は『Baiano 4』と書いた＝語順の揺れ","メタデータ"),
("Coffea canephora|Conilon clone Baiano 4","Coffea canephora","","Conilon clone 4 Baiano","none","語順を BioSample に揃える","メタデータ"),
]
# 色・系統番号の付いた名前は、目録の値（variety_value）では残す（定義 v1 §2-2）。正の名前（canonical_name）は WCR の親の項目
Q={"Coffea arabica L. var. Red Caturra":"Red Caturra","Coffea arabica L. var. Yellow Caturra":"Yellow Caturra","Red Bourbon":"Red Bourbon",
"cv. Catuai Vermelho":"Catuai Vermelho","Coffea arabica|Catuaí Vermelho IAC 44":"Catuai Vermelho IAC 44","Coffea arabica|Catuaí Amarelo IAC 86":"Catuai Amarelo IAC 86",
"Coffea arabica|Red Catuaí 81":"Red Catuai 81","varieties Yellow Colombia":"Yellow Colombia","Coffea arabica var. Catuai-Garnica":"Catuai-Garnica",
"varieties YC":"Yellow Colombia","variety YI":"Yellow Icatu","variety BT":"Red Bourbon Tekisic","variety Bourbon Tekisic":"Red Bourbon Tekisic","Coffea arabica|Cartim":"Cartim","cv. Cartim":"Cartim","Catuai 81":"Catuai 81","Catuaí vermelho—44":"Catuai Vermelho 44","Vitória":"Vitória","Coffea arabica|Castillo General":"Castillo General"}
H=["term_raw","species","canonical_name","variety_value","wcr_url","match_type","where_seen","note","conf"]
with open("../02_plan/01_variety_map_v1.tsv","w",newline="") as o:
    w=csv.writer(o,delimiter="\t",lineterminator="\n"); w.writerow(H)
    for t,sp,slug,alt,mt,note,conf in M:
        wr=W.get(slug) if slug else None
        if slug and not wr: note=(note+"; " if note else "")+f"WCR の {slug} を取れていない"
        name=wr["name"] if wr else alt
        val=f"{sp}|{name.split('（')[0]}" if name and not name.startswith(("—","不明")) else f"{sp}|不明"
        if t in Q: val=f"{sp}|{Q[t]}"
        if name.startswith("品種ではない"): val="品種ではない"
        src=raw.get(t,{}).get("sources","") or {"Vitória":"10.1038/s41598-023-45465-w|Table 1","Catuai 81":"10.1038/s41598-023-45465-w|Table 1","Catuaí vermelho—44":"10.1038/s41598-023-45465-w|Table 1"}.get(t,"")
        src={"varieties YC":"10.3390/foods11121672|2.1","variety YI":"10.3390/foods11121672|2.1","variety BT":"10.3390/foods11121672|2.1","variety Bourbon Tekisic":"10.3390/foods11121672|2.1","cv. Cartim":"10.3389/fnut.2026.1817512|2.1","variety Costa Rica":"10.3390/foods11121672|3（引用 [27]）"}.get(t,src)
        w.writerow([t,sp,name,val,wr["url"] if wr else "",mt,src,note,conf])
print(len(M))
