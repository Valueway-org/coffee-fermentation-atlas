"""手順A-3：採否を確定し、
 ① 03_catalog/10_target_projects_v1.tsv（1 行＝1 プロジェクト）
 ② 03_catalog/raw/A_runs_all.tsv（1 行＝1 run・目録の型の前半＋BioSample 全属性を JSON で）
を作る。採否の理由は DECISION に手で書いた（s07_review.txt を読んで決めた）。"""
import collections, csv, io, json, os, re, sys, xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(__file__))
from common import get, EUTILS, BASE

# 採否：区分＝コア（収穫後の発酵・加工の試料を含む）／周辺（収穫後だが発酵・加工の過程ではない）／除外
DECISION = {
 "PRJEB67468": ("コア", "ウェット発酵（スターター接種区と自然発酵区）の試料。コロンビア・Castillo"),
 "PRJNA977378": ("コア", "発酵中のムシラージ（16S）。コロンビア Cesar の農園"),
 "PRJNA977712": ("コア", "発酵中のムシラージ（ITS）。PRJNA977378 と対"),
 "PRJNA1194492": ("コア", "ハニー加工のムシラージ残し方の違い（16S/ITS）。雲南保山"),
 "PRJNA1267765": ("コア", "SIAF（自己誘導嫌気発酵）の果実。条件違い（submerged/solid-state・時間）"),
 "PRJNA1012468": ("コア", "カーボニックマセレーション（温度×時間）の ITS。ブラジル ES 州"),
 "PRJNA728639": ("コア", "収穫後加工（ドライ／ウェット×乾燥日数）の豆。メキシコ Chiapas・アラビカ/ロブスタ"),
 "PRJEB30538": ("コア", "ウェット発酵・脱ムシラージの有無（ITS）"),
 "PRJEB30537": ("コア", "ウェット発酵・脱ムシラージの有無（16S V4）。PRJEB30538 と対"),
 "PRJNA706460": ("コア", "ブラジル ES 州の発酵（16S/ITS）。標高らしき数字が試料名に入る"),
 "PRJEB29145": ("コア", "ウェット加工の多面解析（エクアドル）。葉・土・花などの環境試料も含む＝試料ごとに区別が要る"),
 "PRJNA1472785": ("コア", "発酵したムシラージ（16S/ITS）。ボヤカ・Lengupa の複数農園"),
 "PRJNA940080": ("コア", "ウェット発酵の始めと終わり（キンディオ 20 農園）。論文 DOI が BioProject に登録済"),
 "PRJNA1120893": ("コア", "カネフォラの従来法 vs SIAF（16S V3/V4・ITS）"),
 "PRJNA1089065": ("コア", "雲南の発酵コーヒー（ITS）"),
 "PRJNA1088924": ("コア", "雲南の発酵コーヒー（16S）。PRJNA1089065 と対"),
 "PRJNA913882": ("コア", "自然発酵の遷移（上・中・下層×時間）の液体。ブラジル Paraná"),
 "PRJNA1530974": ("コア", "ガラパゴスの農園の発酵（7 試料）＋環境試料（木・土・苔など）"),
 "PRJEB94051": ("コア", "ナリーニョの固相発酵（16S/ITS）"),
 "PRJNA1089976": ("コア", "雲南のドライ／セミドライ加工（16S）"),
 "PRJNA1089988": ("コア", "雲南のドライ／セミドライ加工（ITS）。PRJNA1089976 と対"),
 "PRJEB14106": ("コア", "ウェット 2 法×ドライ 2 法（エクアドル）。試料名が coffee／coffee processing だけで、試料名から加工法を区別できない"),
 "PRJNA940996": ("コア", "発酵中のムシラージ（16S/ITS）。コロンビア"),
 "PRJNA1247244": ("コア", "雲南の強化発酵（ITS）"),
 "PRJNA1247230": ("コア", "雲南の強化発酵（16S）。PRJNA1247244 と対"),
 "PRJNA1254155": ("コア", "長時間発酵（半嫌気／嫌気×時間）。マニサレス"),
 "PRJEB38035": ("コア", "ペルー北部の自然発酵（ショットガン）"),
 "PRJNA1302651": ("コア", "モザンビーク Chimanimani の発酵（16S/ITS・時間）"),
 "PRJNA1439413": ("コア", "スターター接種（S. cerevisiae・P. fermentans）とバックスロッピング（ショットガン）。加工法の属性あり"),
 "PRJNA1251855": ("コア", "雲南・標高違いの発酵コーヒー（ITS）"),
 "PRJNA1251849": ("コア", "雲南・標高違いの発酵コーヒー（16S）。PRJNA1251855 と対"),
 "PRJNA992238": ("コア", "雲南の発酵コーヒー（ITS・時間）"),
 "PRJNA992233": ("コア", "雲南の発酵コーヒー（16S・時間）。PRJNA992238 と対"),
 "PRJNA1305218": ("コア", "コロンビアの産業規模の発酵（ショットガン・酵母 MAG）"),
 "PRJEB24129": ("コア", "64 時間の発酵の時系列（ショットガン・エクアドル推測）"),
 "PRJEB31746": ("コア", "ウェット発酵・脱ムシラージの有無（ショットガン）。PRJEB30537/30538 と同じ実験（推測）"),
 "PRJNA1251858": ("コア", "雲南・時間違いの発酵コーヒー（16S）"),
 "PRJNA1251860": ("コア", "雲南・時間違いの発酵コーヒー（ITS）。PRJNA1251858 と対"),
 "PRJNA666881": ("コア", "ホンジュラスの発酵の液体＋汚染源（果実・葉・土・果肉除去の水）"),
 "PRJNA1031157": ("コア", "カネフォラの収穫前後。44 試料に hours_of_fermentation・temperature の属性あり。土 18 試料も含む"),
 "PRJNA1578607": ("コア", "雲南の発酵コーヒー（16S）。2026-12-15 公開＝前回の調べの後に出た物。ENA には未反映"),
 "PRJNA1578613": ("コア", "雲南の発酵コーヒー（ITS）。PRJNA1578607 と対。2026-12-15 公開・ENA 未反映"),
 # 周辺
 "PRJNA640149": ("周辺", "ルワンダの生豆（ポテト臭の欠点）。加工の後の豆だが発酵の過程の試料ではない"),
 "PRJNA1379250": ("周辺", "ルワンダの生豆のポテト臭（ITS）。library_strategy が RNA-Seq と登録されているがメタバーコーディング"),
 "PRJNA1479068": ("周辺", "収穫した果実の保存法（凍結乾燥・-80℃・4℃）の比較。加工ではなく試料保存の方法の研究"),
 "PRJNA1207777": ("周辺", "収穫前の果実の皮（未熟・完熟×3 品種・ショットガン）。加工の前"),
 "PRJNA626678": ("周辺", "コーヒー畑の果実 25 試料＋土。収穫前の果実（推測）"),
 # 除外
 "PRJNA1308768": ("除外", "動物に食べさせた豆の研究だが配列は人の便（gut metagenome）"),
 "PRJDB6640": ("除外", "ジャコウネコの便の菌叢（豆そのものではない）"),
 "PRJNA1222295": ("除外", "焙煎豆を与えたマウスの腸"),
 "PRJNA753244": ("除外", "畑の土"),
 "PRJNA378594": ("除外", "根の周りの土"),
 "PRJNA903488": ("除外", "生きた木の葉と果実の内生菌（モザンビーク）。加工の前"),
 "PRJNA1298541": ("除外", "生きた木の果実・葉・根・土（さび病の抵抗性）。加工の前"),
 "PRJNA1085872": ("除外", "カカオとコーヒーの畑の土（16S）"),
 "PRJNA1085877": ("除外", "カカオとコーヒーの畑の土（18S）"),
 "PRJNA1085878": ("除外", "カカオとコーヒーの畑の土（ITS）"),
 "PRJNA753203": ("除外", "発酵したコーヒーかす（抽出後）を牛ふんに混ぜた試験"),
 "PRJNA1415509": ("除外", "単離株のゲノム（Leuconostoc）＝群集の試料ではない"),
 "PRJNA1473496": ("除外", "単離株のゲノム（Gluconobacter）"),
 "PRJNA1272798": ("除外", "単離株のゲノム（Leuconostoc sp. EDS1.7Y）"),
 "PRJNA1314311": ("除外", "根と土（アグロフォレストリー）"),
 "PRJNA1284953": ("除外", "単離株（植物病の拮抗菌）"),
 "PRJNA343503": ("除外", "フルーツシェイク（コーヒーではない）"),
}

FIELDS_ENA = json.load(open(os.path.join(BASE, "raw", "s06_runs.json")))
bs = json.load(open(os.path.join(BASE, "raw", "s06_biosamples.json")))
bp = json.load(open(os.path.join(BASE, "raw", "s06_bioprojects.json")))
nc = json.load(open(os.path.join(BASE, "raw", "s02_ncbi_runinfo.json")))["ncbi_runs"]

# ENA に無い 2 件は NCBI runinfo から作り、BioSample を取る
runs = [r for r in FIELDS_ENA if r["review_project"] in DECISION]
have = {r["review_project"] for r in runs}
extra_bs = []
for p in DECISION:
    if p in have:
        continue
    for r in nc:
        if r["BioProject"] != p:
            continue
        runs.append({"run_accession": r["Run"], "experiment_accession": r["Experiment"], "sample_accession": r["BioSample"],
                     "secondary_sample_accession": r["Sample"], "sample_alias": r["SampleName"], "study_accession": p,
                     "secondary_study_accession": r["SRAStudy"], "library_name": r["LibraryName"], "library_strategy": r["LibraryStrategy"],
                     "library_source": r["LibrarySource"], "library_selection": r["LibrarySelection"], "library_layout": r["LibraryLayout"],
                     "instrument_platform": r["Platform"], "instrument_model": r["Model"], "base_count": r["bases"], "read_count": r["spots"],
                     "scientific_name": r["ScientificName"], "first_public": r["ReleaseDate"], "center_name": r["CenterName"],
                     "experiment_title": "", "review_project": p, "_from": "NCBI runinfo（ENA 未反映）"})
        extra_bs.append(r["BioSample"])
if extra_bs:
    for i in range(0, len(extra_bs), 100):
        ch = extra_bs[i:i + 100]
        j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "biosample", "term": " OR ".join(f"{s}[accn]" for s in ch), "retmode": "json", "retmax": 200}, sub="esearch", ext="json"))
        x = get(EUTILS + "efetch.fcgi", {"db": "biosample", "id": ",".join(j["esearchresult"]["idlist"])}, sub="biosample_xml", ext="xml")
        for b in ET.fromstring(x).findall("BioSample"):
            d = {"_title": b.findtext("Description/Title") or "", "_package": b.findtext("Package") or ""}
            for idn in b.findall("Ids/Id"):
                if idn.get("db_label") == "Sample name":
                    d["_sample_name"] = idn.text
            for a in b.findall("Attributes/Attribute"):
                d[a.get("attribute_name")] = (a.text or "").strip()
            bs[b.get("accession")] = d
    for p in ["PRJNA1578607", "PRJNA1578613"]:
        if p not in bp:
            j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "bioproject", "term": f"{p}[Project Accession]", "retmode": "json"}, sub="esearch", ext="json"))
            x = get(EUTILS + "efetch.fcgi", {"db": "bioproject", "id": j["esearchresult"]["idlist"][0], "retmode": "xml"}, sub="bioproject_xml", ext="xml")
            root = ET.fromstring(x)
            bp[p] = {"title": root.findtext(".//ProjectDescr/Title") or "", "description": re.sub(r"\s+", " ", root.findtext(".//ProjectDescr/Description") or ""),
                     "publications": [{"id": pub.get("id"), "db": pub.findtext("DbType")} for pub in root.findall(".//ProjectDescr/Publication")]}
    json.dump(bs, open(os.path.join(BASE, "raw", "s06_biosamples.json"), "w"), ensure_ascii=False)
    json.dump(bp, open(os.path.join(BASE, "raw", "s06_bioprojects.json"), "w"), ensure_ascii=False, indent=1)


def first(d, keys):
    for k in keys:
        v = d.get(k)
        if v and v.lower() not in ("missing", "not applicable", "not collected", "na", "n/a", "unknown", "not provided"):
            return v
    return ""


PROJECT_GENE = {  # 題・説明から読める単一遺伝子のプロジェクト（出どころ＝BioProject の題/説明）
    "PRJEB30537": ("16S-V4", "BioProject 説明: V4 region of the 16S rRNA gene"),
    "PRJEB30538": ("ITS-領域不明", "BioProject 説明: amplicon sequencing of the ITS region"),
    "PRJNA1578607": ("16S-領域不明", "BioProject 題: Bacterial community"),
    "PRJNA1578613": ("ITS-領域不明", "BioProject 題: F community（Fungal の略と推測）"),
    "PRJNA1012468": ("ITS-領域不明", "BioProject 説明: ITS short-read sequencing"),
    "PRJNA1120893": (None, "BioProject 説明: 16S rRNA V3/V4 region for bacteria and the ITS region for fungi"),
}


def _gene_of(text):
    t = text.upper().replace("–", "-")
    # プライマー名（ファイル名などに入っている）を先に見る
    for pat, reg in [(r"ITS1F.?ITS2|ITS5.?ITS2|ITS1.?ITS2R", "ITS1"), (r"ITS3.?ITS4|ITS86F?.?ITS4|FITS7.?ITS4|5\.8S.?ITS4", "ITS2"),
                     (r"338F.?806R|341F.?80[56]R|338F.?806|341F.?785R", "16S-V3V4"), (r"515F.?806R|515F.?926R", "16S-V4"),
                     (r"27F.?338R|27F.?534R", "16S-V1V2"), (r"799F.?1193R", "16S-V5V7"), (r"NL1.?NL4", "26S-D1D2")]:
        if re.search(pat, t):
            return reg
    if re.search(r"BACTERIAL ITS", t):
        return "不明（細菌のITSと登録・要確認）"
    for pat, reg in [(r"V3\s*[-/_ ]?\s*V?4", "16S-V3V4"), (r"V1\s*[-/_ ]?\s*V?2", "16S-V1V2"), (r"V5\s*[-/_ ]?\s*V?7", "16S-V5V7"),
                     (r"V4\s*[-/_ ]?\s*V?5", "16S-V4V5"), (r"(\b|_)V4(\b|_)", "16S-V4"), (r"ITS1(?!\d)(?!.*ITS2)", "ITS1"), (r"ITS2|ITS3.?ITS4|ITS86", "ITS2"),
                     (r"D1/D2|26S", "26S-D1D2")]:
        if re.search(pat, t):
            return reg
    b = re.search(r"16S|BACTERIA|(\b|_|-)BAC(\b|_|-)|PROK|ARCHAE", t)
    f = re.search(r"(\b|_|-)ITS(\b|_|-|\d)|FUNG|(\b|_|-)EUK|YEAST", t)
    if b and not f:
        return "16S-領域不明"
    if f and not b:
        return "ITS-領域不明"
    return ""


def marker(r, b, ptitle):
    """手法と領域。メタデータの文字から推す。run 固有の欄から順に見て、最初に決まった物を採る。"""
    if r["library_strategy"] in ("WGS", "WGA") or "shotgun" in r.get("library_construction_protocol", "").lower():
        return "shotgun", "shotgun", "メタデータ:library_strategy"
    p = r["review_project"]
    if p in PROJECT_GENE and PROJECT_GENE[p][0]:
        return "amplicon", PROJECT_GENE[p][0], PROJECT_GENE[p][1]
    cands = []
    for name in ["experiment_title", "experiment_alias", "run_alias", "library_name", "sample_alias", "sample_title", "library_construction_protocol"]:
        cands.append((_gene_of(r.get(name, "") or ""), f"メタデータ:{name}"))
    for name in ["_title", "_sample_name", "design_description", "target_gene", "pcr_primers"]:
        cands.append((_gene_of(b.get(name, "") or ""), f"BioSample:{name}"))
    cands.append((_gene_of(ptitle), "BioProject の題"))
    cands = [c for c in cands if c[0]]
    spec = [c for c in cands if "領域不明" not in c[0] and not c[0].startswith("不明")]
    pick = spec[0] if spec else (cands[0] if cands else None)
    if pick:
        g, src = pick
        if p == "PRJNA1120893" and g.startswith("16S"):
            g, src = "16S-V3V4", "BioProject 説明: 16S rRNA V3/V4"
        return "amplicon", g, src
    return "amplicon", "不明", "未確認（論文で確認）"


def stype(b, r):
    t = " ".join([b.get("isolation_source", ""), b.get("isolation source", ""), b.get("_title", ""), r.get("experiment_title", ""),
                  b.get("tissue", ""), b.get("env_medium", ""), b.get("environmental medium", ""), b.get("samp_mat_type", "")]).lower()
    if "soil" in r.get("scientific_name", "").lower():
        return "その他"
    for k, v in [("soil", "その他"), ("leaf", "その他"), ("leaves", "その他"), ("moss", "その他"), ("flower", "その他"), ("tree", "その他"),
                 ("water used", "発酵水"), ("liquid", "発酵水"), ("water", "発酵水"), ("mucilage", "ムシラージ"), ("bean", "豆"),
                 ("cherr", "果実"), ("fruit", "果実")]:
        if k in t:
            return v
    return ""


ROWS = []
for r in runs:
    b = bs.get(r["sample_accession"], {})
    p = r["review_project"]
    if DECISION[p][0] == "除外":
        continue
    assay, region, region_src = marker(r, b, bp.get(p, {}).get("title", ""))
    latlon = first(b, ["lat_lon", "lat lon"]) or (f"{r.get('lat')} {r.get('lon')}" if r.get("lat") else "") or \
        (f"{b.get('geographic location (latitude)','')} {b.get('geographic location (longitude)','')}".strip())
    ROWS.append({
        "run_accession": r["run_accession"], "experiment_accession": r["experiment_accession"], "biosample": r["sample_accession"],
        "sample_alias": r.get("sample_alias") or b.get("_sample_name", ""), "bioproject": p, "study_accession_ena": r.get("secondary_study_accession", ""),
        "country": first(b, ["geo_loc_name", "geographic location (country and/or sea)"]) or r.get("country", ""),
        "site": first(b, ["geographic location (region and locality)", "geo_loc_name"]),
        "lat_lon": latlon, "collection_date": first(b, ["collection_date", "collection date"]) or r.get("collection_date", ""),
        "sample_type": stype(b, r), "assay": assay, "target_region": region, "platform": (r.get("instrument_model") or r.get("instrument_platform", "")),
        "bases": r.get("base_count", ""),
        "mean_read_len": (round(int(r["base_count"]) / int(r["read_count"])) if (r.get("base_count") and r.get("read_count") and int(r["read_count"])) else ""),
        "class": DECISION[p][0], "region_src": region_src, "library_strategy": r["library_strategy"], "library_name": r.get("library_name", ""),
        "experiment_title": r.get("experiment_title", ""), "sample_title": b.get("_title", ""),
        "isolation_source": first(b, ["isolation_source", "isolation source"]), "scientific_name": r.get("scientific_name", ""),
        "first_public": r.get("first_public", ""), "meta_from": r.get("_from", "ENA filereport"),
        "biosample_attributes_json": json.dumps({k: v for k, v in b.items()}, ensure_ascii=False),
    })
cols = list(ROWS[0].keys())
with open(os.path.join(BASE, "raw", "A_runs_all.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for row in sorted(ROWS, key=lambda x: (x["bioproject"], x["run_accession"])):
        w.writerow({k: str(v).replace("\t", " ").replace("\n", " ") for k, v in row.items()})

# プロジェクトの表
by = collections.defaultdict(list)
for row in ROWS:
    by[row["bioproject"]].append(row)
allr = collections.defaultdict(list)
for r in runs:
    allr[r["review_project"]].append(r)
out = []
for p, (cls, why) in DECISION.items():
    rs = by.get(p, [])
    rr = allr.get(p, [])
    pubs = bp.get(p, {}).get("publications", [])
    attrs = collections.Counter()
    for s in {r["sample_accession"] for r in rr}:
        attrs.update(k for k in bs.get(s, {}) if not k.startswith("_"))
    countries = collections.Counter((x["country"] or "記載なし") for x in rs)
    out.append({
        "bioproject": p, "区分": cls, "ena_study": (rr[0].get("secondary_study_accession", "") if rr else ""),
        "title": bp.get(p, {}).get("title", ""),
        "country": "; ".join(f"{k}({v})" for k, v in countries.most_common()),
        "n_biosamples": len({r["sample_accession"] for r in rr}), "n_runs": len(rr),
        "Gbases": round(sum(int(r.get("base_count") or 0) for r in rr) / 1e9, 3),
        "assay": "; ".join(f"{k}:{v}" for k, v in collections.Counter(x["assay"] for x in rs).items()),
        "target_region": "; ".join(f"{k}:{v}" for k, v in collections.Counter(x["target_region"] for x in rs).items()),
        "sample_type": "; ".join(f"{k or '不明'}:{v}" for k, v in collections.Counter(x["sample_type"] for x in rs).items()),
        "first_public": min((r.get("first_public") or "") for r in rr) if rr else "",
        "bioproject_pub": "; ".join(f"{x.get('db')}:{x.get('id')}" for x in pubs),
        "biosample_attributes": ", ".join(k for k, _ in attrs.most_common()),
        "理由": why,
    })
with open(os.path.join(BASE, "10_target_projects_v1.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    for o in out:
        w.writerow({k: str(v).replace("\t", " ") for k, v in o.items()})
for cls in ["コア", "周辺", "除外"]:
    sel = [o for o in out if o["区分"] == cls]
    print(cls, "projects", len(sel), "biosamples", sum(o["n_biosamples"] for o in sel), "runs", sum(o["n_runs"] for o in sel),
          "Gb", round(sum(o["Gbases"] for o in sel), 1))
core = [x for x in ROWS if x["class"] == "コア"]
print("コア assay", collections.Counter(x["assay"] for x in core))
print("コア region", collections.Counter(x["target_region"] for x in core))
print("コア sample_type", collections.Counter(x["sample_type"] for x in core))

# INSDC 以外から足す行（GSA・MG-RAST）。10_対象 を作り直した後に続けて足す＝1 回流せば全部そろう
import subprocess
for extra in ["s14_gsa_cra040681.py", "s16_mgrast_mgp19659.py"]:
    subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), extra)], check=True)
