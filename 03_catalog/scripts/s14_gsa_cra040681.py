"""CRA040681（GSA・PRJCA061024）を目録に入れる。
出どころ：GSA の公開ページ（Chrome で閲覧・2026-12-18）と論文 10.3390/foods15081334（PMC13114948・NCBI efetch db=pmc で本文を取得＝papers/A_GSA/PMC13114948.xml・internal record, not included）。
GSA のページはプログラムからだとブラウザ確認で止まるため、ページで読んだ値をここに書き写した（手で写した値＝下の表）。"""
import csv, json, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOI = "10.3390/foods15081334"
# GSA の CRA ページ（実験・run・試料の対応）。CRR2875546〜59、CRX2696211〜24、SAMC7358342〜55
RUNS = []
for i in range(7):
    RUNS.append((f"CRR{2875546 + i}", f"CRX{2696211 + i}", f"SAMC{7358342 + i}", f"undried coffee beans-TPK_fresh{i + 1}", f"TPKfresh{i + 1}", "fresh", i + 1))
for i in range(7):
    RUNS.append((f"CRR{2875553 + i}", f"CRX{2696218 + i}", f"SAMC{7358349 + i}", f"dried coffee beans-TPK_dry{i + 1}", f"TPKdry{i + 1}", "dry", i + 1))
BS_CHECKED = {"SAMC7358342", "SAMC7358349"}  # 試料のページを開いて読んだ物
BS_ATTR = {"collection_date": "2025-04-09", "geo_loc_name": "China: Baoshan", "lat_lon": "25.1148516N 99.1607501E",
           "description": "To characterize the effect of drying on microbial dynamics of Typica Kopi Luwak beans", "organism": "plant metagenome"}

cols_all = open(os.path.join(BASE, "raw", "A_runs_all.tsv")).readline().rstrip("\n").split("\t")
with open(os.path.join(BASE, "raw", "A_runs_gsa.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols_all, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for run, crx, samc, title, name, kind, rep in RUNS:
        attrs = dict(BS_ATTR, sample_name=name, sample_title=title,
                     _checked="試料のページで確かめた" if samc in BS_CHECKED else "未確認（2 試料を開いて同じ値・残りも同じと推測）")
        w.writerow({
            "run_accession": run, "experiment_accession": crx, "biosample": samc, "sample_alias": name, "bioproject": "PRJCA061024",
            "study_accession_ena": "CRA040681", "country": "China: Baoshan", "site": "", "lat_lon": "25.1148516N 99.1607501E",
            "collection_date": "2025-04-09", "sample_type": "豆", "assay": "amplicon", "target_region": "16S-V3V4", "platform": "Illumina NextSeq 2000",
            "bases": "", "mean_read_len": "", "class": "周辺", "region_src": f"{DOI}|2.2.1（338F/806R・V3–V4）",
            "library_strategy": "OTHER", "library_name": "", "experiment_title": title, "sample_title": title,
            "isolation_source": "", "scientific_name": "plant metagenome", "first_public": "2026-03-31",
            "meta_from": "GSA 公開ページ（Chrome で閲覧）。塩基数は GSA のページに無い（ファイルの大きさのみ）",
            "biosample_attributes_json": json.dumps(attrs, ensure_ascii=False)})

# 目録の型（parts/D<n>_catalog.tsv と同じ列）
cols = open(os.path.join(BASE, "parts", "D1_catalog.tsv")).readline().rstrip("\n").split("\t")
os.makedirs(os.path.join(BASE, "parts"), exist_ok=True)
S21 = f"{DOI}|2.1"
with open(os.path.join(BASE, "parts", "A_GSA_catalog.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for run, crx, samc, title, name, kind, rep in RUNS:
        dry = kind == "dry"
        notes = [
            f"GSA 由来（CRA040681・PRJCA061024）。ジャコウネコ（Paradoxurus hermaphroditus）が食べて排せつした豆。civet 個体 {rep}（n=7・各個体の豆を均して 2 つに分け、一方を乾燥前 fresh、他方を天日乾燥 dry にした＝対の設計）（{S21}）",
            "process=other:civet_digested（定義 2-1 の系統に当てはまらない。果実ごと食べられ、消化を経て排せつされた豆）",
            "時点=乾燥の後（天日で約 2〜3 週間・含水率 約 10% w/w まで）; dry_days=14-21" if dry else "時点=排せつの直後・乾燥の前（すぐに処理し -80℃ で保存）",
            "洗っていない・糞の残りは無菌の道具で取り除いた（" + S21 + "）",
            "ferm_time=空欄（論文にも書かれていない：消化管の中の時間は記載なし）",
            "oxygen=空欄（論文にも書かれていない：消化管の中は嫌気と推測されるが、記載なし）",
            "temperature=空欄（発酵の温度は論文にも書かれていない）" + ("; 乾燥中の外気の平均 20℃（temp_kind=ambient・乾燥の温度で発酵の温度ではない）（" + S21 + "）" if dry else ""),
            "additive=空欄（論文にも書かれていない：添加物の記載なし）",
            "altitude=空欄（論文にも書かれていない）",
            "farm: 試料の提供元＝Maonika Coffee Co., Ltd.（Baoshan）。農園か加工場かは論文に書かれていない。7 頭は同じ飼い方で、同じ生産ロット（" + S21 + "）",
            "country・lat_lon・collection_date＝GSA BioSample（SAMC7358342・SAMC7358349 を開いて確かめた。残り 12 は未確認で同じ値と推測）",
            "bases＝空欄（GSA のページに塩基数が無い）",
        ]
        w.writerow({
            "run_accession": run, "experiment_accession": crx, "biosample": samc, "sample_alias": name, "bioproject": "PRJCA061024",
            "study_accession_ena": "CRA040681", "country": "China", "site": "Yunnan: Baoshan", "lat_lon": "25.1149 N 99.1608 E",
            "collection_date": "2025-04-09", "sample_type": "豆", "assay": "amplicon", "target_region": "16S-V3V4",
            "platform": "Illumina NextSeq 2000", "bases": "",
            "process": "other:civet_digested", "process_raw": ("dried Typica Kopi Luwak beans（sun-drying）" if dry else "undried Typica Kopi Luwak beans（freshly excreted）"),
            "process_src": S21, "process_conf": "本文",
            "variety": "Coffea arabica|Typica", "variety_src": S21, "variety_conf": "本文",
            "altitude_m": "", "altitude_src": "", "altitude_conf": "",
            "farm": "PRJCA061024:station:Maonika Coffee Co., Ltd.", "farm_src": S21, "farm_conf": "本文",
            "ferm_time_h": "", "ferm_time_src": "", "ferm_time_conf": "", "ferm_total_h": "", "sampling_time_h": "",
            "oxygen": "", "oxygen_src": "", "oxygen_conf": "",
            "temperature_c": "", "temperature_src": "", "temperature_conf": "",
            "additive": "", "additive_src": "", "additive_conf": "",
            "notes": "; ".join(notes)})

# 論文対応
with open(os.path.join(BASE, "parts", "A_GSA_paper_map.tsv"), "w", newline="") as f:
    f.write("bioproject\tdoi\tpmid\ttitle\tyear\tfulltext\tsample_alias_pattern\tmapping_note\n")
    f.write(f"PRJCA061024\t{DOI}\t42073222\tComparative Microbiota and Metabolite Profiles of Undried and Dried Typica Luwak (Civet) Coffee Beans\t2026\tOA本文\t"
            "TPKfresh<n>／TPKdry<n>（n＝ジャコウネコの個体 1〜7）\t論文の Data Availability に BioProject PRJCA061024。GSA の CRA ページにも同じ DOI。fresh と dry は同じ個体の豆を 2 つに分けた対（§2.1）。本文は NCBI PMC（PMC13114948）から取得。Europe PMC の本文 API は 500 を返した\n")

# 10_対象プロジェクト に 1 行足す（既にあれば足さない）
tp = os.path.join(BASE, "10_target_projects_v1.tsv")
lines = open(tp).read().splitlines()
hdr = lines[0].split("\t")
if not any(l.startswith("PRJCA061024\t") for l in lines):
    row = {"bioproject": "PRJCA061024", "区分": "周辺", "ena_study": "CRA040681",
           "title": "Drying-induced microbial dynamics of Typica Kopi Luwak beans（GSA の題）",
           "country": "China: Baoshan(14)", "n_biosamples": "14", "n_runs": "14", "Gbases": "",
           "assay": "amplicon:14", "target_region": "16S-V3V4:14", "sample_type": "豆:14", "first_public": "2026-03-31",
           "bioproject_pub": f"DOI:{DOI}; PMID:42073222", "biosample_attributes": "sample_name, sample_title, collection_date, geo_loc_name, lat_lon, description",
           "理由": "GSA 由来・ジャコウネコの消化を経た豆（乾燥前と天日乾燥後の対・7 個体）。発酵槽の加工ではないので周辺。塩基数は GSA のページに無いため空欄。run の行は raw/A_runs_gsa.tsv"}
    with open(tp, "a") as f:
        f.write("\t".join(row.get(h, "") for h in hdr) + "\n")
print("ok", len(RUNS))
