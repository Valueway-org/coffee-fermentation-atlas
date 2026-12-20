"""MG-RAST mgp19659（コロンビア・コーヒーの発酵・ショットガン 8 本）を目録に入れる（作成者の決め＝区分コア）。
出どころ：MG-RAST の公開 API（GET）
  https://api.mg-rast.org/project/mgp19659?verbosity=full → raw/mgrast/mgp19659_full.json
  https://api.mg-rast.org/metadata/export/mgp19659       → raw/mgrast/mgp19659_metadata.json
控えが無ければ取り直す。何度流しても同じ結果（10_対象 の行は既にあれば足さない）。"""
import csv, json, os, re, sys, urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(BASE, "raw", "mgrast")
os.makedirs(D, exist_ok=True)
SRC = {"full": ("https://api.mg-rast.org/project/mgp19659?verbosity=full", "mgp19659_full.json"),
       "meta": ("https://api.mg-rast.org/metadata/export/mgp19659", "mgp19659_metadata.json")}
J = {}
for k, (url, fn) in SRC.items():
    p = os.path.join(D, fn)
    if not os.path.exists(p):
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "coffee-fermentation-atlas/1.0 (read-only GET)"}), timeout=90) as r:
            open(p, "wb").write(r.read())
    J[k] = json.load(open(p))

mg = {m["metagenome_id"]: m for m in J["full"]["metagenomes"]}
samples = []
for s in J["meta"]["samples"]:
    d = {k: (v.get("value") if isinstance(v, dict) else v) for k, v in s["data"].items()}
    l = {k: (v.get("value") if isinstance(v, dict) else v) for k, v in s["libraries"][0]["data"].items()}
    m = mg[l["metagenome_id"]]
    samples.append((d, l, m))
samples.sort(key=lambda x: (x[0]["sample_name"][:3], int(re.search(r"H(\d+)$", x[0]["sample_name"]).group(1))))

TAG = "MG-RAST:mgp19659"
cols_all = open(os.path.join(BASE, "raw", "A_runs_all.tsv")).readline().rstrip("\n").split("\t")
with open(os.path.join(BASE, "raw", "A_runs_mgrast.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols_all, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for d, l, m in samples:
        bp = int(m["basepairs"].replace(",", "")); n = int(m["sequences"].replace(",", ""))
        w.writerow({"run_accession": l["metagenome_id"], "experiment_accession": l["mgrast_id"], "biosample": d["mgrast_id"],
                    "sample_alias": d["sample_name"], "bioproject": "mgp19659", "study_accession_ena": "", "country": d.get("country", ""),
                    "site": d.get("location", ""), "lat_lon": f"{d.get('latitude')} {d.get('longitude')}", "collection_date": d.get("collection_date", ""),
                    "sample_type": "", "assay": "shotgun", "target_region": "shotgun", "platform": f"Illumina {l.get('seq_model', '')}".strip(),
                    "bases": bp, "mean_read_len": round(bp / n) if n else "", "class": "コア", "region_src": "MG-RAST:sequence_type=WGS",
                    "library_strategy": "WGS", "library_name": l.get("metagenome_name", ""), "experiment_title": "", "sample_title": d["sample_name"],
                    "isolation_source": "", "scientific_name": "", "first_public": m["attributes"].get("publication_date", "")[:10],
                    "meta_from": "MG-RAST 公開 API（project verbosity=full・metadata/export）",
                    "biosample_attributes_json": json.dumps(d, ensure_ascii=False)})

cols = open(os.path.join(BASE, "parts", "D1_catalog.tsv")).readline().rstrip("\n").split("\t")
with open(os.path.join(BASE, "parts", "A_MGRAST_catalog.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for d, l, m in samples:
        name = d["sample_name"]
        h = int(re.search(r"H(\d+)$", name).group(1))
        arm = name[:-len(re.search(r"H\d+$", name).group(0))]
        notes = [
            "MG-RAST のみ・INSDC に写し無しと見られる（推測）",
            "論文が見つからない（Europe PMC で coffee fermentation と提出者の姓を引いて 0 件・2026-12-18）",
            f"project_description=Fermentation of coffee, Colombia（{TAG}）",
            f"処理の記号={arm}（TN＝無処理、T11＝処理 11 と推測。中身はメタデータに無い）",
            f"ferm_time_h={h} は試料名の H{h} を発酵の経過時間と読んだ推測（メタデータに時間の欄は無い）",
            "collection_date と collection_time（08:30）が 8 試料すべてで同じ＝時系列の実際の採取日時ではない可能性（推測）",
            "feature=bioreactor・material=organic material・biome=terrestrial biome（MG-RAST の試料の欄）",
            "process・variety・altitude・farm・oxygen・temperature・additive＝空欄（論文が見つからない・メタデータにも無い）",
        ]
        w.writerow({
            "run_accession": l["metagenome_id"], "experiment_accession": l["mgrast_id"], "biosample": d["mgrast_id"], "sample_alias": name,
            "bioproject": "mgp19659", "study_accession_ena": "", "country": d.get("country", ""), "site": d.get("location", ""),
            "lat_lon": f"{float(d['latitude']):.4f} N {abs(float(d['longitude'])):.4f} W", "collection_date": d.get("collection_date", ""),
            "sample_type": "", "assay": "shotgun", "target_region": "shotgun", "platform": f"Illumina {l.get('seq_model', '')}".strip(),
            "bases": int(m["basepairs"].replace(",", "")),
            "ferm_time_h": h, "ferm_time_src": f"{TAG}:sample_name", "ferm_time_conf": "推測",
            "sampling_time_h": h, "ferm_total_h": "",
            "notes": "; ".join(notes)})

with open(os.path.join(BASE, "parts", "A_MGRAST_paper_map.tsv"), "w") as f:
    f.write("bioproject\tdoi\tpmid\ttitle\tyear\tfulltext\tsample_alias_pattern\tmapping_note\n")
    f.write("mgp19659\t\t\t\t\t取得できない\tTNH<h>／T11H<h>（h＝0・14・18・24）\t論文が見つからない（Europe PMC・2026-12-18）。MG-RAST のみ・INSDC に写し無しと見られる（推測）\n")

tp = os.path.join(BASE, "10_target_projects_v1.tsv")
lines = open(tp).read().splitlines()
hdr = lines[0].split("\t")
if not any(x.startswith("mgp19659\t") for x in lines):
    tot = sum(int(m["basepairs"].replace(",", "")) for _, _, m in samples)
    row = {"bioproject": "mgp19659", "区分": "コア", "ena_study": "", "title": "Fermentation（MG-RAST の題・説明＝Fermentation of coffee, Colombia）",
           "country": f"Colombia({len(samples)})", "n_biosamples": str(len(samples)), "n_runs": str(len(samples)), "Gbases": f"{tot / 1e9:.3f}",
           "assay": f"shotgun:{len(samples)}", "target_region": f"shotgun:{len(samples)}", "sample_type": f"不明:{len(samples)}",
           "first_public": "2016-12-30", "bioproject_pub": "論文が見つからない",
           "biosample_attributes": "sample_name, collection_date, collection_time, collection_timezone, country, location, latitude, longitude, biome, feature, material, env_package",
           "理由": "MG-RAST のみ・INSDC に写し無しと見られる（推測）。コーヒーの発酵の時系列（TN／T11 の 2 処理×0・14・18・24 時間と推測）のショットガン。run の行は raw/A_runs_mgrast.tsv"}
    with open(tp, "a") as f:
        f.write("\t".join(row.get(h, "") for h in hdr) + "\n")
print("ok mgp19659", len(samples))
