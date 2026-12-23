#!/usr/bin/env python3
"""DL_03: 取れた run のリードの先頭にプライマーを当て、領域を決める。
- 各ファイルの全体から間をあけて約 N 本のリードを見る（先頭だけだと 16S と ITS が前後に並ぶファイルで偏るため・PRJNA940080 で分かった）（R1・R2 の両方。向きが混ざる作りもあるので F/R の両方を両方のリードで探す）。
- F 向きで最も多いプライマーと R 向きで最も多いプライマー（各々 MIN_FRAC 以上）の組で領域を決める。
入力: 01_download_log_v1.tsv。DL_02 の書く表に use・check_ok・file・region_std の列を足した物（足す台本は公開に無い）。
出力: 02_region_calls_all_runs_v1.tsv（全 run）・02_region_calls_v1.tsv（目録の region_std と食い違う物・目録が不明の物・決まらなかった物）
"""
import csv, sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from DL_primer import hit, region_of, read_fastq, sample_fastq, BY  # noqa: E402

BASE = Path(__file__).resolve().parents[1]
N = 2000
MIN_FRAC = 0.2


def norm_cat(r):
    return r


def agree(cat, det):
    """目録の region_std と決めた領域が合うか。"""
    if det.endswith("側のみ") and not cat.startswith("混在"):
        # 片側（プライマーを除いてつないだ単一のリード等）だけ当たった物：目録の領域の始めか終わりと合えば「片側で合う」
        mk, pos = det.replace("側のみ", "").split("-", 1)
        if "不明" in cat:
            return "片側だけ(目録は不明)" if cat.startswith(mk) else "決まらず"
        c = cat.replace("16S-", "")
        return "片側で合う" if (cat.startswith(mk) and pos in c) else "決まらず"
    if det == "不明" or det.endswith("側のみ"):
        return "決まらず"
    if cat.startswith("混在") or det.startswith("混在"):
        if not (cat.startswith("混在") and det.startswith("混在")):
            return "食い違い(混在の有無)"
        c = sorted(x.replace("16S-", "") for x in cat.split(":", 1)[1].split("+"))
        d = sorted(x.replace("16S-", "") for x in det.split(":", 1)[1].split("+"))
        return "一致(混在)" if c == d else "食い違い(混在の中身)"
    if "不明" in cat:
        return "目録は不明"
    c = cat.replace("16S-", "").replace("18S-", "")
    d = det.replace("16S-", "").replace("18S-", "")
    return "一致" if c == d else "食い違い"


def main():
    # 01_download_log_v1.tsv（DL_09 が束ねた物）の use=yes・check_ok=True のファイルを run ごとに
    runs = {}
    for r in csv.DictReader(open(BASE / "01_download_log_v1.tsv", encoding="utf-8"), delimiter="\t"):
        if r["use"] != "yes":
            continue
        g = runs.setdefault(r["run_accession"], {"run_accession": r["run_accession"], "bioproject": r["bioproject"],
                                                 "region_std": r["region_std"], "set": r["set"], "files": [], "ok": True})
        g["files"].append(BASE / r["file"])
        g["ok"] = g["ok"] and r["check_ok"] == "True"
    # 1 ファイルのリードの数の目安（ENA の read_count＝spot 数。ENA に無い run は NCBI の runinfo の spots）
    spots = {m["run_accession"]: int(m["read_count"] or 0)
             for m in csv.DictReader(open(BASE / "00_download_list_v1.tsv", encoding="utf-8"), delimiter="\t")}
    lg = BASE / "logs" / "DL_08_sra_runs.tsv"
    if lg.exists():
        for r in csv.DictReader(open(lg, encoding="utf-8"), delimiter="\t"):
            if r["run_accession"] not in spots and (r.get("reads_ena") or "").isdigit():
                spots[r["run_accession"]] = int(r["reads_ena"])
    out = []
    for m in runs.values():
        if not m["ok"]:
            continue
        files = m["files"]
        # _1/_2 を R1/R2 に（単一の物は R1 だけ）
        pairs = [p for p in files if p.name.endswith(("_1.fastq.gz", "_2.fastq.gz"))] or files
        cF, cR = Counter(), Counter()
        nreads = 0
        per_file = []
        for p in pairs:
            c = Counter()
            k = 0
            for h, s, q in sample_fastq(p, N, spots.get(m["run_accession"], 0)):
                k += 1
                c[hit(s) or "-"] += 1
            nreads = max(nreads, k)
            per_file.append((p.name, k, c))
            for name, v in c.items():
                if name == "-":
                    continue
                (cF if BY[name]["dir"] == "F" else cR)[name] += v
        denom = max(1, nreads)
        fF = cF.most_common(1)[0] if cF else ("", 0)
        fR = cR.most_common(1)[0] if cR else ("", 0)
        f = fF[0] if fF[1] / denom >= MIN_FRAC else ""
        rr = fR[0] if fR[1] / denom >= MIN_FRAC else ""
        det = region_of(f, rr)
        # マーカーごとにも組を作り、MIN_FRAC 以上のマーカーが 2 つ以上なら「混在:」で並べる
        dets = []
        for mk_ in ("16S", "ITS", "18S", "26S"):
            mF = Counter({k: v for k, v in cF.items() if BY[k]["marker"] == mk_})
            mR = Counter({k: v for k, v in cR.items() if BY[k]["marker"] == mk_})
            a = mF.most_common(1)[0] if mF else ("", 0)
            b = mR.most_common(1)[0] if mR else ("", 0)
            if max(a[1], b[1]) / denom >= MIN_FRAC:
                dets.append((mk_, region_of(a[0] if a[1] / denom >= MIN_FRAC / 2 else "", b[0] if b[1] / denom >= MIN_FRAC / 2 else ""),
                             a, b))
        if len(dets) < 2:
            dets = [("", det, fF if f else ("", 0), fR if rr else ("", 0))]
        else:
            det = "混在:" + "+".join(d[1] for d in dets)
        pF = "|".join(d[2][0] for d in dets).strip("|")
        pR = "|".join(d[3][0] for d in dets).strip("|")
        frF = "|".join(f"{d[2][1]/denom:.2f}" for d in dets if d[2][0])
        frR = "|".join(f"{d[3][1]/denom:.2f}" for d in dets if d[3][0])
        sqF = "|".join(BY[d[2][0]]["seq"] for d in dets if d[2][0])
        sqR = "|".join(BY[d[3][0]]["seq"] for d in dets if d[3][0])
        # 2 番目のマーカー（混在の兆し）
        markers = Counter()
        for name, v in (cF + cR).items():
            markers[BY[name]["marker"]] += v
        detail = " ".join(f"{fn}:" + ",".join(f"{a}={b/k:.2f}" for a, b in c.most_common(4)) for fn, k, c in per_file)
        out.append({"run_accession": m["run_accession"], "bioproject": m["bioproject"], "set": m["set"], "region_std": m["region_std"],
                    "region_det": det, "judge": agree(m["region_std"], det),
                    "primer_F": pF, "frac_F": frF, "seq_F": sqF,
                    "primer_R": pR, "frac_R": frR, "seq_R": sqR,
                    "marker_hits": ",".join(f"{a}={b}" for a, b in markers.most_common()),
                    "reads_checked": nreads, "detail": detail})
        print(m["run_accession"], det, flush=True)
    cols = list(out[0].keys())
    with open(BASE / "02_region_calls_all_runs_v1.tsv", "w", encoding="utf-8", newline="") as fo:
        w = csv.DictWriter(fo, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
    with open(BASE / "02_region_calls_v1.tsv", "w", encoding="utf-8", newline="") as fo:
        w = csv.DictWriter(fo, cols, delimiter="\t", lineterminator="\n"); w.writeheader()
        w.writerows([o for o in out if o["judge"] != "一致"])
    print(Counter(o["judge"] for o in out))


if __name__ == "__main__":
    main()
