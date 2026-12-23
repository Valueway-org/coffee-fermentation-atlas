#!/usr/bin/env python3
"""1 つの研究×領域を、固定した 1 本の手順で通す（手順＝05_reanalysis/00_手順_v1.md＝internal record, not included）。

  1. run の一覧＝目録（03_catalog/public_data_catalog_v1.tsv）の bioproject×region_std。単/対は 00_download_list_v1.tsv の layout、
     そこに無い run だけ ENA の filereport。
  2. プライマーを当てる：最大 6 run の頭 5,000 読みで、scripts/primers.tsv のその領域の対（領域が不明の時は同じ印の全部）を試し、
     R1 の頭に正のプライマー・R2 の頭に逆のプライマーが見つかる割合の一番高い対を選ぶ。
     ≥50%＝除く（見つからない読みは捨てる）／<5%＝既に除かれている（頭は除かず、3' の読み抜けだけ除く。50 塩基未満は捨てる）／その間＝除く＋印を付ける。
     R1 に逆のプライマーが 20% 以上＝向きが混ざる（印を付けて止める）。
  3. cutadapt：-a FWD...rc(REV) / -A REV...rc(FWD)（5' は必ず・3' の読み抜けはあれば除く）。
  4. 切る長さ：除いた後の頭 5,000 読み（最大 10 run）の位置ごとの質の中央値を 5 塩基の窓で平均し、
     25 を下回る所で切る（読みの 9 割が届く長さまで）。
     16S の対は、切った長さの和 ≥ 増幅の長さの上限＋20 になるよう延ばす。ITS は切らない（長さが種で違う）。
  5. DADA2（P11_dada2.R）。既定（--stage asv）はここまで。
  6. 名前付けと属の表は --stage taxonomy で、P13_assign.R → P12_genus.py。
所要時間とメモリ（最大の常駐）は /usr/bin/time -l で測る。

使い方：
  ASV まで：      python3 -I P10_run_study.py <bioproject> <region_std> [--settings S2の設定.json] [--threads N]
  名前付け（R の S1 の印の後だけ）：
                  python3 -I P10_run_study.py <bioproject> <region_std> --stage taxonomy --s1-mark <印のファイル> [--refs main|main+compare]
"""
import argparse
import csv
import gzip
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROJ = ROOT.parent
ENV = ROOT / "env" / "amplicon2"  # v1（env/amplicon）は dada2 が読み込めない（P01c の注）
PY = str(ENV / "bin" / "python")
RSCRIPT = str(ENV / "bin" / "Rscript")
CATALOG = PROJ / "03_catalog" / "public_data_catalog_v1.tsv"

# v1.3（12_手順の変更_v1.3.md＝internal record, not included）：16S に副の GTDB r220 を足した（v5 §2-2・§2-5）。ITS は UNITE 10.2 を属で切った物
# （P02c・種まで 36,084 通りだと R が 12 GB を使い終わらない）。比べ用の UNITE 8.3 も同じく属で切った。全真核の照らしは外した。
REFS = {
    "16S": [{"label": "silva138.2", "trainset": str(ROOT / "ref/silva_138.2/silva_nr99_v138.2_toGenus_trainset.fa.gz")},
            {"label": "gtdb_r220", "trainset": str(ROOT / "ref/gtdb_r220/GTDB_bac120_arc53_ssu_r220_genus.fa.gz")}],
    "ITS": [{"label": "unite10.2", "trainset": str(ROOT / "ref/unite_10.2_fungi/unite_10.2_dynamic_toGenus.fa")}],
}
REFS_COMPARE = {
    "16S": [{"label": "silva138.1", "trainset": str(ROOT / "ref/compare_silva_138.1/silva_nr99_v138.1_train_set.fa.gz")}],
    "ITS": [{"label": "unite8.3qiime", "trainset": str(ROOT / "ref/compare_unite_8.3_qiime_fungi/unite_8.3_dynamic_toGenus.fa")}],
}

IUPAC = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
         "B": "V", "V": "B", "D": "H", "H": "D", "N": "N"}


def rc(s):
    return "".join(IUPAC[c] for c in reversed(s.upper()))


def log(msg):
    print(time.strftime("[%H:%M:%S] ") + msg, flush=True)


def head_fastq(src, dst, n):
    with gzip.open(src, "rt") as f, open(dst, "w") as w:
        for i, ln in enumerate(f):
            if i >= 4 * n:
                break
            w.write(ln)


RE_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
            "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGTN]"}


def cut_rate(fq, primer, work):
    """v1.14：fq の読みの頭（プライマーの長さ＋10 塩基の中）に primer の 3' 側 16 塩基が IUPAC で完全一致する割合。
    前は cutadapt の -g で読みのどこでも数え、V3V4 の読みの中の 515F まで数えていた"""
    core = primer[-16:]
    # v1.17：読みの N（読めなかった塩基）はどの塩基にも合うとみなす
    pat = re.compile("".join("[" + RE_IUPAC[c].strip("[]") + "N]" for c in core))
    span = len(primer) + 10
    n = hit = 0
    with open(fq) as f:
        for i, ln in enumerate(f):
            if i % 4 == 1:
                n += 1
                hit += bool(pat.search(ln[:span]))
    return hit / max(1, n)


def qual_profile(files, n=5000, stat="median"):
    """位置ごとの質の中央値"""
    cols = {}
    for fq in files:
        with gzip.open(fq, "rt") as f:
            for i, ln in enumerate(f):
                if i >= 4 * n:
                    break
                if i % 4 == 3:
                    for j, c in enumerate(ln.rstrip("\n")):
                        cols.setdefault(j, []).append(ord(c) - 33)
    # v1.8：読みの 9 割が届く長さ（L90）までだけを返す。切る長さが L90 を超えると、それより短い読みが
    # filterAndTrim で全部落ちる（10:52 の S2 の 16S-V3V4 で 0 読みになった）
    n_all = len(cols[0])
    L90 = 0
    while L90 in cols and len(cols[L90]) >= 0.9 * n_all:
        L90 += 1
    if stat == "q25":  # v1.11（C4）：位置ごとの下から 4 分の 1 の質
        return [sorted(cols[j])[len(cols[j]) // 4] for j in range(L90)]
    return [statistics.median(cols[j]) for j in range(L90)]


def trunc_at(prof, q=25, win=5):
    for j in range(len(prof) - win + 1):
        if statistics.mean(prof[j:j + win]) < q:
            return j
    return len(prof)


def timed(cmd, logf):
    """/usr/bin/time -l で流し、秒と最大の常駐（バイト）を返す"""
    t0 = time.time()
    with open(logf, "w") as lf:
        r = subprocess.run(["/usr/bin/time", "-l"] + cmd, stdout=lf, stderr=subprocess.STDOUT)
    txt = Path(logf).read_text()
    m = re.search(r"(\d+)\s+maximum resident set size", txt)
    return r.returncode, round(time.time() - t0, 1), int(m.group(1)) if m else None


PLAN_DIR = PROJ / "02_plan" / "第2段の設計の検討"  # internal record, not included


def check_gate(mark):
    """名前付けの門（計画 v5・R の指摘 13_R_S1の印_v1.md＝internal record, not included で直した）。全部を満たす時だけ開く：
    1. 印のファイルが 02_plan/第2段の設計の検討/13_R_S1の印_v<版>.md である（02_plan/第2段の設計の検討/ は internal record, not included）。
    2. 「判定＝」の行がちょうど 1 つあり、その値（** と括弧の注を除く）が「印を付ける」と完全に一致する
       （「直せば付ける」「付けない」などは閉じる）。
    3. 印のファイルの中に shasum の形（`<64 桁の sha256>  <プロジェクトからの道>`）で S1 のファイル（名に 08_S1_ を含む）が
       1 つ以上、うち 08_S1_固定_v*.md が 1 つ以上記録され、その全部が今のファイルの sha256 と一致する。
    返り値：(開くか, 理由の一覧, 印のファイルの sha256)"""
    import hashlib
    why = []
    p = Path(mark).resolve() if mark else None
    if p is None or not p.is_file():
        return False, ["印のファイルが無い"], None
    if p.parent != PLAN_DIR.resolve() or not re.fullmatch(r"13_R_S1の印_v\d+(\.\d+)?\.md", p.name):
        why.append(f"印のファイルの名か置き場が違う：{p}")
    txt = p.read_text(encoding="utf-8")
    verdicts = [re.sub(r"[*`]", "", ln.split("判定＝", 1)[1]).strip() for ln in txt.splitlines()
                if re.match(r"^\s*#*\s*判定＝", ln)]
    if len(verdicts) != 1:
        why.append(f"「判定＝」の行が 1 つでない（{len(verdicts)} 行）")
    else:
        v = re.split(r"[（(\s]", verdicts[0], maxsplit=1)[0]
        if v != "印を付ける":
            why.append(f"判定が「印を付ける」でない：「{v}」")
    pairs = re.findall(r"^\s*([0-9a-f]{64})\s+(\S*08_S1_\S+)\s*$", txt, flags=re.M)
    if not pairs:
        why.append("S1 のファイルの sha256 が shasum の形で記録されていない")
    elif not any(re.search(r"08_S1_固定_v[\d.]+\.md$", f) for _, f in pairs):
        why.append("08_S1_固定_v*.md の sha256 が記録されていない")
    for sha, f in pairs:
        fp = PROJ / f
        if not fp.is_file():
            why.append(f"記録された S1 のファイルが無い：{f}")
        elif hashlib.sha256(fp.read_bytes()).hexdigest() != sha:
            why.append(f"S1 のファイルの sha256 が今と違う：{f}")
    return (not why), why, hashlib.sha256(p.read_bytes()).hexdigest()


def taxonomy_stage(a, out, marker):
    """名前付け→属の表。門＝check_gate（R の S1 の印・判定と sha256）。門の結果と印の sha256 を結果に残す"""
    ok, why, mark_sha = check_gate(a.s1_mark)
    if not ok:
        sys.exit("名前付けの門は閉じている（計画 v5・R の S1 の印）：" + "／".join(why))
    pj = out / "params.json"
    params = json.loads(pj.read_text())
    if a.refs == "euk-check":
        # v1.10：ITS の t3 の界の見分けだけに UNITE 10.2 の全真核生物の版（属で切った物）を当てる。属の表は作らない
        if marker != "ITS":
            sys.exit("euk-check は ITS だけ")
        params["refs"] = {"label": ["unite10.2euk"],
                          "trainset": [str(ROOT / "ref/check_unite_10.2_euk/unite_10.2_euk_dynamic_toGenus.fa")]}
        tj = out / "params_taxonomy_euk.json"
        tj.write_text(json.dumps(params, ensure_ascii=False, indent=1))
        rc_, sec, rss = timed([RSCRIPT, str(Path(__file__).parent / "P13_assign.R"), str(tj)], out / "assign_euk.log")
        if rc_ != 0:
            sys.exit("界の見分けの名前付けが失敗（assign_euk.log を見る）")
        s = json.loads((out / "summary.json").read_text())
        s.update({"euk_check_s": sec, "euk_check_max_rss_gb": round(rss / 1e9, 2) if rss else None})
        (out / "summary.json").write_text(json.dumps(s, ensure_ascii=False, indent=1))
        log(f"界の見分けおわり：{sec} 秒・最大の常駐 {round(rss / 1e9, 2) if rss else '-'} GB")
        return
    refs = [dict(x) for x in REFS[marker]]
    if a.refs == "main+compare":
        refs += [dict(x) for x in REFS_COMPARE[marker] if x["trainset"] != "EUK"]
    params["refs"] = {"label": [x["label"] for x in refs], "trainset": [x["trainset"] for x in refs]}
    tj = out / "params_taxonomy.json"
    tj.write_text(json.dumps(params, ensure_ascii=False, indent=1))
    rc_, sec, rss = timed([RSCRIPT, str(Path(__file__).parent / "P13_assign.R"), str(tj)], out / "assign.log")
    if rc_ != 0:
        sys.exit("名前付けが失敗（assign.log を見る）")
    subprocess.run([sys.executable, "-I", str(Path(__file__).parent / "P12_genus.py"), str(out), marker], check=True)
    s = json.loads((out / "summary.json").read_text())
    s.update({"taxonomy_s": sec, "taxonomy_max_rss_gb": round(rss / 1e9, 2) if rss else None,
              "refs": params["refs"]["label"], "s1_mark": str(a.s1_mark), "s1_mark_sha256": mark_sha})
    (out / "summary.json").write_text(json.dumps(s, ensure_ascii=False, indent=1))
    log("名前付けおわり " + json.dumps(s, ensure_ascii=False))


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == "--check-gate":
        # 門だけを見る（配列は読まない）：python3 -I P10_run_study.py --check-gate <印のファイル>
        ok, why, sha = check_gate(sys.argv[2] if len(sys.argv) > 2 else None)
        print(f"門：{'開く' if ok else '閉じている'}・印のファイル {sys.argv[2] if len(sys.argv) > 2 else '-'}（sha256 {sha}）")
        for w in why:
            print("  理由：" + w)
        sys.exit(0 if ok else 3)
    ap = argparse.ArgumentParser()
    ap.add_argument("bioproject")
    ap.add_argument("region")
    ap.add_argument("--refs", default="main")
    ap.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    ap.add_argument("--pool", default="pseudo")
    ap.add_argument("--stage", choices=["asv", "taxonomy"], default="asv",
                    help="asv＝ASV まで（名前を付けない）／taxonomy＝名前付けと属の表（R の S1 の印の後だけ）")
    ap.add_argument("--s1-mark", default=None, help="taxonomy の時に要る：R が S1 に付けた印のファイル")
    ap.add_argument("--settings", default=None, help="S2 で固定した設定の json（無い時は手順書 §3 の既定の規則）")
    ap.add_argument("--marker", choices=["16S", "ITS"], default=None, help="混在 run（region が 混在:…）の時にどちらを通すか")
    ap.add_argument("--out-suffix", default=None, help="結果の置き場に足す印（S2 の候補を分ける）")
    ap.add_argument("--use-split", action="store_true", help="v1.16：役 DL が分けた run は split_fastq/<BP>/<run>_<界>_1/_2 を読む（ほかは raw）。分けた run は P06b --split の表（t2v2s_）で確かめる")
    ap.add_argument("--s1-runs", action="store_true", help="v1.18：S1 の始点終点の表 v1.1 で役が始点・終点・副終点・中間の run だけを流す（S4_ratios.py が領域を決める run と同じ）")
    a = ap.parse_args()
    if a.region.startswith("混在:"):
        if not a.marker:
            sys.exit("混在 run は --marker 16S か ITS を付ける（役 DL が分けた split_fastq を使う）")
        marker = a.marker
    else:
        marker = "16S" if a.region.startswith("16S") else "ITS" if a.region.startswith("ITS") else None
    if marker is None:
        sys.exit("領域が 16S か ITS でない（不明は先にプライマーで決める＝役 DL）：" + a.region)

    out = ROOT / "out" / a.bioproject / (a.region.replace(":", "_").replace("+", "_") + (f"_{marker}" if a.marker else ""))
    if a.out_suffix:  # v1.6：S2 の設定の候補ごとに別の置き場（例 out/<BP>/<region>__S2_C1/）
        out = out.parent / (out.name + "__" + a.out_suffix)
    if a.stage == "taxonomy":
        return taxonomy_stage(a, out, marker)
    work = out / "work"
    trimmed = out / "trimmed"
    for d in (work, trimmed):
        d.mkdir(parents=True, exist_ok=True)
    times = {}
    T0 = time.time()

    # 1) run の一覧
    with open(CATALOG) as f:
        cat = [r for r in csv.DictReader(f, delimiter="\t") if r["bioproject"] == a.bioproject and (r["region_std"] == a.region
               or (a.use_split and r["region_std"].startswith("混在:") and a.region in r["region_std"].split(":", 1)[1].split("+")))]
    # v1.19：--use-split の時は、目録で「混在:<この領域>+…」と直された run も含める（分けた側を読む）
    runs = sorted(r["run_accession"] for r in cat)
    if a.s1_runs:
        s1t = PROJ / "02_plan" / "第2段の設計の検討" / "08_S1_始点終点の表_v1.1.tsv"
        with open(s1t) as f:
            keep = {r["run"] for r in csv.DictReader(f, delimiter="\t") if r["role"] in ("始点", "終点", "副終点", "中間")}
        runs = [r for r in runs if r in keep]
        log(f"S1 の表の役のある run だけ：{len(runs)} run")
        if not runs:
            sys.exit("S1 の表に役のある run が無い")
    raw = ROOT / "raw_fastq" / a.bioproject
    # 単／対は役 DL の取得の一覧（00_download_list_v1.tsv の layout）、無い run は ENA の filereport（P03 が置く）
    lay = {}
    with open(ROOT / "00_download_list_v1.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            lay[r["run_accession"]] = r["layout"]
    if (raw / "00_filereport.tsv").exists():
        with open(raw / "00_filereport.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                lay.setdefault(r["run_accession"], r["library_layout"])
    layouts = {lay.get(r, "?") for r in runs}
    if len(layouts) != 1 or "?" in layouts:
        sys.exit(f"単と対が混ざるか分からない：{layouts}（分けて流す）")
    paired = layouts.pop() == "PAIRED"
    instruments = {r["platform"] for r in cat}  # 目録の機械の名（質の丸めの判定に使う）
    is_split = a.region.startswith("混在:")
    region_eff = a.region  # v1.12：プライマーの対の絞りと結果に使う領域（不明は t2 から・混在は界の側）
    if is_split:
        region_eff = [x for x in a.region.split(":", 1)[1].split("+") if x.startswith(marker)][0]

    # v1.12：入力の照合（P08・塩基数が ENA の base_count と合う・解凍できる）が全部「合格」の時だけ流す
    chk = ROOT / "out" / a.bioproject / "00_input_check.tsv"
    if not chk.exists():
        sys.exit(f"入力の照合が無い：{chk}（先に P08_verify_inputs.py {a.bioproject}）")
    with open(chk) as f:
        chkrows = {r["run"]: r["status"] for r in csv.DictReader(f, delimiter="\t")}
    badin = [r for r in runs if not chkrows.get(r, "").startswith("合格")]
    if badin:
        sys.exit(f"入力の照合で合格でない run がある（止める）：{badin[:5]}… {len(badin)} run")
    split = ROOT / "split_fastq" / a.bioproject
    split_runs = set()
    if a.use_split and not a.region.startswith("混在:"):  # v1.16：DL が分けた run（界の側の対のファイルがある run）
        split_runs = {r for r in runs if (split / f"{r}_{marker}_1.fastq.gz").exists()}
        log(f"分けた run を split_fastq から読む：{len(split_runs)} run")
        # v1.16b（作成者の決め・記録は内部・公開に含まない）：分けた run にも t2 を当てる（P06b --split の t2v2s の表・16S の対だけ）
        t2s = ROOT / "out" / a.bioproject / f"t2v2s_region_{a.region}.tsv"
        if not t2s.exists():
            sys.exit(f"分けた run の t2 の表が無い：{t2s}（先に P06b_t2_region_v2.py {a.bioproject} {a.region} --split）")
        with open(t2s) as f:
            t2srows = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")}
        bads = [r for r in split_runs if r not in t2srows or t2srows[r]["verdict"] != "一致"]
        if bads:
            sys.exit(f"分けた run の t2 で一致でない run がある（止める）：{bads} ")

    # v1.5（12_手順の変更_v1.5.md＝internal record, not included）：対の読みは run ごとの向きを t2 の表（P06b・t2v2_region_<region>.tsv）から読み、
    # 「入れ替わり」の run は _1 と _2 を入れ替えて渡す。表が無い・止める・混ざる run がある時は流さない。
    swap = set()
    t2rows = {}
    if not is_split:  # v1.7：単のリードも t2 の表を読む（判定の確かめと、プライマーが無い時の対の選び）
        t2 = ROOT / "out" / a.bioproject / f"t2v3_region_{a.region}.tsv"  # 作成者が認めた例外の直し（論文の対だけ）があればそれ
        if not t2.exists():
            t2 = ROOT / "out" / a.bioproject / f"t2v2_region_{a.region}.tsv"
        if not t2.exists():
            sys.exit(f"向きの表が無い：{t2}（先に P06b_t2_region_v2.py を流す）")
        with open(t2) as f:
            t2rows = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")}
        if "不明" in a.region:
            # v1.12：目録で領域が不明の研究は、S4_ratios.py と同じ決まりで t2 の read_region から領域を決める
            # （verdict は不明と比べて必ず「止める」なので使わない）。1 つにそろい・判定不能でなく・向きが混ざらない時だけ
            got = [t2rows[r] for r in runs if r in t2rows]
            regs = {g["read_region"] for g in got}
            if len(got) != len(runs) or len(regs) != 1 or "判定不能" in regs or any(g["orientation"] == "混ざる" for g in got):
                sys.exit(f"領域が不明で t2 から 1 つに決まらない（止める）：{sorted(regs)}")
            region_eff = regs.pop()
            if not region_eff.startswith(marker):
                sys.exit(f"t2 の領域 {region_eff} が界 {marker} と合わない（止める）")
            out = out.parent / region_eff  # S4 が読む置き場（決めた領域の名）
            work, trimmed = out / "work", out / "trimmed"
            for d in (work, trimmed):
                d.mkdir(parents=True, exist_ok=True)
            log(f"領域が不明：t2 から {region_eff} と決めた（置き場 {out}）")
        else:
            bad = [r for r in runs if r not in split_runs and (r not in t2rows or t2rows[r]["verdict"] != "一致")]
            if bad:
                sys.exit(f"t2 で一致でない run がある（止める）：{bad[:5]}… {len(bad)} run")
        swap = {r for r in runs if paired and r not in split_runs and t2rows.get(r, {}).get("orientation") == "入れ替わり"}

    def FQ(r, n):
        """入力の置き場の約束（手順書 §2）。対＝<run>_1/_2。単＝<run>_1 か ENA の名のままの <run>.fastq.gz。
        混在 run＝役 DL が分けた split_fastq/<bioproject>/<run>_<16S|ITS>_1/_2（DL_04 が _single を付けるのは、対のファイルもある run の単の読みだけ）。
        向きが入れ替わりの run は _1 と _2 を入れ替えて返す（v1.5）"""
        if r in swap:
            n = 3 - n
        if is_split or r in split_runs:
            if paired:
                return split / f"{r}_{marker}_{n}.fastq.gz"
            return split / f"{r}_{marker}_single.fastq.gz"
        p = raw / f"{r}_{n}.fastq.gz"
        if not paired and not p.exists():
            p = raw / f"{r}.fastq.gz"
        return p

    missing = [r for r in runs if not FQ(r, 1).exists() or (paired and not FQ(r, 2).exists())]
    if missing:
        sys.exit(f"fastq が無い run：{missing}")
    log(f"{a.bioproject} {a.region}：{len(runs)} run・{'対' if paired else '単'}・機械 {instruments}")

    # 2) プライマーを当てる
    t = time.time()
    with open(Path(__file__).parent / "primers.tsv") as f:
        pairs = [p for p in csv.DictReader(f, delimiter="\t") if p["region"].startswith(marker)]
    if "不明" not in region_eff:  # v1.14：領域が決まっている時は、その領域の対だけを当てる
        pairs = [p for p in pairs if p["region"] == region_eff]
    probe = runs[:: max(1, len(runs) // 6)][:6]
    rates = {p["pair_id"]: [] for p in pairs}
    mixed = []
    for r in probe:
        h1 = work / f"{r}_head_1.fq"
        head_fastq(FQ(r, 1), h1, 5000)
        h2 = None
        if paired:
            h2 = work / f"{r}_head_2.fq"
            head_fastq(FQ(r, 2), h2, 5000)
        for p in pairs:
            f1 = cut_rate(h1, p["fwd"], work)
            f2 = cut_rate(h2, p["rev"], work) if paired else f1
            rates[p["pair_id"]].append(min(f1, f2))
            mixed.append((r, p["pair_id"], cut_rate(h1, p["rev"], work)))
    mean_rate = {k: statistics.mean(v) for k, v in rates.items()}
    best = max(mean_rate, key=mean_rate.get)
    bp = next(p for p in pairs if p["pair_id"] == best)
    rate = mean_rate[best]
    mixed_best = statistics.mean(m[2] for m in mixed if m[1] == best)
    mode = "trim" if rate >= 0.5 else "absent" if rate < 0.05 else "trim_flag"
    log(f"プライマー：最良 {best}（{bp['region']}）割合 {rate:.3f}・R1 に逆向き {mixed_best:.3f}・扱い {mode}")
    if mixed_best >= 0.2:
        sys.exit("向きが混ざる（R1 に逆のプライマーが 20% 以上）。手順 §3-4 の扱いを先に決める")
    if bp["region"] != region_eff and mode != "absent":
        log(f"注意：目録の領域 {region_eff} とプライマーの領域 {bp['region']} が違う")
    times["primer_detect_s"] = round(time.time() - t, 1)

    # 3) cutadapt
    t = time.time()
    in1, in2 = [], []
    stats = {}
    if mode == "absent":
        # v1.7（12_手順の変更_v1.7.md＝internal record, not included）：頭のプライマーは既に無いが、増幅が読みより短いと 3' 側に逆のプライマーと
        # アダプターが読み抜けて残る（PRJEB67468 の ITS1 で R1 の 96%）。対は t2 の表で一番合った対（目録の領域の中）を使い、
        # 3' の読み抜けだけを除く（見つからない読みも残す）。
        pair_score = {}
        for row in t2rows.values():
            for tok in row["detail"].split():
                pid, vals = tok.split(":", 1)
                kv = dict(x.split("=") for x in vals.split(","))
                pair_score.setdefault(pid, []).append(max(float(kv["B1"]), float(kv["B2"])))
        cands = [p for p in pairs if p["region"] == region_eff and p["pair_id"] in pair_score]
        if not cands:
            sys.exit("プライマーが読みに無く、t2 の表から対を決められない")
        bp = max(cands, key=lambda p: statistics.mean(pair_score[p["pair_id"]]))
        best = bp["pair_id"]
        log(f"プライマーが読みに無い：3' の読み抜けを除く対は t2 の表から {best}")
        F, R = bp["fwd"], bp["rev"]

        def one(r):
            o1 = trimmed / f"{r}_1.fastq.gz"
            o2 = trimmed / f"{r}_2.fastq.gz"
            cmd = [PY, "-m", "cutadapt", "-j", "2", "-e", "0.15", "-m", "50", "--report=minimal", "-a", rc(R)]
            if paired:
                cmd += ["-A", rc(F), "--pair-filter=any", "-o", str(o1), "-p", str(o2), str(FQ(r, 1)), str(FQ(r, 2))]
            else:
                cmd += ["-o", str(o1), str(FQ(r, 1))]
            rr = subprocess.run(cmd, capture_output=True, text=True, check=True)
            ln = rr.stdout.strip().split("\n")
            return r, dict(zip(ln[0].split("\t"), ln[1].split("\t")))

        with ThreadPoolExecutor(max(1, a.threads // 2)) as ex:
            for r, d in ex.map(one, runs):
                stats[r] = d
        in1 = [str(trimmed / f"{r}_1.fastq.gz") for r in runs]
        in2 = [str(trimmed / f"{r}_2.fastq.gz") for r in runs] if paired else []
        with open(out / "cutadapt.tsv", "w") as f:
            keys = list(next(iter(stats.values())).keys())
            f.write("run\t" + "\t".join(keys) + "\n")
            for r in runs:
                f.write(r + "\t" + "\t".join(stats[r][k] for k in keys) + "\n")
    else:
        F, R = bp["fwd"], bp["rev"]
        # v1.20（S03 の 16S の直し 2 回目）：--use-split の時は run ごとにプライマーの有無を数え、読みの頭にプライマーが
        # 無い run（同じ研究の中の、混在でない run＝EMP の型）は 3' の読み抜けだけを除く（見つからない読みも残す）。
        # 研究まとめての trim で、プライマーの無い 20 run の読みが全部捨てられた（18:13・cutadapt.tsv の out_reads 0）
        run_absent = set()
        if a.use_split:
            for r in runs:
                h1 = work / f"{r}_mode_1.fq"
                head_fastq(FQ(r, 1), h1, 5000)
                rr1 = cut_rate(h1, F, work)
                rr2 = 1.0
                if paired:
                    h2 = work / f"{r}_mode_2.fq"
                    head_fastq(FQ(r, 2), h2, 5000)
                    rr2 = cut_rate(h2, R, work)
                if min(rr1, rr2) < 0.5:
                    run_absent.add(r)
            log(f"run ごとのプライマー：読みの頭に無い run {len(run_absent)}／{len(runs)}（3' だけ除く）")

        def one(r):
            o1 = trimmed / f"{r}_1.fastq.gz"
            o2 = trimmed / f"{r}_2.fastq.gz"
            if r in run_absent:
                cmd = [PY, "-m", "cutadapt", "-j", "2", "-e", "0.15", "-m", "50", "--report=minimal", "-a", rc(R)]
                if paired:
                    cmd += ["-A", rc(F), "--pair-filter=any", "-o", str(o1), "-p", str(o2), str(FQ(r, 1)), str(FQ(r, 2))]
                else:
                    cmd += ["-o", str(o1), str(FQ(r, 1))]
                rr = subprocess.run(cmd, capture_output=True, text=True, check=True)
                ln = rr.stdout.strip().split("\n")
                return r, dict(zip(ln[0].split("\t"), ln[1].split("\t")))
            cmd = [PY, "-m", "cutadapt", "-j", "2", "-e", "0.15", "--discard-untrimmed", "-m", "50", "--report=minimal"]
            if paired:
                cmd += ["-a", f"{F};required...{rc(R)};optional", "-A", f"{R};required...{rc(F)};optional",
                        "--pair-filter=any", "-o", str(o1), "-p", str(o2),
                        str(FQ(r, 1)), str(FQ(r, 2))]
            else:
                cmd += ["-a", f"{F};required...{rc(R)};optional", "-o", str(o1), str(FQ(r, 1))]
            rr = subprocess.run(cmd, capture_output=True, text=True, check=True)
            ln = rr.stdout.strip().split("\n")
            return r, dict(zip(ln[0].split("\t"), ln[1].split("\t")))

        with ThreadPoolExecutor(max(1, a.threads // 2)) as ex:
            for r, d in ex.map(one, runs):
                stats[r] = d
        in1 = [str(trimmed / f"{r}_1.fastq.gz") for r in runs]
        in2 = [str(trimmed / f"{r}_2.fastq.gz") for r in runs] if paired else []
        with open(out / "cutadapt.tsv", "w") as f:
            keys = list(next(iter(stats.values())).keys())
            f.write("run\t" + "\t".join(keys) + "\n")
            for r in runs:
                f.write(r + "\t" + "\t".join(stats[r][k] for k in keys) + "\n")
    times["cutadapt_s"] = round(time.time() - t, 1)

    # 4) 切る長さ
    trunc_stat = json.loads(Path(a.settings).read_text()).get("trunc_stat", "median") if a.settings else "median"  # v1.11
    pf = qual_profile(in1[:10], stat=trunc_stat)
    trunc_q = json.loads(Path(a.settings).read_text()).get("trunc_q", 25) if a.settings else 25  # v1.9：C3 は 30
    tf = trunc_at(pf, q=trunc_q)
    tr = 0
    if paired:
        pr = qual_profile(in2[:10], stat=trunc_stat)
        tr = trunc_at(pr, q=trunc_q)
    amax = int(bp["amplicon_max"])
    if marker == "16S":
        if mode == "absent":
            amax_eff = amax
        else:
            amax_eff = amax  # 増幅の長さ（プライマーを除いた長さ）の上限
        if paired:
            need = amax_eff + 20
            while tf + tr < need and (tf < len(pf) or tr < len(pr)):
                if tf < len(pf):
                    tf += 1
                if tf + tr < need and tr < len(pr):
                    tr += 1
            if tf + tr < need:
                log(f"注意：読みが短く重なりが足りない（{tf}+{tr} < {need}）")
        len_min, len_max = int(bp["amplicon_min"]), int(bp["amplicon_max"])
    else:
        tf, tr = 0, 0  # ITS は切らない
        len_min, len_max = 0, 0
    log(f"切る長さ：F {tf}・R {tr}（質の中央値 {trunc_q} の所・L90 まで・16S は重なりを確保）")

    # 5) DADA2
    refs = [dict(x) for x in REFS[marker]]
    if a.refs == "main+compare":
        for x in REFS_COMPARE[marker]:
            x = dict(x)
            if x["trainset"] == "EUK":
                cands = sorted((ROOT / "ref/check_unite_10.2_euk/extracted").rglob("sh_general_release_dynamic_all_*.fasta"))
                cands = [c for c in cands if "_dev" not in c.name]
                if not cands:
                    continue
                x["trainset"] = str(cands[0])
            refs.append(x)
    params = {
        "seed": 100, "out_dir": str(out), "threads": a.threads, "runs": runs, "in_r1": in1, "in_r2": in2,
        "paired": paired, "trunc_f": tf, "trunc_r": tr, "max_ee": 2, "min_len": 50,
        "min_reads_after_filter": 100, "learn_nbases": 100000000, "pool": a.pool, "min_overlap": 12,
        "len_min": len_min, "len_max": len_max, "min_boot": 50,
        "binned_q": any(re.search(r"NovaSeq|HiSeq [34]000|HiSeq X|NextSeq|MiniSeq", x or "") for x in instruments),
        "refs": {"label": [x["label"] for x in refs], "trainset": [x["trainset"] for x in refs]},
    }
    if a.settings:  # S2 で固定した設定で上書き（上書きした鍵を残す）
        fixed = json.loads(Path(a.settings).read_text())
        params.update(fixed)
        params["settings_file"] = str(a.settings)
        params["settings_overrode"] = sorted(fixed)
    pj = out / "params.json"
    pj.write_text(json.dumps(params, ensure_ascii=False, indent=1))
    rc_, sec, rss = timed([RSCRIPT, str(Path(__file__).parent / "P11_dada2.R"), str(pj)], out / "dada2.log")
    times["dada2_s"] = sec
    log(f"DADA2：終了コード {rc_}・{sec} 秒・最大の常駐 {rss/1e9 if rss else float('nan'):.2f} GB")
    if rc_ != 0:
        sys.exit("DADA2 が失敗（dada2.log を見る）")

    # 名前付けと属の表は --stage taxonomy（R の S1 の印の後）で別に流す
    times["total_s"] = round(time.time() - T0, 1)

    summary = {"bioproject": a.bioproject, "region": a.region, "region_used": region_eff, "runs": len(runs), "paired": paired,
               "instruments": sorted(instruments), "primer_pair": best, "primer_rate": round(rate, 3),
               "primer_mode": mode, "reverse_in_r1": round(mixed_best, 3), "trunc_f": tf, "trunc_r": tr,
               "dada2_max_rss_gb": round(rss / 1e9, 2) if rss else None, "threads": a.threads,
               "times": times, "refs": [x["label"] for x in refs], "rates_all": {k: round(v, 3) for k, v in mean_rate.items()}}
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1))
    # work/（頭の切れ端）も消さない（ファイルは消さない決まり・小さい）
    log("おわり " + json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
