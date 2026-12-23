#!/usr/bin/env python3
"""S3 の (t2) の直し 1 回目（v1.3・12_手順の変更_v1.3.md §t2＝internal record, not included）。名前付けはしない。読みの並びだけを見る。

P06（登録の版）が PRJEB67468 で「止める」になった原因（原記録＝読みそのもの）：
  ① run ごとに R1 と R2 が入れ替わっている（ERR12120157 は _1 が 515F の側の TACG…、ERR12120158 は _1 が 806R の側の CCTGTTTGC…）。
     P06 の (B) は R1 側だけを見たので、入れ替わった run は 0 になった。
  ② EMP の ITS は独自の読みの引き金で、読みがプライマーのすぐ内側でなく約 20 塩基先（GTAGGTGAACCTGCGG…）から始まる。
     P06 の「プライマーのすぐ内側の頭 12 塩基」とは合わない。
直し：
  - 署名＝参照の配列（16S＝SILVA 138.2・ITS＝UNITE 10.2 の dev 版。P06 と同じ抜き方の同じ 20,000 本）に各対を当てて切り出した
    増幅の部分の「正の側の頭 60 塩基の中の全部の 12 塩基」（F 集合）と「逆の側（逆相補）の頭 60 塩基の中の全部の 12 塩基」（R 集合）。
    読みの引き金がプライマーから少しずれても合う。
  - 各 run の _1 と _2 の両方で、頭 12 塩基が F 集合に入る割合を数える。高い方のファイルを「正の側」とし、run の向きを
    「そのまま」（_1 が正）／「入れ替わり」（_2 が正）とする。両方とも 0.2 以上なら「混ざる」。
  - 領域は、(A) プライマーの道と (B) 正の側の F 集合の道の割合が一番高い対の領域にする（V4 と V3V4 は逆の 806R が同じで
    R 集合では分けられない）。一番高い割合が 0.5 未満なら判定不能。
  - (A) プライマーの道は _1 と _2 を入れ替えても数える。v1.14 から、読みの頭にプライマーの 3' 側 16 塩基がある割合で数える
    （P06 は cutadapt で数えた）。
判定：読みの領域＝目録の region_std → 一致。違う・判定不能 → 止める。向きは結果に書き、P10 が入れ替わりの run の _1/_2 を入れ替える。
出力：out/<bioproject>/t2v2_region_<region>.tsv（--pairs の時は t2v3_、--split の時は t2v2s_）、署名 ref/signatures_v2/
使い方：python3 -I P06b_t2_region_v2.py <bioproject> <region_std> [--pairs <対の名,…> | --split] | --signatures-only <16S|ITS>
  --pairs＝挙げた対だけを当てる。--split＝DL_04 が分けた split_fastq を読む。
"""
import csv
import gzip
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PY = str(ROOT / "env" / "amplicon2" / "bin" / "python")
CATALOG = ROOT.parent / "03_catalog" / "public_data_catalog_v1.tsv"
K, WIN = 12, 60
IUPAC = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
         "B": "V", "V": "B", "D": "H", "H": "D", "N": "N"}


def rc(s):
    return "".join(IUPAC.get(c, "N") for c in reversed(s.upper()))


def pairs_for(marker):
    with open(Path(__file__).parent / "primers.tsv") as f:
        return [p for p in csv.DictReader(f, delimiter="\t") if p["region"].startswith(marker)]


def signatures(p, marker):
    d = ROOT / "ref" / "signatures_v2"
    d.mkdir(parents=True, exist_ok=True)
    fF, fR = d / f"{p['pair_id']}_F{WIN}.txt", d / f"{p['pair_id']}_R{WIN}.txt"
    if not fF.exists():
        sample = ROOT / "ref" / "signatures" / f"_sample_{marker}.fa"  # P06 が作った同じ 20,000 本（登録済み）
        amp = d / f"_amp_{p['pair_id']}.fa"
        subprocess.run([PY, "-m", "cutadapt", "-g", f"{p['fwd']}...{rc(p['rev'])}", "-e", "0.15",
                        "--discard-untrimmed", "-o", str(amp), str(sample)], capture_output=True, check=True)
        F, R = set(), set()
        with open(amp) as f:
            for ln in f:
                s = ln.strip()
                if ln.startswith(">") or len(s) < 2 * K:
                    continue
                a, b = s[:WIN], rc(s)[:WIN]
                F.update(a[i:i + K] for i in range(len(a) - K + 1))
                R.update(b[i:i + K] for i in range(len(b) - K + 1))
        fF.write_text("\n".join(sorted(F)))
        fR.write_text("\n".join(sorted(R)))
    return set(fF.read_text().split()), set(fR.read_text().split())


def heads(fq, n=5000):
    out = []
    if not fq.exists():
        return out
    with gzip.open(fq, "rt") as f:
        for i, ln in enumerate(f):
            if i >= 4 * n:
                break
            if i % 4 == 1:
                out.append(ln.strip())
    return out


RE_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
            "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGTN]"}


def primer_rate(seqs, primer, work, tag):
    """v1.14：プライマーが読みの頭（プライマーの長さ＋10 塩基の中）にある読みの割合。プライマーの 3' 側 16 塩基を
    IUPAC で完全一致で探す（役 DL の DL_primer.py と同じ形）。読みの途中の部位（例：V3V4 の読みの中の 515F）は数えない"""
    if not seqs:
        return 0.0
    import re
    core = primer[-16:]
    # v1.17：読みの N（読めなかった塩基）はどの塩基にも合うとみなす
    pat = re.compile("".join("[" + RE_IUPAC[c].strip("[]") + "N]" for c in core))
    span = len(primer) + 10
    return sum(1 for s in seqs if pat.search(s[:span])) / len(seqs)


def frac(seqs, S):
    return sum(s[:K] in S for s in seqs) / len(seqs) if seqs else 0.0


def main():
    if sys.argv[1] == "--signatures-only":
        for p in pairs_for(sys.argv[2]):
            F, R = signatures(p, sys.argv[2])
            print(f"署名 v2 {p['pair_id']}：F {len(F)}・R {len(R)}")
        return
    bp, region = sys.argv[1], sys.argv[2]
    marker = "16S" if region.startswith("16S") else "ITS"
    pairs = pairs_for(marker)
    # 直し 3 回目（作成者が認めた例外 1 回・12_手順の変更_v1.5.md＝internal record, not included）：--pairs で、論文の本文が書くプライマーの対だけを使う。
    # 出力は t2v3_region_<region>.tsv（v2 の表は残す）
    tag = "t2v2"
    if len(sys.argv) > 4 and sys.argv[3] == "--pairs":
        keep = set(sys.argv[4].split(","))
        pairs = [p for p in pairs if p["pair_id"] in keep]
        if not pairs:
            raise SystemExit("--pairs の対が primers.tsv に無い")
        tag = "t2v3"
    sig = {p["pair_id"]: signatures(p, marker) for p in pairs}
    with open(CATALOG) as f:
        runs = sorted(r["run_accession"] for r in csv.DictReader(f, delimiter="\t")
                      if r["bioproject"] == bp and (r["region_std"] == region or ("--split" in sys.argv and r["region_std"].startswith("混在:")
                      and region in r["region_std"].split(":", 1)[1].split("+"))))  # v1.19：--split は目録で混在と直された run も
    raw = ROOT / "raw_fastq" / bp
    use_split = "--split" in sys.argv  # v1.16b：役 DL が分けた split_fastq/<BP>/<run>_<界>_1/_2 に当てる（表は t2v2s_）
    if use_split:
        tag = "t2v2s"
    work = ROOT / "out" / bp / "t2v2_work"
    work.mkdir(parents=True, exist_ok=True)
    rows, nbad = [], 0
    for r in runs:
        f1 = (ROOT / "split_fastq" / bp / f"{r}_{marker}_1.fastq.gz") if use_split else raw / f"{r}_1.fastq.gz"
        if not f1.exists():
            f1 = raw / f"{r}.fastq.gz"
        f2 = (ROOT / "split_fastq" / bp / f"{r}_{marker}_2.fastq.gz") if use_split else raw / f"{r}_2.fastq.gz"
        h1, h2 = heads(f1), heads(f2)
        best = ("判定不能", 0.0, "-", "-")
        best_pair = None
        detail, bvals = [], {}
        for p in pairs:
            F, R = sig[p["pair_id"]]
            b1, b2 = frac(h1, F), frac(h2, F)
            a_keep = min(primer_rate(h1, p["fwd"], work, r + "_1f"), primer_rate(h2, p["rev"], work, r + "_2r")) if h2 else primer_rate(h1, p["fwd"], work, r + "_1f")
            a_swap = min(primer_rate(h2, p["fwd"], work, r + "_2f"), primer_rate(h1, p["rev"], work, r + "_1r")) if h2 else 0.0
            detail.append(f"{p['pair_id']}:B1={b1:.2f},B2={b2:.2f},Akeep={a_keep:.2f},Aswap={a_swap:.2f}")
            bvals[p["pair_id"]] = (b1, b2)
            for way, val, ori in (("A", a_keep, "そのまま"), ("A", a_swap, "入れ替わり"), ("B", b1, "そのまま"), ("B", b2, "入れ替わり")):
                if val > best[1]:
                    best = (p["region"], val, way, ori)
                    best_pair = p["pair_id"]
        reg, val, way, ori = best
        if val < 0.5:
            reg, ori = "判定不能", "-"
        # 直し 2 回目：向きの「混ざる」は一番合った対だけで見る（ITS5/ITS2 の署名は広く、_1 と _2 の両方に当たった）
        b1, b2 = bvals.get(best_pair, (0.0, 0.0))
        mixed = b1 >= 0.2 and b2 >= 0.2
        if mixed:
            ori = "混ざる"
        verdict = "一致" if reg == region and not mixed else "止める"
        nbad += verdict != "一致"
        rows.append([r, region, way, reg, f"{val:.3f}", ori, verdict, " ".join(detail)])
    out = ROOT / "out" / bp / f"{tag}_region_{region}.tsv"
    with open(out, "w") as w:
        w.write("run\tcatalog_region\tway\tread_region\tbest_rate\torientation\tverdict\tdetail\n")
        for row in rows:
            w.write("\t".join(row) + "\n")
    n_swap = sum(1 for x in rows if x[5] == "入れ替わり")
    print(f"{tag} {bp} {region}（対 {','.join(p['pair_id'] for p in pairs)}）: {len(rows)} run・止める {nbad}・入れ替わり {n_swap} → {'合格' if nbad == 0 else '止める'}")


if __name__ == "__main__":
    main()
