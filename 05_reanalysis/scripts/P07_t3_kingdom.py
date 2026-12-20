#!/usr/bin/env python3
"""S3 の技術の点検 (t3)＝16S の読みの大半が細菌に、ITS の読みの大半が菌類に名前が付くか（各 9 割以上）。
名前付け（P10 --stage taxonomy・R の S1 の印の後）の後に流す。属は見ない＝界の割合だけを出す。

数え方（手順書 §4-3 で固定）：
  分母＝キメラを除いた後の全部の読み（研究×領域でまとめる）。
  16S：分子＝界が Bacteria の読み（葉緑体・ミトコンドリアも界は Bacteria に付くので、別の欄に内数で出す）。
  ITS：分子＝界が Fungi の読み。
  合格＝まとめた割合 ≥ 0.90。run ごとの割合も表に出す（0.90 未満の run の数を書く・止めには使わない）。
出力：out/<bioproject>/<region>/t3_kingdom_<ref>.tsv と画面の 1 行
使い方：python3 -I P07_t3_kingdom.py <out_dir> <16S|ITS> <ref の名（例 silva138.2）>
"""
import csv
import sys
from pathlib import Path

out, marker, ref = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
target = "Bacteria" if marker == "16S" else "Fungi"
with open(out / "asv.tsv") as f:
    rd = csv.reader(f, delimiter="\t")
    head = next(rd)
    runs = head[3:]
    counts = {row[0]: list(map(int, row[3:])) for row in rd}
with open(out / f"taxonomy_{ref}.tsv") as f:
    tax = {r["asv"]: r for r in csv.DictReader(f, delimiter="\t")}
tot = [0] * len(runs)
hit = [0] * len(runs)
org = [0] * len(runs)
for asv, c in counts.items():
    t = tax[asv]
    for i, n in enumerate(c):
        tot[i] += n
        if t.get("Kingdom") == target:
            hit[i] += n
            if marker == "16S" and (t.get("Order") == "Chloroplast" or t.get("Family") == "Mitochondria"):
                org[i] += n
low = 0
with open(out / f"t3_kingdom_{ref}.tsv", "w") as w:
    w.write(f"run\treads\t{target}\tshare\torganelle_in_{target}\n")
    for i, r in enumerate(runs):
        s = hit[i] / tot[i] if tot[i] else 0.0
        low += s < 0.9
        w.write(f"{r}\t{tot[i]}\t{hit[i]}\t{s:.4f}\t{org[i]}\n")
share = sum(hit) / max(1, sum(tot))
print(f"t3 {out.parent.name} {out.name} {ref}: {target} の割合 {share:.3f}（0.90 未満の run {low}/{len(runs)}）"
      + (f"・うち葉緑体とミトコンドリア {sum(org) / max(1, sum(tot)):.3f}" if marker == "16S" else "")
      + f" → {'合格' if share >= 0.9 else '止める'}")
