#!/usr/bin/env python3
"""ITS の (t3) の直し（v1.10・作成者の決め・記録は内部・公開に含まない）。P07 は菌だけの UNITE で界が必ず Fungi になり、点検にならない。
ここでは UNITE 10.2 の全真核生物の版（属で切った物・taxonomy_unite10.2euk.tsv）の界だけを使う。属は見ない。
  分母＝キメラを除いた後の全部の読み（研究×領域でまとめる）。
  t3＝界が Fungi の読みの割合。合格 ≥ 0.90。
  あわせて、界が Viridiplantae（植物＝コーヒーの木を含む）・ほかの界・界が付かない読みの割合を出す。
  run ごとに「植物の読みを除いた後の深さ」（全部−植物）を出す（9 割を切る研究は、この深さで S4 の深さ 1,000 未満の規則に当てる）。
出力：<out_dir>/t3_kingdom_euk.tsv と画面の 1 行
使い方：python3 -I P07b_t3_kingdom_euk.py <out_dir>
"""
import csv
import sys
from collections import Counter
from pathlib import Path

out = Path(sys.argv[1])
with open(out / "asv.tsv") as f:
    rd = csv.reader(f, delimiter="\t")
    runs = next(rd)[3:]
    counts = {row[0]: list(map(int, row[3:])) for row in rd}
with open(out / "taxonomy_unite10.2euk.tsv") as f:
    king = {r["asv"]: (r.get("Kingdom") or "NA") for r in csv.DictReader(f, delimiter="\t")}
per = [Counter() for _ in runs]
for asv, c in counts.items():
    k = king[asv]
    for i, n in enumerate(c):
        per[i][k] += n
tot = Counter()
for c in per:
    tot.update(c)
allr = sum(tot.values())
low = 0
with open(out / "t3_kingdom_euk.tsv", "w") as w:
    w.write("run\treads\tFungi\tViridiplantae\tother\tNA\tshare_fungi\tdepth_without_plant\n")
    for r, c in zip(runs, per):
        n = sum(c.values())
        fu, pl, na = c["Fungi"], c["Viridiplantae"], c["NA"]
        s = fu / n if n else 0.0
        low += s < 0.9
        w.write(f"{r}\t{n}\t{fu}\t{pl}\t{n - fu - pl - na}\t{na}\t{s:.4f}\t{n - pl}\n")
share = tot["Fungi"] / max(1, allr)
others = {k: round(v / allr, 4) for k, v in tot.most_common() if k not in ("Fungi",)}
print(f"t3（全真核）{out.parent.name} {out.name}: Fungi の割合 {share:.3f}・植物 {tot['Viridiplantae'] / max(1, allr):.3f}・"
      f"ほか {others}（0.90 未満の run {low}/{len(runs)}） → {'合格' if share >= 0.9 else '9 割を切る（植物を除いた深さで S4 の規則へ）'}")
