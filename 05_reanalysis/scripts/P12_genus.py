#!/usr/bin/env python3
"""ASV の表と分類から、属の表（長い形）を作る。研究をまたいで合わせる単位は属。

除く物：
  16S＝界が Bacteria／Archaea でない物（未分類を含む）、目が Chloroplast、科が Mitochondria（コーヒーの木の葉緑体・ミトコンドリア）
  ITS＝界が Fungi でない物（未分類を含む。真核の版では植物＝Viridiplantae 等が分かれる）
属が付かない ASV は「未分類:<分かっている一番下の階級の名>」にまとめる。
出力：genus_<ref>.tsv（run・genus・count・rel）、filter_<ref>.tsv（run ごとに除いた数）
使い方：python3 -I P12_genus.py <out_dir> <16S|ITS>
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

out = Path(sys.argv[1])
marker = sys.argv[2]
RANKS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus"]

with open(out / "asv.tsv") as f:
    rd = csv.reader(f, delimiter="\t")
    head = next(rd)
    runs = head[3:]
    counts = {row[0]: list(map(int, row[3:])) for row in rd}

for tf in sorted(out.glob("taxonomy_*.tsv")):
    lab = tf.stem.split("_", 1)[1]
    with open(tf) as f:
        tax = {r["asv"]: r for r in csv.DictReader(f, delimiter="\t")}
    g = defaultdict(lambda: [0] * len(runs))
    removed = {k: [0] * len(runs) for k in ("non_target", "organelle")}
    for asv, c in counts.items():
        t = tax[asv]
        k = t.get("Kingdom", "NA")
        why = None
        if marker == "16S":
            if k not in ("Bacteria", "Archaea"):
                why = "non_target"
            elif t.get("Order") == "Chloroplast" or t.get("Family") == "Mitochondria":
                why = "organelle"
        else:
            if k != "Fungi":
                why = "non_target"
        if why:
            removed[why] = [a + b for a, b in zip(removed[why], c)]
            continue
        gen = t.get("Genus", "NA")
        if gen in ("NA", "", None):
            low = next((t[r] for r in reversed(RANKS[:-1]) if t.get(r) not in ("NA", "", None)), k)
            gen = "未分類:" + low
        g[gen] = [a + b for a, b in zip(g[gen], c)]
    kept = [sum(col) for col in zip(*g.values())] if g else [0] * len(runs)
    with open(out / f"genus_{lab}.tsv", "w") as w:
        w.write("run\tgenus\tcount\trel\n")
        for i, r in enumerate(runs):
            for gen, c in sorted(g.items(), key=lambda x: -x[1][i]):
                if c[i] > 0:
                    w.write(f"{r}\t{gen}\t{c[i]}\t{c[i] / kept[i]:.6f}\n")
    with open(out / f"filter_{lab}.tsv", "w") as w:
        w.write("run\tnonchim\tkept\tremoved_non_target\tremoved_organelle\n")
        for i, r in enumerate(runs):
            tot = kept[i] + removed["non_target"][i] + removed["organelle"][i]
            w.write(f"{r}\t{tot}\t{kept[i]}\t{removed['non_target'][i]}\t{removed['organelle'][i]}\n")
    print(lab, "属の数", len(g), "残した読み", sum(kept), "除いた", {k: sum(v) for k, v in removed.items()})
