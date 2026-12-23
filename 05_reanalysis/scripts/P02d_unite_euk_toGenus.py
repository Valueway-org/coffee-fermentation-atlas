#!/usr/bin/env python3
"""t3（ITS）の界の見分け用に、UNITE 10.2 の全真核生物の版（dynamic）を属で切った DADA2 用のファイルを作る（v1.10）。
P02c と同じ形（種の段を落とすだけ・配列と属までの名はそのまま）。種まで使うと R が 12 GB 以上を使う（v1.3 #1）。
入力：ref/check_unite_10.2_euk/extracted/sh_general_release_dynamic_all_20.11.2026.fasta（取る台本は公開に無い。UNITE から手で取る）
出力：ref/check_unite_10.2_euk/unite_10.2_euk_dynamic_toGenus.fa
"""
import hashlib
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
src = ROOT / "ref/check_unite_10.2_euk/extracted/sh_general_release_dynamic_all_20.11.2026.fasta"
dst = ROOT / "ref/check_unite_10.2_euk/unite_10.2_euk_dynamic_toGenus.fa"
n, groups, kingdoms = 0, set(), Counter()
with open(src) as f, open(dst, "w") as w:
    for ln in f:
        if ln.startswith(">"):
            tax = ln.strip().split("|")[-1].split(";")
            g = ";".join(tax[:6]) + ";"
            groups.add(g)
            kingdoms[tax[0]] += 1
            w.write(">" + g + "\n")
            n += 1
        else:
            w.write(ln.strip().upper() + "\n")
print(f"元の sha256 {hashlib.sha256(src.read_bytes()).hexdigest()}")
print(f"{dst.relative_to(ROOT)}：{n} 本・分類の並び {len(groups)} 通り・sha256 {hashlib.sha256(dst.read_bytes()).hexdigest()}")
print("界ごとの本数：", dict(kingdoms.most_common()))
