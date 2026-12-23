#!/usr/bin/env python3
"""UNITE 10.2（Fungi・dynamic）の見出しを属で切った DADA2 用のファイルを作る（v1.3 の変更・12_手順の変更_v1.3.md＝internal record, not included）。

なぜ：DADA2 の assignTaxonomy は「見出しの分類の文字の並び」ごとに k-mer の表を作る。UNITE は種まで書かれて
36,084 通りあり（SILVA 138.2 の toGenus は 5,129 通り）、例の配列 2 本の分類で R が 12 GB を使い 20 分で終わらなかった
（logs/P04_tool_selftest.log・止めた）。属で切ると 6,461 通りになり、16S の SILVA の toGenus と同じ形になる。
配列も分類の名も元のファイルのまま（種の段を落とすだけ）。属でそろえる手順なので、種の段は使わない。
入力：ref/unite_10.2_fungi/extracted/sh_general_release_dynamic_20.11.2026.fasta（sha256 91dae6cc…a8c1・登録済み）
出力：ref/unite_10.2_fungi/unite_10.2_dynamic_toGenus.fa（見出し＝k__…;p__…;c__…;o__…;f__…;g__…;）
この後、比べ用の UNITE 8.3 も同じく切る。8.3 を取る P02b は公開に無いので、公開の物だけで流すと、10.2 の出力を書いた後に止まる。
"""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
src = ROOT / "ref/unite_10.2_fungi/extracted/sh_general_release_dynamic_20.11.2026.fasta"
dst = ROOT / "ref/unite_10.2_fungi/unite_10.2_dynamic_toGenus.fa"
want = "91dae6cc27ff43efc98715e8e343e1830621395a64d96b2e767b9d6a9ab8a2c1"
if hashlib.sha256(src.read_bytes()).hexdigest() != want:
    raise SystemExit("元の UNITE のファイルの sha256 が登録と違う")
n, groups = 0, set()
with open(src) as f, open(dst, "w") as w:
    for ln in f:
        if ln.startswith(">"):
            tax = ln.strip().split("|")[-1].split(";")
            if len(tax) < 6:
                raise SystemExit("見出しの段が 6 に足りない：" + ln)
            g = ";".join(tax[:6]) + ";"
            groups.add(g)
            w.write(">" + g + "\n")
            n += 1
        else:
            w.write(ln.strip().upper() + "\n")
sha = hashlib.sha256(dst.read_bytes()).hexdigest()
print(f"{dst.relative_to(ROOT)}：{n} 本・分類の並び {len(groups)} 通り・sha256 {sha}")

# 論文に近い比べ用の UNITE 8.3（P02b が DADA2 の形に直した物・種まで）も同じく属で切る（比べを同じ扱いにする）
src2 = ROOT / "ref/compare_unite_8.3_qiime_fungi/unite_8.3_dynamic_dada2.fa"
dst2 = ROOT / "ref/compare_unite_8.3_qiime_fungi/unite_8.3_dynamic_toGenus.fa"
n, groups = 0, set()
with open(src2) as f, open(dst2, "w") as w:
    for ln in f:
        if ln.startswith(">"):
            g = ";".join(ln[1:].strip().split(";")[:6]) + ";"
            groups.add(g)
            w.write(">" + g + "\n")
            n += 1
        else:
            w.write(ln)
print(f"{dst2.relative_to(ROOT)}：{n} 本・分類の並び {len(groups)} 通り・sha256 {hashlib.sha256(dst2.read_bytes()).hexdigest()}")
