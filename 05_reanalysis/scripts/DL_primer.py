"""プライマーの当て方（DL_03・DL_04 が共に使う）。
リードの先頭 (len(primer)+WIN) 塩基の中で、プライマーの 3' 側か 5' 側の 16 塩基（短い物は全長）を IUPAC の正規表現で完全一致で探す（リードの N は何にでも合う）。当たらない時はプライマーの直後の保存配列（post_motifs）を当てる。
"""
import csv, gzip, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
         "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGTN]"}
WIN = 25
CORE = 16


def load_primers():
    ps = list(csv.DictReader(open(HERE / "primers_v1.tsv", encoding="utf-8"), delimiter="\t"))
    def pat(core):
        # リードの N はどの塩基にも合うとする
        return "".join("[" + IUPAC[c].strip("[]") + "N]" for c in core)

    for p in ps:
        s = p["seq"]
        if len(s) > CORE:
            # 3' 側の 16 塩基か 5' 側の 16 塩基のどちらかが完全に合えば当たり（3' 末の違う変種・5' の切れた物の両方を拾う）
            p["re"] = re.compile(pat(s[-CORE:]) + "|" + pat(s[:CORE]))
        else:
            p["re"] = re.compile(pat(s))
        p["span"] = len(s) + WIN
    return ps


PRIMERS = load_primers()


def load_post():
    ps = list(csv.DictReader(open(HERE / "post_motifs_v1.tsv", encoding="utf-8"), delimiter="\t"))
    for p in ps:
        p["re"] = re.compile(p["regex"])
        p["seq"] = p["regex"]
    return ps


POST = load_post()


def hit(seq):
    """先頭で当たったプライマーの名前（無ければ None）。最も先頭に近い物を返す。
    プライマーが当たらない時は、プライマーの直後の保存配列（post_motifs・プライマー除去済みの run 用）を当てる。"""
    best = None
    for p in PRIMERS:
        m = p["re"].search(seq, 0, p["span"])
        if m and (best is None or m.start() < best[1]):
            best = (p["name"], m.start())
    if best:
        return best[0]
    for p in POST:
        if p["re"].match(seq):
            return p["name"]
    return None


BY = {p["name"]: p for p in PRIMERS + POST}


def region_of(f, r):
    """F と R のプライマーの名前から領域の名前を作る。"""
    pf, pr = BY.get(f), BY.get(r)
    if pf and pr and pf["marker"] == pr["marker"]:
        mk = pf["marker"]
        if mk == "16S":
            a, b = pf["pos"], pr["pos"]
            return "16S-" + (a if a == b else a + b)
        if mk == "ITS":
            if pf["pos"] == pr["pos"]:
                return pf["pos"]
            return "ITS1-5.8S-ITS2"
        return mk + "-" + (pf["pos"] if pf["pos"] == pr["pos"] else pf["pos"] + pr["pos"])
    one = pf or pr
    if one and not (pf and pr):
        return one["marker"] + "-" + one["pos"] + "側のみ"
    if pf and pr:
        return "混在?:" + pf["marker"] + "+" + pr["marker"]
    return "不明"


def read_fastq(path, n=None):
    """(header, seq, plus, qual) を返す。"""
    with gzip.open(path, "rt", errors="replace") as f:
        i = 0
        while n is None or i < n:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip("\n"); f.readline(); q = f.readline().rstrip("\n")
            yield h.rstrip("\n"), s, q
            i += 1


def sample_fastq(path, n, total):
    """ファイル全体から間をあけて約 n 本を抜く（16S と ITS が前後に並ぶファイルでも偏らない様に）。total＝リードの数の目安。"""
    stride = max(1, int(total) // n) if total else 1
    with gzip.open(path, "rt", errors="replace") as f:
        i = 0
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline(); f.readline(); q = f.readline()
            if i % stride == 0:
                yield h.rstrip("\n"), s.rstrip("\n"), q.rstrip("\n")
            i += 1
