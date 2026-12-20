#!/usr/bin/env python3
"""From ASV tables and taxonomy tables to the per-sample read counts that R01_recount_v1.py starts from.

For each study x marker in results/s4_study_dirs_v1.tsv, reads <out>/<dir>/asv.tsv (P11_dada2.R) and
<out>/<dir>/taxonomy_<ref>.tsv (P13_assign.R), classes every ASV as numerator / denominator / excluded for each ratio,
and compares the counts with results/s4_sample_counts_v1.tsv (depth, num, den, excluded). Exit code 1 on mismatch, and
also when a table is missing or not every expected count was checked (OK is printed only when all 2,114 match).
Scope: the primary-analysis read counts (s4_*). The within-study run counts (s5_run_counts_v1.tsv) of Q3-3 and Q3-4
come from studies outside the primary analysis and are not checked here.
Runs only after steps C1-C7 of REPRODUCE.md have produced the ASV and taxonomy tables (not included in the release).

Ratios (16S: SILVA 138.2 main, GTDB r220 secondary; ITS: UNITE 10.2):
  B1 = Lactobacillales / Enterobacterales families (SILVA: Enterobacteriaceae, Erwiniaceae, Yersiniaceae,
       Pectobacteriaceae, Hafniaceae, Morganellaceae, Budviciaceae, Thorselliaceae; GTDB: Enterobacteriaceae);
       Enterobacterales reads without a family (or in another family) are excluded and recorded
  B2 = Acetobacteraceae / Lactobacillales        B3 = Leuconostoc + Weissella + Fructobacillus / other Lactobacillaceae
  F1 = Saccharomycetes + Pichiomycetes / other fungi
  F2 = Saccharomyces + Pichia + Kazachstania + Torulaspora / Hanseniaspora
A rank counts as named only if it is not NA, not *_Incertae_sedis, and its bootstrap is >= 50.
Depth = reads kept after removing non-target kingdoms (16S: not Bacteria/Archaea, Chloroplast, Mitochondria; ITS: not Fungi).
Usage: python3 -I 05_reanalysis/scripts/R00_ratio_counts_v1.py [--out 05_reanalysis/out]
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
MIN_BOOT = 50
SILVA_ENTERO = {"Enterobacteriaceae", "Erwiniaceae", "Yersiniaceae", "Pectobacteriaceae",
                "Hafniaceae", "Morganellaceae", "Budviciaceae", "Thorselliaceae"}
GTDB_ENTERO = {"Enterobacteriaceae"}
B3_NUM = {"Leuconostoc", "Weissella", "Fructobacillus"}
F1_NUM = {"Saccharomycetes", "Pichiomycetes"}
F2_NUM = {"Saccharomyces", "Pichia", "Kazachstania", "Torulaspora"}
F2_DEN = {"Hanseniaspora"}
RATIOS = {"B1": "16S", "B2": "16S", "B3": "16S", "F1": "ITS", "F2": "ITS"}
REFS = {"16S": ["silva138.2", "gtdb_r220"], "ITS": ["unite10.2"]}


def named(t, rank):
    v = t.get(rank)
    if v in (None, "", "NA") or v.endswith("_Incertae_sedis"):
        return None
    b = t.get("boot_" + rank)
    if b not in (None, "", "NA"):
        try:
            if float(b) < MIN_BOOT:
                return None
        except ValueError:
            return None
    return v


def classify(ratio, t, gtdb):
    o, fam, gen, cls = named(t, "Order"), named(t, "Family"), named(t, "Genus"), named(t, "Class")
    if gtdb and gen:
        gen = re.sub(r"_[A-Z]{1,2}$", "", gen)
    if ratio == "B1":
        if o == "Lactobacillales":
            return "num"
        if fam in (GTDB_ENTERO if gtdb else SILVA_ENTERO):
            return "den"
        return "excl" if o == "Enterobacterales" else None
    if ratio == "B2":
        if fam == "Acetobacteraceae":
            return "num"
        if o == "Lactobacillales":
            return "den"
        return "excl" if (o == "Acetobacterales" and fam is None) else None
    if ratio == "B3":
        if gen in B3_NUM:
            return "num"
        if fam == "Lactobacillaceae":
            return "den" if gen else "excl"
        return None
    if ratio == "F1":
        if named(t, "Kingdom") != "Fungi":
            return None
        if cls in F1_NUM:
            return "num"
        return "excl" if (cls is None or cls.endswith("_cls_Incertae_sedis")) else "den"
    if ratio == "F2":
        if gen in F2_NUM:
            return "num"
        if gen in F2_DEN:
            return "den"
        return "excl" if (gen is None and named(t, "Kingdom") == "Fungi") else None
    raise ValueError(ratio)


def keep(t, marker):
    k = t.get("Kingdom", "NA")
    if marker == "16S":
        return k in ("Bacteria", "Archaea") and t.get("Order") != "Chloroplast" and t.get("Family") != "Mitochondria"
    return k == "Fungi"


def counts(d, marker, ref):
    asv_f, tax_f = d / "asv.tsv", d / f"taxonomy_{ref}.tsv"
    if not (asv_f.exists() and tax_f.exists()):
        return None
    with open(asv_f) as f:
        rd = csv.reader(f, delimiter="\t")
        runs = next(rd)[3:]
        table = {row[0]: [int(x) for x in row[3:]] for row in rd}
    with open(tax_f) as f:
        tax = {r["asv"]: r for r in csv.DictReader(f, delimiter="\t")}
    res = {r: {"depth": 0, **{q: defaultdict(int) for q, m in RATIOS.items() if m == marker}} for r in runs}
    for asv, c in table.items():
        t = tax[asv]
        if not keep(t, marker):
            continue
        for i, r in enumerate(runs):
            res[r]["depth"] += c[i]
        for q, m in RATIOS.items():
            if m != marker:
                continue
            k = classify(q, t, ref.startswith("gtdb"))
            if k:
                for i, r in enumerate(runs):
                    res[r][q][k] += c[i]
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "out"), help="where P10/P13 wrote out/<BioProject>/<region>/")
    a = ap.parse_args()
    expected = {}
    for r in csv.DictReader(open(RES / "s4_sample_counts_v1.tsv", encoding="utf-8"), delimiter="\t"):
        if r["depth"] != "":
            expected[(r["study"], r["ratio"], r["ref"], r["run"])] = (int(r["depth"]), int(r["num"]), int(r["den"]),
                                                                       int(r["excl_unnamed"]))
    checked, bad, missing = 0, [], []
    for s in csv.DictReader(open(RES / "s4_study_dirs_v1.tsv", encoding="utf-8"), delimiter="\t"):
        for ref in REFS[s["marker"]]:
            res = counts(Path(a.out) / s["dir"], s["marker"], ref)
            if res is None:
                missing.append(f"{s['dir']} ({ref})")
                continue
            for (study, q, rf, run), exp in expected.items():
                if study != s["study"] or rf != ref or RATIOS[q] != s["marker"] or run not in res:
                    continue
                v = res[run]
                got = (v["depth"], v[q]["num"], v[q]["den"], v[q]["excl"])
                checked += 1
                if got != exp:
                    bad.append(f"{study} {q} {ref} {run}: expected {exp}, got {got}")
    print(f"checked {checked} sample x ratio x reference counts; missing tables: {len(missing)}")
    for m in missing[:20]:
        print("  missing", m)
    if bad:
        print(f"MISMATCH: {len(bad)}")
        print("\n".join(bad[:30]))
        sys.exit(1)
    if missing or checked != len(expected):
        print(f"INCOMPLETE: checked {checked} of {len(expected)} expected counts; missing tables: {len(missing)}")
        sys.exit(1)
    print("OK: all counts match results/s4_sample_counts_v1.tsv")


if __name__ == "__main__":
    main()
