#!/usr/bin/env python3
"""Re-count the paper's direction table and within-study comparisons from released files only.

Inputs (all in this repository, no network, Python >= 3.10 standard library only):
  05_reanalysis/results/s4_sample_counts_v1.tsv  per-sample read counts for each ratio's numerator and denominator
  05_reanalysis/results/s4_studies_v1.tsv        per-study counting rules (paired/groups, included or not)
  05_reanalysis/results/s5_designs_v1.tsv, s5_comparisons_v1.tsv, s5_run_counts_v1.tsv
  05_reanalysis/10_unit_table_v1.3.tsv           replicate units (arm, time, tank) per run
Expected outputs (compared at the end; exit code 1 on any mismatch):
  05_reanalysis/results/expected_s4_study_judgments_v1.tsv, expected_s4_direction_counts_v1.tsv,
  expected_s4_b1_sensitivity_v1.tsv, expected_s4_b1_sensitivity_counts_v1.tsv,
  expected_s5_comparisons_v1.tsv, expected_s5_sensitivity_v1.tsv

The read counts were produced by the pipeline in REPRODUCE.md (DADA2 ASVs -> taxonomy with SILVA 138.2, GTDB r220,
UNITE 10.2 -> ASVs classed as numerator / denominator / excluded for each ratio). This script starts from those counts.
Rules re-implemented here (same constants as the analysis code used for the paper):
  - a sample with fewer than 1,000 target reads, or with both counts zero, is not measurable; when only one of the two
    counts is zero, 0.5 is added to both;
  - per study, units (tank / farm) are averaged over layers; paired studies use end - start per unit, group studies
    use mean(end units) - mean(start units);
  - S01_Cesar (20 farms) is judged by the sign of the mean of the farms' changes, and that mean gets a 95% t-interval;
    any other paired study with several units is 'split' if the judgments of its units differ;
  - a laboratory is 'split' if its studies disagree; laboratories are counted, no sign test.
  - within-study comparisons: two-sided Welch t-test on unit means at the pre-set end time, except Q3-5 (with vs
    without added water), which tests each farm's change from 0 h to its last sampling; Holm correction over the main
    outcome of each study only.
Usage: python3 -I 05_reanalysis/scripts/R01_recount_v1.py   (run from the repository root)
"""
import csv
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent          # 05_reanalysis
RES = ROOT / "results"
MIN_DEPTH, PSEUDO, ZERO_EPS = 1000, 0.5, 1e-9
UP, DOWN, ZERO, NM, NODIR, SPLIT = "up", "down", "zero", "not_measurable", "no_direction", "split"


def read(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# ---------------------------------------------------------------- t distribution (no SciPy)
def _betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c if abs(c) > 1e-300 else 1e300
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c if abs(c) > 1e-300 else 1e300
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-14:
            break
    return h


def _ibeta(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lb) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lb) * _betacf(b, a, 1 - x) / b


def t_cdf(t, df):
    p = 0.5 * _ibeta(df / 2.0, 0.5, df / (df + t * t))
    return 1 - p if t > 0 else p


def t_quantile(p, df):
    lo, hi = 0.0, 1000.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if t_cdf(mid, df) < p else (lo, mid)
    return (lo + hi) / 2


def sign_of(d):
    if abs(d) < ZERO_EPS:
        return ZERO
    return UP if d > 0 else DOWN


def sample_value(depth, num, den):
    """-> (log ratio or None, one-sided zero?)"""
    if depth is None or depth < MIN_DEPTH or (num == 0 and den == 0):
        return None, False
    if num == 0 or den == 0:
        return math.log((num + PSEUDO) / (den + PSEUDO)), True
    return math.log(num / den), False


def as_int(x):
    return None if x == "" else int(x)


# ---------------------------------------------------------------- direction table (paper Section 4, primary question)
def judge_study(st, samples, end_role, version):
    out = {"judgment": None, "size": None, "ci95": "", "units": ""}
    used = [s for s in samples if s["role"] in ("start", end_role)]
    if not used:
        out["judgment"] = NM; return out
    ok = [s for s in used if s["depth"] is not None and s["depth"] >= MIN_DEPTH]
    if ok and (all(s["num"] == 0 for s in ok) or all(s["den"] == 0 for s in ok)):
        out["judgment"] = NM; return out
    if not any(s["lr"] is not None for s in used):
        out["judgment"] = NM; return out
    acc = defaultdict(lambda: defaultdict(list))
    for s in samples:
        pos = "start" if s["role"] == "start" else ("end" if s["role"] == end_role else None)
        if pos is None or s["lr"] is None:
            continue
        if version == "excl_one_sided_zero" and s["oz"]:
            continue
        if version == "middle_layer_only" and pos == "end" and s["layer"] != "中":
            continue
        acc[s["unit"]][pos].append(s["lr"])
    uv = {u: {p: sum(v) / len(v) for p, v in d.items()} for u, d in acc.items()}
    if st["mode"] == "paired":
        units_all = sorted({s["unit"] for s in used})
        full = [u for u in units_all if "start" in uv.get(u, {}) and "end" in uv.get(u, {})]
        out["units"] = str(len(full))
        if not full:
            out["judgment"] = NODIR; return out
        diffs = {u: uv[u]["end"] - uv[u]["start"] for u in full}
        if st["interval"] == "yes":
            ds = list(diffs.values())
            m = sum(ds) / len(ds)
            out["size"], out["judgment"] = m, sign_of(m)
            if len(ds) >= 3:
                sd = math.sqrt(sum((x - m) ** 2 for x in ds) / (len(ds) - 1))
                h = t_quantile(0.975, len(ds) - 1) * sd / math.sqrt(len(ds))
                out["ci95"] = f"{m - h:.4f} to {m + h:.4f}"
            return out
        if len(full) == 1:
            d = next(iter(diffs.values()))
            out["size"], out["judgment"] = d, sign_of(d)
            return out
        js = {sign_of(d) for d in diffs.values()}
        out["judgment"] = js.pop() if len(js) == 1 else SPLIT
        return out
    st_v = [d["start"] for d in uv.values() if "start" in d]
    en_v = [d["end"] for d in uv.values() if "end" in d]
    out["units"] = f"start {len(st_v)} / end {len(en_v)}"
    if not st_v or not en_v:
        out["judgment"] = NODIR; return out
    d = sum(en_v) / len(en_v) - sum(st_v) / len(st_v)
    out["size"], out["judgment"] = d, sign_of(d)
    return out


def judge_lab(js):
    rest = [j for j in js if j not in (NM, NODIR)]
    bad = len(rest) < len(js)
    if not rest:
        return NM, bad
    return (rest[0] if len(set(rest)) == 1 else SPLIT), bad


def s4(problems):
    studies = {r["study"]: r for r in read(RES / "s4_studies_v1.tsv")}
    groups = defaultdict(list)
    for r in read(RES / "s4_sample_counts_v1.tsv"):
        depth, num, den = as_int(r["depth"]), int(r["num"]), int(r["den"])
        lr, oz = sample_value(depth, num, den)
        groups[(r["study"], r["ratio"], r["ref"])].append(
            {"role": r["role"], "unit": r["unit_ja"], "layer": r["layer_ja"], "depth": depth, "num": num, "den": den,
             "lr": lr, "oz": oz})
    got_j, results = {}, defaultdict(dict)
    for (sid, ratio, ref), samples in groups.items():
        st = studies[sid]
        for end_role in ("end", "alt_end"):
            if end_role == "alt_end" and not any(s["role"] == "alt_end" for s in samples):
                continue
            versions = ["main", "excl_one_sided_zero"] + (["middle_layer_only"] if any(s["layer"] == "中" for s in samples) else [])
            for v in versions:
                j = judge_study(st, samples, end_role, v)
                got_j[(sid, ratio, ref, end_role, v)] = j
                if end_role == "end":
                    results[(ratio, ref, v)][sid] = j["judgment"]
    for e in read(RES / "expected_s4_study_judgments_v1.tsv"):
        k = (e["study"], e["ratio"], e["ref"], e["end_role"], e["version"])
        g = got_j.get(k)
        size = "" if g is None or g["size"] is None else f"{g['size']:.6f}"
        # the number of units is compared too (added 2026-12-20 after the third re-review); a study that is not measurable
        # before any unit is formed has no unit count here, which the analysis output wrote as 0 (4 rows, ratio F2 of S05)
        units_ok = g is not None and (g["units"] == e["units"] or (g["judgment"] == NM and g["units"] == "" and e["units"] == "0"))
        if g is None or g["judgment"] != e["judgment"] or size != e["size"] or g["ci95"] != e["ci95"] or not units_ok:
            problems.append(f"S4 study {k}: expected {e['judgment']} {e['size']} {e['ci95']}, got {g}")
    counts = {}
    for (ratio, ref, v), js in results.items():
        for edition in ("all", "full_text_only"):
            labs = defaultdict(list)
            for sid, j in js.items():
                st = studies[sid]
                if st["in_direction_count"] != "yes" or (edition == "full_text_only" and st["in_full_text_edition"] != "yes"):
                    continue
                labs[st["lab"]].append(j)
            c = defaultdict(int)
            for lst in labs.values():
                lj, bad = judge_lab(lst)
                c["incl_not_measurable" if bad else lj] += 1
            counts[(ratio, ref, v, edition)] = [len(labs), sum(len(x) for x in labs.values()), c[UP], c[DOWN], c[SPLIT],
                                                c["incl_not_measurable"], c[ZERO]]
    lines = []
    for e in read(RES / "expected_s4_direction_counts_v1.tsv"):
        k = (e["ratio"], e["ref"], e["version"], e["edition"])
        exp = [int(e[x]) for x in ("labs", "studies", "up", "down", "split", "incl_not_measurable", "zero")]
        got = counts.get(k, [0] * 7)
        if got != exp:
            problems.append(f"S4 counts {k}: expected {exp}, got {got}")
        if e["ratio"] == "B1" and e["version"] != "middle_layer_only":
            lines.append(f"  B1 {e['ref']:<10} {e['version']:<20} {e['edition']:<15} labs {got[0]} (studies {got[1]}): "
                         f"up {got[2]}, down {got[3]}, split {got[4]}")
    print("Direction table (paper Section 4):")
    print("\n".join(lines))


# ---------------------------------------------------------------- sensitivity of B1 (added after the results were seen)
def s4_b1_sensitivity(problems):
    """B1 (SILVA 138.2, main version) with Enterobacterales reads without a family added to the denominator.

    The main definition, fixed before taxonomic assignment, leaves these reads out. Every other rule is unchanged.
    Also re-counts these reads and all Enterobacterales reads, pooled over the start and over the end samples of each
    study, and compares both with the expected table (the shares themselves are printed by N_numbers.py).
    """
    studies = {r["study"]: r for r in read(RES / "s4_studies_v1.tsv")}
    groups = defaultdict(list)
    for r in read(RES / "s4_sample_counts_v1.tsv"):
        if r["ratio"] == "B1" and r["ref"] == "silva138.2":
            groups[r["study"]].append(r)
    got, labs = {}, {"all": defaultdict(list), "full_text_only": defaultdict(list)}
    for sid, rows in groups.items():
        samples, share = [], {"start": [0, 0], "end": [0, 0]}
        for r in rows:
            num, den, na = int(r["num"]), int(r["den"]), int(r["b1_entero_family_na"] or 0)
            depth = as_int(r["depth"])
            lr, oz = sample_value(depth, num, den + na)
            samples.append({"role": r["role"], "unit": r["unit_ja"], "layer": r["layer_ja"], "depth": depth, "num": num,
                            "den": den + na, "lr": lr, "oz": oz})
            if r["role"] in share:
                share[r["role"]][0] += na
                share[r["role"]][1] += na + den + int(r["b1_entero_other_family"] or 0)
        st = studies[sid]
        j = judge_study(st, samples, "end", "main")
        got[sid] = [j["judgment"], "" if j["size"] is None else f"{j['size']:.6f}"] + [str(v) for p in ("start", "end") for v in share[p]]
        if st["in_direction_count"] == "yes":
            labs["all"][st["lab"]].append(j["judgment"])
            if st["in_full_text_edition"] == "yes":
                labs["full_text_only"][st["lab"]].append(j["judgment"])
    exp = {e["study"]: [e[c] for c in ("judgment", "size", "start_no_family", "start_enterobacterales", "end_no_family",
                                       "end_enterobacterales")] for e in read(RES / "expected_s4_b1_sensitivity_v1.tsv")}
    if got != exp:
        problems.append(f"S4 B1 sensitivity: expected {exp}, got {got}")
    print("Sensitivity of B1, added after the results were seen (reads without a family counted in the denominator, SILVA 138.2):")
    for e in read(RES / "expected_s4_b1_sensitivity_counts_v1.tsv"):
        lj = [judge_lab(v)[0] for v in labs[e["edition"]].values()]
        row = [len(lj), sum(len(v) for v in labs[e["edition"]].values()), lj.count(UP), lj.count(DOWN), lj.count(SPLIT)]
        if row != [int(e[c]) for c in ("labs", "studies", "up", "down", "split")]:
            problems.append(f"S4 B1 sensitivity counts {e}: got {row}")
        print(f"  {e['edition']:<15} labs {row[0]} (studies {row[1]}): up {row[2]}, down {row[3]}, split {row[4]}")


# ---------------------------------------------------------------- within-study comparisons
def welch(x, y):
    if len(x) < 2 or len(y) < 2:
        return (statistics.mean(x) - statistics.mean(y) if x and y else None), None
    mx, my = statistics.mean(x), statistics.mean(y)
    vx, vy = statistics.variance(x), statistics.variance(y)
    se2 = vx / len(x) + vy / len(y)
    if se2 == 0:
        return mx - my, None
    t = (mx - my) / math.sqrt(se2)
    df = se2 ** 2 / ((vx / len(x)) ** 2 / (len(x) - 1) + (vy / len(y)) ** 2 / (len(y) - 1))
    return mx - my, max(0.0, min(1.0, 2 * (1 - t_cdf(abs(t), df))))


def holm(ps):
    idx = sorted([i for i, p in enumerate(ps) if p is not None], key=lambda i: ps[i])
    adj, run = [None] * len(ps), 0.0
    for k, i in enumerate(idx):
        run = max(run, min(1.0, (len(idx) - k) * ps[i]))
        adj[i] = run
    return adj


def s5(problems):
    unit = read(ROOT / "10_unit_table_v1.3.tsv")
    designs = defaultdict(dict)
    for r in read(RES / "s5_designs_v1.tsv"):
        designs[r["id"]].update({"study": r["study"], "main": r["main_ratio"]})
        designs[r["id"]].setdefault("src", {})[r["marker"]] = r["bioproject"]
    comps = defaultdict(list)
    for r in read(RES / "s5_comparisons_v1.tsv"):
        comps[r["id"]].append((r["treat_arm_ja"], r["control_arm_ja"], r["end_ja"]))
    vals = defaultdict(dict)       # (id, ratio) -> {run: value}
    for r in read(RES / "s5_run_counts_v1.tsv"):
        lr, _ = sample_value(int(r["depth"]), int(r["num"]), int(r["den"]))
        if lr is not None:
            vals[(r["id"], r["ratio"])][r["run"]] = lr
    ratio_marker = {"B1": "16S", "B2": "16S", "B3": "16S", "F1": "ITS", "F2": "ITS"}

    def units_of(D, did, q, armkey, end, by_run=False):
        bp = D["src"][ratio_marker[q]]
        vv = vals[(did, q)]
        rows = [u for u in unit if u["study"] == D["study"] and u["bioproject"] == bp and u["run"] in vv]
        if end == "農園の最後":          # S01_Cesar: per farm, last sampling minus 0 h
            farms = defaultdict(dict)
            for u in rows:
                if armkey in u["arm"]:
                    try:
                        farms[u["arm"]][float(u["time_h"])] = vv[u["run"]]
                    except ValueError:
                        pass
            return [tv[max(tv)] - tv[0.0] for tv in farms.values() if 0.0 in tv and len(tv) > 1]
        g = defaultdict(list)
        for u in rows:
            if (u["arm"] == armkey or u["arm"].startswith(armkey)) and u["time_h"] == end:
                g[u["run"] if by_run else (u["tank_id"] or u["run"])].append(vv[u["run"]])
        return [statistics.mean(x) for x in g.values()]

    got = {}
    for did, D in designs.items():
        ratios = [q for q in ("B1", "B2", "B3", "F1", "F2") if ratio_marker[q] in D["src"]]
        rows = []
        for trt, ctl, end in comps[did]:
            for q in ratios:
                x, y = units_of(D, did, q, trt, end), units_of(D, did, q, ctl, end)
                diff, p = welch(x, y)
                rows.append({"k": (did, q, trt, ctl), "nx": len(x), "ny": len(y), "diff": diff, "p": p, "main": q == D["main"]})
        mains = [c for c in rows if c["main"]]
        for c, a in zip(mains, holm([c["p"] for c in mains])):
            c["p_holm"] = a
        for c in rows:
            got[c["k"]] = c
    n_tested = n_seen = 0
    for e in read(RES / "expected_s5_comparisons_v1.tsv"):
        c = got.get((e["id"], e["ratio"], e["treat_arm_ja"], e["control_arm_ja"]))
        f = lambda v, fmt: "" if v is None else format(v, fmt)
        # the grade is compared too (added 2026-12-20): secondary outcomes are descriptive; a main outcome passes
        # only below p = 0.05 after Holm correction, otherwise (or when untestable) it is not confirmed
        grade = None if c is None else ("descriptive_secondary" if not c["main"] else
                                        "passed" if (c.get("p_holm") is not None and c["p_holm"] < 0.05) else "not_confirmed")
        row = None if c is None else [str(c["nx"]), str(c["ny"]), f(c["diff"], ".4f"), f(c["p"], ".4g"), f(c.get("p_holm"), ".4g"), grade]
        if row != [e["n_treat"], e["n_control"], e["diff"], e["p"], e["p_holm"], e["grade"]]:
            problems.append(f"S5 {e['id']} {e['ratio']} {e['treat_arm_ja']}: expected {e}, got {row}")
        if e["role"] == "main" and c is not None and c.get("p_holm") is not None:
            n_tested += 1
            n_seen += c["p_holm"] < 0.05
    n_main = sum(1 for e in read(RES / "expected_s5_comparisons_v1.tsv") if e["role"] == "main")
    print(f"Within-study comparisons: {n_main} main comparisons, {n_tested} testable, "
          f"{n_seen} below p = 0.05 after Holm correction")
    # exploratory alternatives reported in the paper (not used for grading)
    for e in read(RES / "expected_s5_sensitivity_v1.tsv"):
        D = designs[e["id"]]
        by_run = e["reading"] == "B_sensitivity_unit_is_run"
        q = e["ratio"]
        if e["id"] == "Q3-2":
            fam = [(t, c2, en) for t, c2, en in comps["Q3-2"]]
            res = [(t, c2, units_of(D, "Q3-2", q, t, en, by_run), units_of(D, "Q3-2", q, c2, en, by_run)) for t, c2, en in fam]
            ps = [welch(x, y)[1] for _, _, x, y in res]
            adj = holm(ps)
            for (t, c2, x, y), p, a in zip(res, ps, adj):
                if t == e["treat_arm_ja"]:
                    diff = welch(x, y)[0]
                    row = [str(len(x)), str(len(y)), f"{diff:.4f}", "" if p is None else f"{p:.4g}", "" if a is None else f"{a:.4g}"]
        else:
            t, c2, en = comps[e["id"]][0]
            x, y = units_of(D, e["id"], q, t, en), units_of(D, e["id"], q, c2, en)
            diff, p = welch(x, y)
            row = [str(len(x)), str(len(y)), f"{diff:.4f}", f"{p:.4g}", f"{p:.4g}"]
        if row != [e["n_treat"], e["n_control"], e["diff"], e["p"], e["p_holm"]]:
            problems.append(f"S5 sensitivity {e['id']} {e['reading']} {q}: expected {e}, got {row}")


def main():
    problems = []
    s4(problems)
    s4_b1_sensitivity(problems)
    s5(problems)
    if problems:
        print(f"MISMATCH: {len(problems)}")
        print("\n".join(problems[:30]))
        sys.exit(1)
    print("OK: all re-counted values match the expected tables.")


if __name__ == "__main__":
    main()
