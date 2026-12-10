#!/usr/bin/env python3
"""Score tandem-repeat calls against planted arrays.

    python3 evaluate.py TRUTH.tsv OUTPREFIX LABEL=CALLS.tsv [LABEL=CALLS.tsv ...]

CALLS.tsv: seq, start (0-based), end, period, score (run_tools.sh writes these).
Writes OUTPREFIX.cases.tsv (one row per case and tool) and OUTPREFIX.summary.tsv
(found / period right per tool and setting), and prints the headline table.

Per case:
  covered    share of the planted array covered by the union of all calls
  found      covered >= 0.5
  period_ok  some call covering >= half the array has the planted period
             (exact below 10 bp; within 2%, at least 1 bp, from 10 bp)
  end_err    |start error| + |end error| of the call covering most of the array
  fp_bp      called bp in the flanks, more than max(2 x period, 20) bp from the array
  fp_calls   calls that touch no part of the array (or its margin)
  overshoot  called bp outside the array in calls that overlap it (ends placed too far out)
"""
import sys
from collections import defaultdict


def load_truth(p):
    rows = []
    with open(p) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


def load_calls(p):
    calls = defaultdict(list)
    with open(p) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x = line.rstrip("\n").split("\t")
            per = int(float(x[3])) if x[3] not in (".", "") else 0
            calls[x[0]].append((int(x[1]), int(x[2]), per))
    return calls


def union_len(iv):
    iv = sorted(iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None or s > ce:
            if cs is not None:
                tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    if cs is not None:
        tot += ce - cs
    return tot


def period_match(got, want):
    if want < 10:
        return got == want
    return abs(got - want) <= max(1, 0.02 * want)


def score_case(t, cs, seqlen):
    a, b, p = int(t["start"]), int(t["end"]), int(t["period"])
    L = b - a
    ov = [(max(s, a), min(e, b)) for s, e, _ in cs if min(e, b) > max(s, a)]
    covered = union_len(ov) / L
    pok = any(period_match(per, p) and (min(e, b) - max(s, a)) >= 0.5 * L for s, e, per in cs)
    best = max(cs, key=lambda c: (min(c[1], b) - max(c[0], a), -c[2]), default=None)
    if best is not None and min(best[1], b) > max(best[0], a):
        end_err = abs(best[0] - a) + abs(best[1] - b)
        bper = best[2]
    else:
        end_err, bper = -1, 0
    m = max(2 * p, 20)
    lo, hi = a - m, b + m
    fl = [(s, min(e, lo)) for s, e, _ in cs if s < lo] + [(max(s, hi), e) for s, e, _ in cs if e > hi]
    fp_bp = union_len([x for x in fl if x[1] > x[0]])
    fp_calls = sum(1 for s, e, _ in cs if e <= lo or s >= hi)
    return covered, int(covered >= 0.5), int(pok), end_err, bper, fp_bp, fp_calls


def main():
    truth_p, outp = sys.argv[1], sys.argv[2]
    tools = [x.split("=", 1) for x in sys.argv[3:]]
    truth = load_truth(truth_p)
    flank_bp = sum(int(t["start"]) * 2 for t in truth)  # both flanks are equal
    rows = []
    for label, path in tools:
        calls = load_calls(path)
        for t in truth:
            cs = calls.get(t["seq"], [])
            r = score_case(t, cs, None)
            a, b = int(t["start"]), int(t["end"])
            over = sum((c[1] - c[0]) - (min(b, c[1]) - max(a, c[0])) for c in cs if c[0] < b and c[1] > a)
            rows.append((label, t, r + (over,)))
    with open(outp + ".cases.tsv", "w") as f:
        f.write("tool\tseq\tset\tperiod\tlength\tdivergence\tbackground\tcovered\tfound\tperiod_ok\tend_err\tbest_period\tfp_bp\tfp_calls\tovershoot\n")
        for label, t, r in rows:
            f.write(f"{label}\t{t['seq']}\t{t['set']}\t{t['period']}\t{t['length']}\t{t['divergence']}\t{t['background']}\t"
                    f"{r[0]:.3f}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\n")
    # headline: per tool and set, found / period_ok, and false positives per Mb of flank
    agg = defaultdict(lambda: [0, 0, 0, 0, 0, 0, 0])
    for label, t, r in rows:
        for key in ((label, t["set"]), (label, "all")):
            g = agg[key]
            g[0] += 1
            g[1] += r[1]
            g[2] += r[2]
            g[3] += r[5]
            g[4] += r[6]
            g[5] += r[0]
            g[6] += r[7]
    with open(outp + ".summary.tsv", "w") as f:
        f.write("tool\tset\tcases\tfound\tperiod_ok\tmean_covered\tfp_bp_per_Mb\tfp_calls_per_Mb\tovershoot_per_found\n")
        print(f"{'tool':<16}{'set':<7}{'found':>12}{'period ok':>12}{'covered':>9}{'FP bp/Mb':>10}{'FP calls/Mb':>12}{'over bp':>9}")
        for (label, s), g in sorted(agg.items(), key=lambda kv: ([l for l, _ in tools].index(kv[0][0]), kv[0][1])):
            n = g[0]
            fb = flank_bp * (n / len(truth)) / 1e6
            ov = g[6] / max(g[1], 1)
            f.write(f"{label}\t{s}\t{n}\t{g[1]}\t{g[2]}\t{g[5] / n:.3f}\t{g[3] / fb:.1f}\t{g[4] / fb:.2f}\t{ov:.1f}\n")
            print(f"{label:<16}{s:<7}{g[1]:>6}/{n:<5}{g[2]:>6}/{n:<5}{g[5] / n:>9.3f}{g[3] / fb:>10.1f}{g[4] / fb:>12.2f}{ov:>9.1f}")


if __name__ == "__main__":
    main()
