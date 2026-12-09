#!/usr/bin/env python3
"""Agreement between tandem-repeat call sets on a real genome (no truth).

usage: agree.py OUT_PREFIX LABEL=CALLS.tsv LABEL=CALLS.tsv [...]

CALLS.tsv is run_tools.sh output: seq, start (0-based), end, period, score.
For every ordered pair (A, B) and every period class of A's calls, reports
A's calls and bp, the share of A's bp inside B's calls, the share of A's
calls at least half covered by B, and of those, how many B calls at the
same period (exact below 10 bp, else within 2%) or at a multiple or
divisor (k <= 4) of it. Agreement is not accuracy: see the planted bench.
Writes OUT_PREFIX.agree.tsv and prints it.
"""
import bisect
import collections
import sys

CLASSES = [(1, 6, "1-6"), (7, 50, "7-50"), (51, 1000, "51-1000"), (1001, 10**9, ">1000")]


def read(path):
    by = collections.defaultdict(list)
    with open(path) as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            if len(x) < 4 or x[0].startswith("#"):
                continue
            a, b, p = int(x[1]), int(x[2]), int(float(x[3]))
            if b > a and p > 0:
                by[x[0]].append((a, b, p))
    for v in by.values():
        v.sort()
    return by


def merge(iv):
    out = []
    for a, b, _ in iv:
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def same_period(p, q):
    return p == q if min(p, q) < 10 else abs(p - q) <= max(1, 0.02 * max(p, q))


def related_period(p, q):
    lo, hi = min(p, q), max(p, q)
    return any(same_period(k * lo, hi) for k in range(2, 5))


class Index:
    """Merged intervals of one call set on one sequence, and the calls by start."""

    def __init__(self, calls):
        self.calls = calls
        self.merged = merge(calls)
        self.starts = [m[0] for m in self.merged]
        self.cstarts = [c[0] for c in calls]
        self.maxlen = max((b - a for a, b, _ in calls), default=0)

    def covered(self, a, b):
        i = max(0, bisect.bisect_right(self.starts, a) - 1)
        cov = 0
        while i < len(self.merged) and self.merged[i][0] < b:
            s, e = self.merged[i]
            cov += max(0, min(e, b) - max(s, a))
            i += 1
        return cov

    def overlapping(self, a, b):
        i = bisect.bisect_left(self.cstarts, a - self.maxlen)
        while i < len(self.calls) and self.calls[i][0] < b:
            c = self.calls[i]
            if c[1] > a:
                yield c
            i += 1


def cls(p):
    for lo, hi, name in CLASSES:
        if lo <= p <= hi:
            return name


def main():
    out = sys.argv[1]
    sets = {}
    for arg in sys.argv[2:]:
        label, path = arg.split("=", 1)
        sets[label] = read(path)
    rows = []
    for la, A in sets.items():
        for lb, B in sets.items():
            if la == lb:
                continue
            st = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0])
            for seq, calls in A.items():
                idx = Index(B.get(seq, []))
                for a, b, p in calls:
                    s = st[cls(p)]
                    s[0] += 1
                    s[1] += b - a
                    cov = idx.covered(a, b)
                    s[2] += cov
                    if 2 * cov >= b - a:
                        s[3] += 1
                        qs = [q for x, y, q in idx.overlapping(a, b) if 2 * (min(y, b) - max(x, a)) >= min(y - x, b - a)]
                        if any(same_period(p, q) for q in qs):
                            s[4] += 1
                        elif any(related_period(p, q) for q in qs):
                            s[5] += 1
            tot = [sum(v[i] for v in st.values()) for i in range(6)]
            for name in [c[2] for c in CLASSES] + ["all"]:
                v = tot if name == "all" else st.get(name)
                if not v or v[0] == 0:
                    continue
                n, bp, cov, hit, same, rel = v
                rows.append((la, lb, name, n, bp, cov / bp, hit / n, same / max(hit, 1), rel / max(hit, 1)))
    hdr = ("a", "b", "period_a", "calls_a", "bp_a", "bp_in_b", "calls_in_b", "same_period", "multiple_period")
    with open(out + ".agree.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    print(f"{'a':8} {'b':8} {'period':>8} {'calls':>9} {'Mb':>8} {'bp in b':>8} {'calls in b':>10} {'same p':>7} {'k*p':>6}")
    for la, lb, name, n, bp, c, h, s, r in rows:
        print(f"{la:8} {lb:8} {name:>8} {n:9d} {bp/1e6:8.2f} {c:8.3f} {h:10.3f} {s:7.3f} {r:6.3f}")


if __name__ == "__main__":
    main()
