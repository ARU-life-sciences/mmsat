#!/usr/bin/env python3
"""Planted tandem arrays: one array per sequence, between random flanks.

    python3 planted.py OUTDIR [--flank 5000] [--seed 1]

Writes OUTDIR/planted.fa and OUTDIR/truth.tsv (0-based, half-open). Deterministic for a seed.

Two sets:
  short  periods 1-50, arrays 20-300 bp (at least two copies), divergence 0-15%
  long   periods 20-2000, 3, 10 or 30 copies, divergence 0-30%
Each setting is planted twice: once in uniform background (GC 50%), once in AT-rich
background (GC 35%), with a fresh unit each time. Divergence d is applied independently to
every copy of the unit (so d is the distance to the consensus, not between copies):
substitutions at 0.8 d, 1 bp deletions at 0.1 d, 1 bp insertions at 0.1 d. Units are
primitive (not a repeat of a shorter unit) and drawn with the background's composition.
"""
import argparse
import os
import random

SHORT_P = (1, 2, 3, 4, 5, 6, 8, 10, 13, 16, 20, 25, 30, 40, 50)
SHORT_L = (20, 30, 40, 60, 80, 150, 300)
SHORT_D = (0.0, 0.05, 0.10, 0.15)
LONG_P = (20, 50, 100, 171, 300, 500, 1000, 2000)
LONG_N = (3, 10, 30)
LONG_D = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
BACKGROUNDS = (("uniform", 0.50), ("atrich", 0.35))


def draw(r, gc):
    x = r.random()
    if x < gc / 2:
        return "G"
    if x < gc:
        return "C"
    return "A" if x < (1 + gc) / 2 else "T"


def rnd(r, n, gc):
    return "".join(draw(r, gc) for _ in range(n))


def primitive(u):
    p = len(u)
    return all(u != u[:q] * (p // q) for q in range(1, p) if p % q == 0)


def unit_of(r, p, gc):
    while True:
        u = rnd(r, p, gc)
        if primitive(u):
            return u


def mutate(r, s, d, gc):
    o = []
    for c in s:
        x = r.random()
        if x < 0.8 * d:
            o.append(r.choice("ACGT".replace(c, "")))
        elif x < 0.9 * d:
            pass  # deletion
        elif x < d:
            o.append(c)
            o.append(draw(r, gc))  # insertion
        else:
            o.append(c)
    return "".join(o)


def cases():
    out = []
    for p in SHORT_P:
        for L in SHORT_L:
            if L < 2 * p:
                continue
            for d in SHORT_D:
                out.append(("short", p, L, d))
    for p in LONG_P:
        for n in LONG_N:
            for d in LONG_D:
                out.append(("long", p, n * p, d))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--flank", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    fa = open(os.path.join(a.outdir, "planted.fa"), "w")
    tr = open(os.path.join(a.outdir, "truth.tsv"), "w")
    tr.write("seq\tset\tperiod\tlength\tdivergence\tbackground\tstart\tend\tunit\n")
    i = 0
    for ci, (kind, p, L, d) in enumerate(cases()):
        for bi, (bg, gc) in enumerate(BACKGROUNDS):
            r = random.Random(a.seed * 1_000_003 + 2 * ci + bi)
            u = unit_of(r, p, gc)
            arr = ""
            while len(arr) < L:
                arr += mutate(r, u, d, gc)
            arr = arr[:L]
            left, right = rnd(r, a.flank, gc), rnd(r, a.flank, gc)
            name = f"c{i}"
            s = left + arr + right
            fa.write(f">{name}\n")
            for j in range(0, len(s), 80):
                fa.write(s[j:j + 80] + "\n")
            tr.write(f"{name}\t{kind}\t{p}\t{len(arr)}\t{d}\t{bg}\t{len(left)}\t{len(left) + len(arr)}\t{u}\n")
            i += 1
    fa.close()
    tr.close()
    print(f"{i} sequences in {a.outdir}/planted.fa")


if __name__ == "__main__":
    main()
