#!/usr/bin/env python3
"""Decoy sequence with no tandem arrays except by chance, for counting false arrays.

    decoys.py iid OUT.fa [--at 0.5,0.6,0.7,0.8,0.85,0.9] [--mb 20] [--len 1000000] [--seed 1]
    decoys.py markov OUT.fa GENOME.fa --name NAME [--order 4] [--mb 100] [--len 1000000]
                     [--min-chrom 2000000] [--seed 1]

iid: independent bases at each AT fraction (A = T, C = G), --mb Mb per level in sequences of
--len bp named iid_at0.8_0, iid_at0.8_1, ...

markov: an order-k Markov chain trained on each sequence of GENOME of at least --min-chrom bp
(soft-masking ignored; k-mers with N or other codes skipped; one pseudocount per transition),
then --mb Mb in all, shared out by chromosome length, in sequences of --len bp named
NAME_CHROM_mK_0, ... The chain keeps the chromosome's composition and its short-range
structure (poly-A runs, CpG depletion) but nothing longer than k + 1 bases, so any array
longer than that arises by chance; a low-order chain still makes short periodic runs, such as
(AT)n, where the genome's k-mers favour them.

GENOME is read with mmft (plain, gzip or BGZF). Needs numpy. Deterministic for a seed.
"""
import argparse
import subprocess
import sys

import numpy as np

LUT = np.full(256, 255, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    LUT[c] = i
    LUT[c + 32] = i
BASES = np.frombuffer(b"ACGT", dtype=np.uint8)


def write(out, name, codes):
    out.write(f">{name}\n".encode())
    s = BASES[codes].tobytes()
    for i in range(0, len(s), 80):
        out.write(s[i:i + 80])
        out.write(b"\n")


def iid(args):
    rng = np.random.default_rng(args.seed)
    n = max(1, round(args.mb * 1e6 / args.len))
    with open(args.out, "wb") as out:
        for at in [float(x) for x in args.at.split(",")]:
            p = [at / 2, (1 - at) / 2, (1 - at) / 2, at / 2]  # A C G T
            for j in range(n):
                write(out, f"iid_at{at:g}_{j}", rng.choice(4, size=args.len, p=p).astype(np.uint8))


def chroms(path, min_len):
    """(name, codes) of each sequence of at least min_len bp."""
    p = subprocess.Popen(["mmft", "seq", "--quiet", "-w", "0", "-m", str(min_len), path], stdout=subprocess.PIPE)
    name = None
    for line in p.stdout:
        if line.startswith(b">"):
            name = line[1:].split()[0].decode()
        else:
            yield name, LUT[np.frombuffer(line.rstrip(b"\n"), dtype=np.uint8)]
    if p.wait() != 0:
        sys.exit(f"mmft failed on {path}")


def train(codes, k):
    """Transition probabilities (4^k x 4) and k-mer frequencies of one sequence."""
    ok = codes < 4
    c = np.where(ok, codes, 0).astype(np.int64)
    n = len(c) - k
    idx = np.zeros(n, dtype=np.int64)
    good = np.ones(n, dtype=bool)
    for j in range(k + 1):
        idx = idx * 4 + c[j:j + n]
        good &= ok[j:j + n]
    counts = np.bincount(idx[good], minlength=4 ** (k + 1)).reshape(4 ** k, 4).astype(np.float64) + 1.0
    trans = counts / counts.sum(1, keepdims=True)
    start = counts.sum(1) / counts.sum()
    at = float((codes == 0).sum() + (codes == 3).sum()) / max(1, int(ok.sum()))
    return trans, start, at


def markov(args):
    k = args.order
    rng = np.random.default_rng(args.seed)
    models = []  # (chrom, length, cumulative transitions, start, AT)
    for name, codes in chroms(args.genome, args.min_chrom):
        trans, start, at = train(codes, k)
        models.append((name, len(codes), np.cumsum(trans, axis=1), start, at))
        print(f"trained {name}: {len(codes)} bp, AT {at:.3f}", file=sys.stderr)
    total = sum(m[1] for m in models)
    chains = []  # model index per chain
    for i, m in enumerate(models):
        chains += [i] * max(1, round(args.mb * 1e6 * m[1] / total / args.len))
    chains = np.array(chains)
    cum = np.stack([m[2] for m in models])  # model x state x 4
    nc = len(chains)
    state = np.array([rng.choice(4 ** k, p=models[i][3]) for i in chains], dtype=np.int64)
    out = np.empty((nc, args.len), dtype=np.uint8)
    for j in range(k):  # the first k bases are the starting k-mer
        out[:, j] = (state >> (2 * (k - 1 - j))) & 3
    mask = 4 ** k - 1
    for t in range(k, args.len):
        u = rng.random(nc)
        nxt = (u[:, None] > cum[chains, state, :3]).sum(1)
        out[:, t] = nxt
        state = ((state << 2) | nxt) & mask
    seen = {}
    with open(args.out, "wb") as fo:
        for ci, i in enumerate(chains):
            name = models[i][0]
            j = seen.get(name, 0)
            seen[name] = j + 1
            write(fo, f"{args.name}_{name}_m{k}_{j}", out[ci])
    for m in models:
        print(f"{m[0]}\tAT {m[4]:.4f}\t{seen.get(m[0], 0)} chains", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("iid")
    a.add_argument("out")
    a.add_argument("--at", default="0.5,0.6,0.7,0.8,0.85,0.9")
    a.add_argument("--mb", type=float, default=20)
    a.add_argument("--len", type=int, default=1_000_000)
    a.add_argument("--seed", type=int, default=1)
    m = sub.add_parser("markov")
    m.add_argument("out")
    m.add_argument("genome")
    m.add_argument("--name", required=True)
    m.add_argument("--order", type=int, default=4)
    m.add_argument("--mb", type=float, default=100)
    m.add_argument("--len", type=int, default=1_000_000)
    m.add_argument("--min-chrom", type=int, default=2_000_000)
    m.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    iid(args) if args.cmd == "iid" else markov(args)


if __name__ == "__main__":
    main()
